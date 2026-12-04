// seir_model_v3.cpp
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;



// ── Helper: R0 from NGM dominant eigenvalue ────────────────────────────────
// Mirrors R0_func(): ngm[ii,jj] = trans * susc[ii] * (pop[ii] - ve_inf[ii] * vacc_cov[ii]) * cij[ii,jj] * inf_per
// pop_susc[ii] = susc[ii] * (pop[ii] - ve_inf[ii] * vacc_cov[ii])  (susceptibles in recipient group ii)
// Returns R0; fills dom_eigvec with the normalised dominant right eigenvector
static double compute_R0(const NumericVector& pop_susc,
                         const NumericMatrix& cij,
                         double               trans,
                         double               inf_per,
                         arma::vec&           dom_eigvec) {
  
  int ng = pop_susc.size();
  arma::mat ngm(ng, ng);
  
  for (int ii = 0; ii < ng; ii++) {
    for (int jj = 0; jj < ng; jj++) {
      ngm(ii, jj) = trans * pop_susc[ii] * cij(ii, jj) * inf_per;
    }
  }
  
  arma::cx_vec eigvals;
  arma::cx_mat eigvec;
  arma::eig_gen(eigvals, eigvec, ngm);   // right eigenvectors in columns
  
  double R0 = 0.0;
  int dom_idx = 0;
  
  for (int ii = 0; ii < (int)eigvals.n_elem; ii++) {
    if (std::abs(eigvals(ii).imag()) < 1e-6 && eigvals(ii).real() > R0) {
      R0 = eigvals(ii).real();
      dom_idx = ii;
    }
  }
  
  // Extract dominant right eigenvector; take abs() to guarantee positive entries
  dom_eigvec.set_size(ng);
  for (int ii = 0; ii < ng; ii++) {
    dom_eigvec(ii) = std::abs(eigvec(ii, dom_idx).real());
  }
  
  dom_eigvec /= arma::sum(dom_eigvec);   // normalise to sum = 1
  
  dom_eigvec *= 25;
  
  return R0;
  
}



// [[Rcpp::export]]
NumericMatrix run_seir_cpp_v3(NumericVector pop,
                              NumericMatrix cij,
                              NumericVector vacc_cov,
                              NumericVector ve_inf,
                              double        offset_start_date,
                              double        trans,
                              NumericVector susc,
                              double        lat_per,
                              double        inf_per,
                              double        t_end = 250.0,
                              double        dt = 0.01) {
  
  // By design: seed only in unvaccinated I1; distribution across groups from NGM eigenvector.
  //
  // Convention for offset_start_date (time of seeding, in days relative to t = 0):
  //   offset_start_date < 0 : seed |offset| days BEFORE t = 0
  //   offset_start_date > 0 : seed  offset  days AFTER  t = 0 (disease-free until then)
  //   offset_start_date = 0 : seed at t = 0
  // Output always has rows t = 0, 1, ..., t_end.
  
  int    ng = pop.size();
  double lat_rate = 2.0 / lat_per;
  double inf_rate = 2.0 / inf_per;
  
  if (cij.nrow() != ng || cij.ncol() != ng || susc.size() != ng ||
      vacc_cov.size() != ng || ve_inf.size() != ng) {
    stop("Dimension mismatch in inputs");
  }
  
  // ── Compute R0 ──────────────────────────────────
  NumericVector pop_susc(ng);
  
  for (int ii = 0; ii < ng; ii++) {
    pop_susc[ii] = susc[ii] * (pop[ii] - ve_inf[ii] * vacc_cov[ii]);
  }
  
  arma::vec dom_eigvec;
  double R0 = compute_R0(pop_susc, cij, trans, inf_per, dom_eigvec);
  
  if (R0 < 1) {
    Rcpp::Rcout << "R0: " << R0 << std::endl;
    Rcpp::warning("Check R0 < 1.");
  }
  
  // ── Initialise compartments at disease-free equilibrium (no seed yet) ────
  NumericVector S(ng),  E1(ng),  E2(ng),  I1(ng),  I2(ng),  R(ng),  V(ng),  cumI(ng);
  NumericVector Sv(ng), E1v(ng), E2v(ng), I1v(ng), I2v(ng), Rv(ng), cumIv(ng);
  
  for (int ii = 0; ii < ng; ii++) {
    S[ii]  = (pop[ii] - vacc_cov[ii]) * susc[ii];
    R[ii]  = (pop[ii] - vacc_cov[ii]) * (1.0 - susc[ii]);
    
    Sv[ii] = (1.0 - ve_inf[ii]) * vacc_cov[ii] * susc[ii];
    Rv[ii] = (1.0 - ve_inf[ii]) * vacc_cov[ii] * (1.0 - susc[ii]);
    V[ii]  = ve_inf[ii] * vacc_cov[ii];
    // All E, I and cumI compartments start at zero; seed is added at seed_step
  }
  
  
  // ── Derivative vectors (reused in every step) ────────────────────────────
  NumericVector I_tot(ng), lambda(ng), newInf(ng), newInfv(ng);
  NumericVector progE1(ng), progE2(ng), progI1(ng), progI2(ng);
  NumericVector progE1v(ng), progE2v(ng), progI1v(ng), progI2v(ng);
  
  
  
  // ── Time grid ────────────────────────────────────────────────────────────
  int seed_step      = (int) std::round(offset_start_date / dt);  // step at which seed is introduced
  int n_steps        = (int) std::round(t_end / dt) + 1;          // steps 0, ..., t_end/dt
  int first_step     = std::min(0, seed_step);                    // start early if seeding before t = 0
  int n_out          = (int) std::round(t_end) + 1;
  int steps_per_unit = (int) std::round(1.0 / dt);
  
  if (seed_step >= n_steps) {
    Rcpp::warning("Seeding after t_end: no epidemic in output.");
  }
  
  NumericMatrix out(n_out, 2*ng + 1);
  int out_row = 0;
  
  
  // ── Main ODE loop ─────────────────────────────────────────────────────────
  for (int step = first_step; step < n_steps; step++) {
    
    double t = step * dt;   // computed from step: no accumulated floating-point drift
    
    // ── Seed (unvaccinated I1 only) ──
    if (step == seed_step) {
      for (int ii = 0; ii < ng; ii++) {
        double seed = std::min((double) dom_eigvec[ii], (double) S[ii]);   // never seed more than available
        S[ii]    -= seed;
        I1[ii]   += seed;
        cumI[ii] += seed;
      }
    }
    
    // ── Record state at time t (before the update, so the label is exact) ──
    if (step >= 0 && step % steps_per_unit == 0 && out_row < n_out) {
      
      out(out_row, 0) = std::round(t);
      
      for (int ii = 0; ii < ng; ii++) {
        out(out_row, ii+1)    = cumI[ii];
        out(out_row, ii+1+ng) = cumIv[ii];
      }
      
      out_row++;
      
    }
    
    // ── Force of infection ──
    for (int ii = 0; ii < ng; ii++) {
      I_tot[ii] = I1[ii] + I2[ii] + I1v[ii] + I2v[ii];
    }
    
    for (int ii = 0; ii < ng; ii++) {
      double s = 0.0;
      for (int jj = 0; jj < ng; jj++) {
        s += cij(ii, jj) * I_tot[jj];
      }
      lambda[ii] = trans * s;
    }
    
    // ── Rates ──
    for (int ii = 0; ii < ng; ii++) {
      newInf[ii]  = lambda[ii]*S[ii];
      progE1[ii]  = lat_rate*E1[ii];
      progE2[ii]  = lat_rate*E2[ii];
      progI1[ii]  = inf_rate*I1[ii];
      progI2[ii]  = inf_rate*I2[ii];
      
      newInfv[ii] = lambda[ii]*Sv[ii];
      progE1v[ii] = lat_rate*E1v[ii];
      progE2v[ii] = lat_rate*E2v[ii];
      progI1v[ii] = inf_rate*I1v[ii];
      progI2v[ii] = inf_rate*I2v[ii];
    }
    
    // ── Euler update ──
    for (int ii = 0; ii < ng; ii++) {
      double dn = dt*newInf[ii];
      S[ii]   -= dn;
      E1[ii]  += dn              - dt*progE1[ii];
      E2[ii]  += dt*(progE1[ii]  - progE2[ii]);
      I1[ii]  += dt*(progE2[ii]  - progI1[ii]);
      I2[ii]  += dt*(progI1[ii]  - progI2[ii]);
      R[ii]   += dt* progI2[ii];
      
      double dnv = dt*newInfv[ii];
      Sv[ii]  -= dnv;
      E1v[ii] += dnv             - dt*progE1v[ii];
      E2v[ii] += dt*(progE1v[ii] - progE2v[ii]);
      I1v[ii] += dt*(progE2v[ii] - progI1v[ii]);
      I2v[ii] += dt*(progI1v[ii] - progI2v[ii]);
      Rv[ii]  += dt* progI2v[ii];
      
      cumI[ii]  += dt*progE2[ii];    // E2 → I1 flow (onset of infectiousness)
      cumIv[ii] += dt*progE2v[ii];
    }
    
  }
  
  return out;
  
}


