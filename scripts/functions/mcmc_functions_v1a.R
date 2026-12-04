#### MCMC FUNCTIONS ####

TEXT_SAVE_DIR <- file.path("mcmc_output")
if(!dir.exists(TEXT_SAVE_DIR)){dir.create(TEXT_SAVE_DIR)}

## MCMC FITTING ##
run_mcmc_inference_v1a <- function(demography_input,
                                   known_pars,
                                   vaccinated_input,
                                   list_subtypes,
                                   subtype_season,
                                   cm_input, 
                                   epidemic_to_fit, 
                                   epid_periods_input,
                                   coverage_rates,
                                   care_delays,
                                   initial_parameters,
                                   save_all = F,
                                   n_samples, 
                                   nburn, 
                                   thinning,
                                   n_chains,
                                   txt_output = NULL) {
  
  # set up priors and lower/upper bounds
  {
    # IGPR and IHR centred roughly around the crude estimates (based on attack rate etc.)
    prim_beta  <- beta_pars(initial_parameters[6], 200) 
    sec_beta   <- beta_pars(initial_parameters[12], 200)
    # Susceptibility beta distributed, mean at 0.5
    shape1_susc <- 2
    shape2_susc <- 2
    # R0 centered at 2 
    r0_mean <- 2
    r0_sd   <- 0.4
    # IMD splines normal around 0
    imd_mean <- 0
    imd_sd <- 0.5
    
    ## set bounds
    min_trans <- 0; max_trans <- 1
    min_susc <- 0; max_susc <- 1
    min_r0 <- 1; max_r0 <- 4
    min_offset_start_date <- -62; max_offset_start_date <- 122
    min_reporting <- 0; max_reporting <- 1
    min_spline <- -log(5); max_spline <- log(5) # equivalent to IMD ratios at most
    # 5x higher/lower than each other in IMD 1 vs 3 or IMD 5 vs 3,
    # which would lead to huge ratios between IMD 1 and IMD 5 at the extremes
    
    ## set up sampler
    lower_vals <- rep(x = c(min_trans, 0), times = n_subtypes)
    
    upper_vals <- rep(x = c(max_trans, 60), times = n_subtypes)
    
  }
  
  
  ## SET UP DATA FRAMES ETC. ##
  
  epidemic_dt <- as.data.table(epidemic_to_fit)
  n_subtypes <- n_distinct(subtype_season$subtype)
  n_pars_per_subtype <- (length(initial_parameters) - 4)/n_subtypes
  year_start_season <- year(min(epidemic_to_fit$week_start))

  
  # DEzs sampler will require 3 chains
  n_pop_internal <- 3
  
  ll_call_count <- 0
  ll_total_calls <- nburn + n_samples*thinning
  mod_val <- if (ll_total_calls < 100) 10 else if (ll_total_calls < 2000) 100 else 1000
  
  txt_out <- file.path("mcmc_output", paste0("index_",txt_output, ".txt"))
  
  # LLcache <- new.env(hash = TRUE, parent = emptyenv())
  # 
  # make_key <- function(par) paste(sprintf("%.15g", par), collapse = "_")
  
  
  setorder(epidemic_dt, age_grp, imd_quintile, risk_level, week_start)
  
  # Pivot observed data longer
  observed_data <- melt(epidemic_dt, 
                        measure.vars = c("primary_care", "secondary_care"),
                        variable.name = "setting",
                        value.name = "observations")
  
  ## Shift observations by the care delays
  observed_data <- rbind(observed_data[setting == "primary_care"][, observations := shift(observations, n = -care_delays["primary"], fill = 0),
                                                                  by = .(age_grp, imd_quintile, risk_level, index)],
                         observed_data[setting == "secondary_care"][, observations := shift(observations, n = -care_delays["secondary"], fill = 0),
                                                                    by = .(age_grp, imd_quintile, risk_level, index)])
  
  
  epidemic_1 <- unique(subtype_season$subtype)[1]
  
  care_rates_primary_0 <- data.table(broad_age = rep(x = List_Broad_Age_Groups_Names, times = 2),
                                     risk_level = c(rep(x = "low", times = N_Broad_Age_Groups), rep(x = "high", times = N_Broad_Age_Groups)),
                                     primary_care = initial_parameters[6:11],
                                     subtype = epidemic_1)
  
  care_rates_secondary_0 <- data.table(broad_age = rep(x = List_Broad_Age_Groups_Names, times = 2),
                                       risk_level = c(rep(x = "low", times = N_Broad_Age_Groups), rep(x = "high", times = N_Broad_Age_Groups)),
                                       secondary_care = initial_parameters[12:17],
                                       subtype = epidemic_1)
  
  imd_spline_pars_0 <- data.table(primary = initial_parameters[1:2 + n_subtypes*n_pars_per_subtype],
                                  secondary = initial_parameters[3:4 + n_subtypes*n_pars_per_subtype])
  
  if (n_subtypes == 2) {
    
    epidemic_2 <- unique(subtype_season$subtype)[2]
    
    care_rates_primary_0 <- care_rates_primary_0 %>%
      bind_rows(data.table(broad_age = rep(x = List_Broad_Age_Groups_Names, times = 2),
                           risk_level = c(rep(x = "low", times = N_Broad_Age_Groups), rep(x = "high", times = N_Broad_Age_Groups)),
                           primary_care = initial_parameters[6:11 + n_pars_per_subtype],
                           subtype = epidemic_2))
    
    care_rates_secondary_0 <- care_rates_secondary_0 %>%
      bind_rows(data.table(broad_age = rep(x = List_Broad_Age_Groups_Names, times = 2),
                           risk_level = c(rep(x = "low", times = N_Broad_Age_Groups), rep(x = "high", times = N_Broad_Age_Groups)),
                           secondary_care = initial_parameters[12:17 + n_pars_per_subtype],
                           subtype = epidemic_2))
    
    }
  

  
  # Define the log likelihood function
  single_ll <- function(pars) {
    
    #### PARAMETERS: EPIDEMIC 1 ####
    transmissibility_1 <- pars[1]
    offset_start_date_1 <- pars[2]
    
    
    # any out-of-bounds proposals slipping past the prior
    if (any(is.na(pars)) || transmissibility_1 < min_trans || transmissibility_1 > max_trans ||
        offset_start_date_1 < min_offset_start_date || offset_start_date_1 > max_offset_start_date) {
      
      warning("Returning -Inf (prior out-of-bound)")
      
      # assign(make_key(pars), c(-Inf, -Inf, -Inf), envir = LLcache)
      
      return(-Inf)
      
    }
    
    if (n_subtypes == 2) {
      
      #### PARAMETERS: EPIDEMIC 2 ####
      transmissibility_2 <- pars[3]
      offset_start_date_2 <- pars[4]
      
      
      # any out-of-bounds proposals slipping past the prior
      if (any(is.na(pars)) || transmissibility_2 < min_trans || transmissibility_2 > max_trans ||
          offset_start_date_2 < min_offset_start_date || offset_start_date_2 > max_offset_start_date) {
        
        warning("Returning -Inf (prior out-of-bound)")
        
        # assign(make_key(pars), c(-Inf, -Inf, -Inf), envir = LLcache)
        
        return(-Inf)
        
      }
      
    }
    
    
    if (n_subtypes == 2) {
      
      #### RUNNING MULTIPLE EPIDEMICS ####
      epi_data_1_test <- simulate_data_v3(contact_matrix_age_imd_risk_pc = cm_input,
                                          known_pars = known_pars,
                                          input_start_of_season = year_start_season,
                                          input_offset_start_date = c(offset_start_date_1, offset_start_date_2),
                                          input_trans = c(transmissibility_1, transmissibility_2),
                                          input_susc = c(initial_parameters[2:4], initial_parameters[2:4+n_pars_per_subtype]),
                                          input_care_rates_primary = care_rates_primary_0,
                                          input_care_rates_secondary = care_rates_secondary_0,
                                          input_imd_spline_pars = imd_spline_pars_0,
                                          input_t_end = input_t_end)
      
      epi_data_1_test %>%
        mutate(date = lubridate::ymd("2023-09-01") + t) %>%
        mutate(week_start = last_monday(date)) %>%
        group_by(week_start, age_grp, imd_quintile, risk_level) %>%
        summarize(visits_primary = sum(visits_primary),
                  visits_secondary = sum(visits_secondary),
                  visits_primary_1 = sum(visits_primary_1),
                  visits_secondary_1 = sum(visits_secondary_1),
                  visits_primary_2 = sum(visits_primary_2),
                  visits_secondary_2 = sum(visits_secondary_2)) %>%
        arrange(risk_level, age_grp, imd_quintile) %>%
        tail()
      
      weekly_proportions <- epi_data_1_test %>%
        mutate(date = lubridate::ymd("2023-09-01") + t) %>%
        mutate(date_formatted = last_monday(date)) %>%
        group_by(date_formatted) %>%
        summarize(infections_1 = sum(infections_1),
                  modelled_infections = sum(infections)) %>%
        mutate(modelled_proportion = infections_1 / modelled_infections) %>%
        dplyr::select(-c("infections_1")) %>%
        drop_na() %>%
        ## IF 0, CHANGE TO VERY LOW NUMBER TO AVOID -INF LOG-LIKELIHOOD
        ## IF 1, CHANGE TO VERY HIGH NUMBER TO AVOID -INF LOG-LIKELIHOOD
        mutate(min_modelled_proportion = min(modelled_proportion[modelled_proportion != 0]),
               max_modelled_proportion = max(modelled_proportion[modelled_proportion != 1]),
               modelled_proportion = case_when(modelled_proportion == 0 ~ min_modelled_proportion/1e3,
                                               modelled_proportion == 1 ~ 1 - (1 - max_modelled_proportion)/1e3,
                                               T ~ modelled_proportion)) %>%
        select(!c(min_modelled_proportion, max_modelled_proportion))

      
      weekly_true_proportions <- subtype_season %>%
        filter(subtype == epidemic_1) %>% 
        rename(epidemic_1_positive = value) %>% 
        select(date_formatted, proportion, total_flu, epidemic_1_positive)
      
      weekly_props <- weekly_true_proportions %>% 
        left_join(weekly_proportions, by = "date_formatted") %>%
        drop_na()
      
      MODELLED_EPI <- epi_data_1_test %>%
        mutate(date = lubridate::ymd("2023-09-01") + t) %>%
        mutate(week_start = last_monday(date)) %>%
        group_by(week_start, age_grp, imd_quintile, risk_level) %>%
        summarize(visits_primary = sum(visits_primary),
                  visits_secondary = sum(visits_secondary)) %>%
        dplyr::rename(c("primary_care" = "visits_primary", "secondary_care" = "visits_secondary")) %>%
        pivot_longer(!c(week_start, age_grp, imd_quintile, risk_level), names_to = "setting", values_to = "expected_cases") %>%
        arrange(setting, risk_level, imd_quintile, age_grp, week_start) %>%
        data.table()
      
      
      # Merge subtype-specific data and aggregate
      MODELLED_EPI_OLD <- rbind(epi_data_1[[2]], epi_data_2[[2]])[, .(expected_cases = sum(expected_visits)),
                                                              by = list(week_start, age_grp, imd_quintile, risk_level, setting)] %>%
        arrange(setting, risk_level, imd_quintile, age_grp, week_start)

      
      epidemic_summary <- epi_data_1_test %>%
        left_join(reporting_long_1 %>%
                    filter(setting == "primary_care") %>%
                    dplyr::select(-c("setting")), by = c("age_grp", "imd_quintile", "risk_level")) %>%
        mutate(visits_primary_lad_strain_1 = rate * infections_1) %>%
        dplyr::select(-c("rate")) %>%
        left_join(reporting_long_2 %>%
                    filter(setting == "primary_care") %>%
                    dplyr::select(-c("setting")), by = c("age_grp", "imd_quintile", "risk_level")) %>%
        mutate(visits_primary_lad_strain_2 = rate * infections_2) %>%
        dplyr::select(-c("rate")) %>%
        group_by() %>%
        summarize(visits_primary_lad_strain_1 = sum(visits_primary_lad_strain_1),
                  visits_primary_lad_strain_2 = sum(visits_primary_lad_strain_2)) %>%
        ungroup() %>%
        mutate(total_visits_primary_lad = visits_primary_lad_strain_1 + visits_primary_lad_strain_2) %>%
        mutate(prop_strain_1 = visits_primary_lad_strain_1 / total_visits_primary_lad,
               prop_strain_2 = visits_primary_lad_strain_2 / total_visits_primary_lad)
 
      epidemic_summary <- determine_cumulative_totals(epi_data_1_test,
                                                      year_start_season,
                                                      reporting_long_1,
                                                      reporting_long_2)

    } else {
      
      #### RUNNING SINGLE EPIDEMIC ####
      epi_data_1 <- produce_epi_data_v1a(vaccinated_input = vaccinated_input,
                                         subtype_input = epidemic_1,
                                         offset_start_date_input = offset_start_date_1,
                                         cm_input = cm_input, 
                                         transmissibility = transmissibility_1,
                                         susceptibility_vec = susceptibility_vec_1,
                                         start_of_epidemic = as.Date(paste0("01-09-", year(epidemic_dt$week_start[1])),
                                                                     format = "%d-%m-%Y"),
                                         epid_periods_input = epid_periods_input,
                                         coverage_rates = coverage_rates,
                                         reporting_long = reporting_long_1)
      
      MODELLED_EPI <- epi_data_1[[2]] %>% dplyr::rename(c("expected_cases" = "expected_visits"))
      
    }
    
    
    # Merge with observed data
    time_series_joint <- merge(MODELLED_EPI, 
                               observed_data,
                               by = c("age_grp", "imd_quintile", "week_start", "risk_level", "setting"), 
                               all.x = F)
    
    # Add 1e-10 where time_series_joint$expected_cases is 0
    time_series_joint[expected_cases == 0, expected_cases := 1e-10]
    
    if (F) {
      time_series_joint %>% ## plot {observations} against {infections x reporting rates}
        ggplot() +
        theme_bw() +
        geom_line(aes(week_start, expected_cases, lty = risk_level, col = setting, group = interaction(setting, risk_level))) +
        geom_point(aes(week_start, observations, shape = risk_level, col = setting, group = interaction(setting, risk_level)),
                   alpha = 0.4) +
        facet_grid(age_grp ~ imd_quintile, scales = "free")
    }
    
    time_series_primary <- time_series_joint[setting == "primary_care",]
    time_series_secondary <- time_series_joint[setting == "secondary_care",]
    
    # Vectorised log likelihood, primary care
    ll_1 <- sum(dpois(x = time_series_primary$observations,
                      lambda = time_series_primary$expected_cases,
                      log  = TRUE), na.rm = TRUE)
    
    # Vectorised log likelihood, secondary care
    ll_2 <- sum(dpois(x = time_series_secondary$observations,
                      lambda = time_series_secondary$expected_cases,
                      log = TRUE), na.rm = TRUE)
    
    # if (n_subtypes == 2) {
    #   
    #   # Vectorised log-likelihood, subtype proportions
    #   ll_3 <- sum(dbinom(x = weekly_props$epidemic_1_positive,
    #                      size = weekly_props$total_flu,
    #                      p = weekly_props$modelled_proportion,
    #                      log = TRUE), na.rm = TRUE)
    #   
    # } else { ll_3 <- 0 }
    
    # assign(make_key(pars), c(ll_1, ll_2, ll_3), envir = LLcache)
    
    total_ll <- ll_1 + ll_2
    
    # total_ll <- ll_1 + ll_2 + ll_3
    
    if (is.nan(total_ll) | is.infinite(total_ll)) {
      
      warning("Returning -Inf (total_ll is NA or Inf)")
      
      return(-Inf)
      
    }
    
    return(total_ll)
    
  }
  
  llikelihood <- function(pars) {
    
    if (ll_call_count == 0) { ll_start_time <<- Sys.time() }
    ll_call_count <<- ll_call_count + 1
    if (ll_call_count %% mod_val == 0) {
      now_time <- Sys.time()
      elapsed <- as.numeric(difftime(now_time, ll_start_time, units = 'mins'))
      rate <- ll_call_count / elapsed
      remaining <- (ll_total_calls - ll_call_count) / rate
      writeLines(sprintf("INDEX %s: Generation %d / %d (%.1f%%) | Elapsed: %.1f min \n 
        Est. remaining: %.1f min | Time per 1000 iterations: %.1f min \n  
        Last updated: %s",
                         txt_output, ll_call_count, ll_total_calls,
                         100 * ll_call_count / ll_total_calls, elapsed, remaining, 1000 / rate, as.character(now_time)),
                 txt_out)
    }
    
    if (is.matrix(pars)) {
      
      res <- lapply(seq_len(nrow(pars)), function(j) single_ll(pars[j, ]))
      
      return(unlist(res))
      
    } else {
      
      return(single_ll(pars))
      
    }
    
  }
  
  
  
  # TODO Should these be lognormal instead?
  
  
  llprior <- function(pars) {
    
    R0_1 <- R0_func(susceptibility = susceptibility_vec_1,
                    inf_period = epid_periods_input[2],
                    beta_in = pars[1],
                    cm_in = cm_input,
                    per_capita = T,
                    population_vector = demography_input$population)
    
    
    if (
      
      ## TRANSMISSIBILITY
      pars[1] < min_trans || pars[1] > max_trans || R0_1 < min_r0 || R0_1 > max_r0 ||
      
      ## INITIAL INFECTED
      pars[2] < 0 || pars[2] > 60) {
      
      warning("Returning -Inf in llprior (parameters out-of-bound)")
      
      return(-Inf)
      
    }
    
    ## SECOND SUBTYPE
    if (n_subtypes == 2) {
      
      R0_2 <- R0_func(susceptibility = susceptibility_vec_2,
                      inf_period = epid_periods_input[2],
                      beta_in = pars[3],
                      cm_in = cm_input,
                      per_capita = T,
                      population_vector = demography_input$population)
      
      if (
        
        ## TRANSMISSIBILITY
        pars[3] < min_trans || pars[3] > max_trans || R0_2 < min_r0 || R0_2 > max_r0 ||
        
        ## INITIAL INFECTED
        pars[4] < 0 || pars[4] > 60) {
        
        warning("Returning -Inf in llprior (parameters out-of-bound)")
        
        return(-Inf)
        
      }
      
    }
    
    ## IMD SPLINES
    if (any(initial_parameters[1:4 + n_subtypes*n_pars_per_subtype] < min_spline) ||
        any(initial_parameters[1:4 + n_subtypes*n_pars_per_subtype] > max_spline)) {return(-Inf)}
    
    lprob <- 0
    
    # Scaled normal prior on R0 (pnorm(min_r0) is the log normalising constant)
    log_norm_const <- log(pnorm(max_r0, r0_mean, r0_sd, lower.tail = TRUE, log.p = FALSE) -
                            pnorm(min_r0, r0_mean, r0_sd, lower.tail = TRUE, log.p = FALSE))
    lprob <- lprob + dnorm(R0_1, mean = r0_mean, sd = r0_sd, log = TRUE) - log_norm_const
    # Uniform prior on transmissibility 
    lprob <- lprob + dunif(unname(pars[1]), min = min_trans, max = max_trans, log = TRUE)
    # Beta prior on susceptibility
    # lprob <- lprob + sum(dbeta(unname(initial_parameters[2:4]), shape1 = shape1_susc, shape2 = shape2_susc, log = TRUE))
    # Uniform prior on initial infected
    # lprob <- lprob + dunif(unname(pars[2]), min = min_log_init_inf, max = max_log_init_inf, log = TRUE)
    lprob <- lprob + dnorm(unname(pars[2]), mean = 28, sd = 14, log = TRUE)
    # # Beta prior on primary care reporting rates (pars 5:10), centred at 2%
    # lprob <- lprob + sum(dbeta(initial_parameters[6:11], 
    #                            shape1 = prim_beta['a'], 
    #                            shape2 = prim_beta['b'], log = TRUE))
    # # Beta prior on secondary care reporting rates (pars 11:16), centred at 0.5%
    # lprob <- lprob + sum(dbeta(initial_parameters[12:17], 
    #                            shape1 = sec_beta['a'], 
    #                            shape2 = sec_beta['b'], log = TRUE))
    
    if (n_subtypes == 2) {
      
      # priors on second set of epi parameters
      lprob <- lprob + dnorm(R0_2, mean = r0_mean, sd = r0_sd, log = TRUE) - log_norm_const
      
      lprob <- lprob + dunif(unname(pars[3]), min = min_trans, max = max_trans, log = TRUE)
      
      # lprob <- lprob + sum(dbeta(unname(initial_parameters[2:4 + n_pars_per_subtype]), shape1 = shape1_susc, shape2 = shape2_susc, log = TRUE))
      
      # lprob <- lprob + dunif(unname(pars[4]), min = min_log_init_inf, max = max_log_init_inf, log = TRUE)
      
      lprob <- lprob + dnorm(unname(pars[4]), mean = 28, sd = 14, log = TRUE)
      
      # lprob <- lprob + sum(dbeta(initial_parameters[6:11 + n_pars_per_subtype], 
      #                            shape1 = prim_beta['a'], 
      #                            shape2 = prim_beta['b'], log = TRUE))
      # 
      # lprob <- lprob + sum(dbeta(initial_parameters[12:17 + n_pars_per_subtype], 
      #                            shape1 = sec_beta['a'], 
      #                            shape2 = sec_beta['b'], log = TRUE))
      
    }
    
    # Normal prior on spline parameters
    # lprob <- lprob + sum(dnorm(unname(initial_parameters[1:4 + n_subtypes*n_pars_per_subtype]), mean = imd_mean, sd = imd_sd, log = TRUE))
    
    return(lprob)
    
  }
  
  
  sampler <- function(n = 1) {
    
    out <- matrix(NA, nrow = n, ncol = 2*n_subtypes)
    
    for (j in 1:n) {
      
      repeat {
        valid <- FALSE
        while (!valid){
          repeat {
            R0_1 <- rnorm(1, mean = r0_mean, sd = r0_sd)
            if (R0_1 >= min_r0 && R0_1 <= max_r0) break
          }
          if (n_subtypes == 2) {
            repeat {
              R0_2 <- rnorm(1, mean = r0_mean, sd = r0_sd)
              if (R0_2 >= min_r0 && R0_2 <= max_r0) break
            }
          }
          
          # susc_1 <- rbeta(3, shape1_susc, shape2_susc)
          
          trans_1 <- R0_func(susceptibility = fcn_assign_ages(list_values_broad_age_groups = c(initial_parameters[2],
                                                                                               initial_parameters[3],
                                                                                               initial_parameters[4])),
                             inf_period = epid_periods_input[2],
                             beta_in = 1,
                             cm_in = cm_input,
                             per_capita = TRUE,
                             population_vector = demography_input$population,
                             R0assumed = R0_1,
                             return_beta = TRUE)
          
          if (n_subtypes == 2) {
            
            # susc_2 <- rbeta(3, shape1_susc, shape2_susc)
            
            trans_2 <- R0_func(susceptibility = fcn_assign_ages(list_values_broad_age_groups = c(initial_parameters[2],
                                                                                                 initial_parameters[3],
                                                                                                 initial_parameters[4])),
                               inf_period = epid_periods_input[2],
                               beta_in = 1,
                               cm_in = cm_input,
                               per_capita = TRUE,
                               population_vector = demography_input$population,
                               R0assumed = R0_2,
                               return_beta = TRUE)
            
          }
          
          if (n_subtypes == 2) {
            
            if(trans_1 >= min_trans & trans_1 <= max_trans & 
               trans_2 >= min_trans & trans_2 <= max_trans) valid <- TRUE
            
          } else {
            
            if (trans_1 >= min_trans & trans_1 <= max_trans) valid <- TRUE
            
          }
          
        }
        
        # Check trans is within bounds
        if (trans_1 < min_trans | trans_1 > max_trans) next
        
        if (n_subtypes == 2) {
          if (trans_2 < min_trans | trans_2 > max_trans) next
        }
        
        out[j, ] <- if(n_subtypes == 2){
          
          c(trans_1, min(max(rnorm(n = 1, mean = 28, sd = 14), 0), 60),
            trans_2, min(max(rnorm(n = 1, mean = 28, sd = 14), 0), 60))      
          
        } else {
          
          c(trans_1, min(max(rnorm(n = 1, mean = 28, sd = 14), 0), 60))
          
        }
        
        break
        
      }
      
    }
    
    return(out)
    
  }
  
  ## prior
  prior <- createPrior(density = llprior, 
                       sampler = sampler,
                       lower = lower_vals,
                       upper = upper_vals)
  
  bayesianSetup <- createBayesianSetup(likelihood = llikelihood, 
                                       prior = prior,
                                       parallel = "external")
  
  start <- lapply(seq_len(n_chains), function(i) prior$sampler(n_pop_internal))
  
  if (n_chains == 1) {
    
    start <- start[[1]]
    
  }
  
  settings <- list(iterations = (nburn + n_samples*thinning) * n_pop_internal,
                   burnin = nburn * n_pop_internal,
                   # thin = thinning,
                   message = T,
                   nrChains = n_chains,
                   startValue = start)
  
  out <- runMCMC(bayesianSetup = bayesianSetup, sampler = "DEzs", settings = settings)
  
  return(out)
  
  # samp <- getSample(out, start = nburn + 1, thin = thinning, coda = TRUE)
  # 
  # nPar <- out[[1]]$setup$numPars
  # 
  # lookupComponents <- function(chainMat, cache, nPar) {
  #   parMat <- chainMat[, 1:nPar, drop = FALSE]
  #   comp <- t(apply(parMat, 1, function(par) {
  #     val <- mget(make_key(par), envir = cache, ifnotfound = list(c(NA_real_, NA_real_, NA_real_)))[[1]]
  #     val
  #   }))
  #   colnames(comp) <- c("LL1", "LL2","LL3")
  #   coda::mcmc(cbind(chainMat, comp))
  # }
  # 
  # LLcomponents <- if (coda::is.mcmc.list(out[[1]]$chain)) {
  #   coda::as.mcmc.list(lapply(out[[1]]$chain, lookupComponents, cache = LLcache, nPar = nPar))
  # } else {
  #   lookupComponents(out[[1]]$chain, LLcache, nPar)
  # }
  # 
  # for (sample in 1:length(samp)) {
  #   
  #   samp[[sample]] <- cbind(samp[[sample]], 
  #                           LLcomponents[[sample]][nburn + thinning*(1:n_samples), c('LP','LL','LPr','LL1','LL2','LL3')])
  #   
  # }
  # 
  # if (save_all) {
  #   
  #   return(out)
  #   
  # } else {
  #   
  #   return(samp)
  #   
  # }
  
}


