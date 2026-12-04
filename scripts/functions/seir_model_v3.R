## SEIR MODEL FOR DUMMY DATA PRODUCTION ##

# suppressPackageStartupMessages(library(odin))
Rcpp::sourceCpp('scripts/seir_model_v3.cpp')

#### RUN SEIR MODEL ####

run_model_v3 <- function(pop,
                         vacc_cov,
                         ve_inf,
                         offset_start_date,
                         cm,
                         trans,
                         susc,
                         lat_per,
                         inf_per,
                         t_end = 300) {
  
  # susceptibility is age-specific
  if (length(susc) != dim(cm)[1]) { 
    susc <- rep(susc, dim(cm)[1]/length(susc))
  }
  
  # absolute proportions of subpopulations susceptible
  if (sum(susc > 1) > 0) {stop('Some susceptibility more than 100%')}
  
  # call C++ solver
  raw <- run_seir_cpp_v3(pop = pop,
                         cij = cm,
                         vacc_cov = vacc_cov,
                         ve_inf = ve_inf,
                         offset_start_date = offset_start_date,
                         # offset_start_date = 50,
                         trans = trans,
                         susc = susc,
                         lat_per = lat_per,
                         inf_per = inf_per,
                         t_end = t_end,
                         # t_end = 200,
                         dt = 0.01)
  
  # raw is matrix: col 1 = t, cols 2:(ng+1) = cumI per group
  ng  <- (ncol(raw) - 1)/2
  out <- data.table(raw)
  setnames(out, c('t', paste0('cumI[', 1:ng, ']'), paste0('cumIv[', 1:ng, ']')))
  
  out_formatted <- tidy_output(out)
  
  ## infections = cumulative(t) - cumulative(t-1)
  # setorder(out_formatted, age_grp, imd_quintile, risk_level, vaccinated, t)
  out_formatted[, infections := value - shift(value, fill = 0), 
                by = .(age_grp, imd_quintile, risk_level, vaccinated)]
  
  out_formatted[, c('compartment','value') := NULL]
  
  return(out_formatted)
  
}

#### FORMATTING EPI DATA FUNCTIONS ####

make_group_lookup <- function() {
  
  base_df <- expand.grid(
    age_grp = List_Age_Groups_Names,
    imd_quintile = paste0(1:N_IMD_Groups)) %>%
    arrange(imd_quintile, age_grp)
  
  # demographic groups
  base_df$demo_index <- 1:nrow(base_df)
  
  # Duplicate for risk groups
  low  <- base_df %>% mutate(risk_level = "low",  group = demo_index)
  high <- base_df %>% mutate(risk_level = "high", group = demo_index + nrow(base_df))
  
  bind_rows(low, high) %>%
    arrange(group) %>% 
    mutate(group = as.character(group))
  
}

tidy_output <- function(out_dt) {
  
  lookup <- make_group_lookup()
  
  long_dt <- melt.data.table(out_dt, id.vars='t')
  
  long_dt[, vaccinated := grepl('v', long_dt$variable)]
  long_dt[, variable := gsub('v', '', long_dt$variable)]
  long_dt[, compartment := gsub("(.+)\\[(\\d+)\\]", "\\1", long_dt$variable)]
  long_dt[, group := gsub("(.+)\\[(\\d+)\\]", "\\2", long_dt$variable)]
  long_dt[, variable := NULL]
  
  long_dt[compartment %in% c('E1','E2'), compartment := "E"]
  long_dt[compartment %in% c('I1','I2'), compartment := "I"]
  
  long_dt <- long_dt[, lapply(.SD, sum), by = c('t','vaccinated','compartment','group')]
  
  long_dt <- long_dt[lookup, on = "group"]
  
  long_dt$imd_quintile <- as.numeric(long_dt$imd_quintile)
  
  return(long_dt[, c('t','age_grp','imd_quintile','risk_level','vaccinated','compartment','value')])
  
}

#### EXPAND CONTACT MATRIX ####

expand_contact_matrix <- function(c45) {
  
  ndim <- nrow(c45)
  
  stopifnot(nrow(c45) == ncol(c45))
  
  # Create empty 90x90 matrix
  c90 <- matrix(0, nrow = 2*ndim, ncol = 2*ndim)
  
  # Fill all 4 quadrants with same matrix
  c90[1:ndim, 1:ndim]  <- c45   # low → low
  c90[1:ndim, (ndim+1):(2*ndim)]   <- c45   # low → high
  c90[(ndim+1):(2*ndim), 1:ndim]   <- c45   # high → low
  c90[(ndim+1):(2*ndim), (ndim+1):(2*ndim)] <- c45   # high → high
  
  return(c90)
}

#### R0 ####

R0_func <- function(susceptibility,
                    inf_period,
                    beta_in,
                    cm_in,
                    vector_effective_population = NULL, # population - VE_INF * vaccinated_population (per group)
                    per_capita = F, # T if contact matrix 'cm_in' is per capita, F if not
                    R0assumed = NULL,
                    return_beta = F) {
  
  ng = dim(cm_in)[1]
  
  if (is.null(R0assumed) && return_beta) {
    stop("R0assumed needed when return_beta = TRUE")
  }
  
  if (!is.null(colnames(cm_in)) && (substr(colnames(cm_in)[1],1,1) != substr(colnames(cm_in)[2],1,1))) {
    stop("Contact matrix not arranged by IMD first!")
  }
  
  if (length(susceptibility) > 1) { # age-specific susceptibility
    stopifnot(ng %% length(susceptibility) == 0)
    susceptibility <- rep(susceptibility, ng/length(susceptibility))
  }
  
  if (per_capita) {
    if (is.null(vector_effective_population)) {
      stop("Need population sizes")
    }
    stopifnot(length(vector_effective_population) == ng)
    
    # ngm[ii,jj] = beta_in * inf_period * susceptibility[ii] * vector_effective_population[ii] * cm_in[ii,jj] 
    ngm <- beta_in * inf_period * susceptibility * vector_effective_population * cm_in
  } else {
    # ngm[ii,jj] =  beta_in * inf_period * susceptibility[ii] * cm_in[ii,jj] 
    ngm <- beta_in * inf_period * susceptibility * cm_in
  }
  
  # max EV
  EVs = eigen(ngm)$values
  R00 = max(Mod(EVs))
  
  if (return_beta) {
    return(R0assumed/(R00/beta_in))  
  } else {
    return(R00)
  }
  
}

#### FIND LAST MONDAY ####

last_monday <- function(dates){
  
  dates <- as.Date(dates)
  as.Date(dates - ((as.integer(format(dates, "%u")) - 1) %% 7))
  
}


# 
# out_formatted_summarized <- out_formatted %>%
#   group_by(t) %>%
#   summarize(infections = sum(infections)) %>%
#   filter(t > 0)
# 
# ggplot(data = out_formatted_summarized) +
#   geom_line(aes(x = t, y = infections))


