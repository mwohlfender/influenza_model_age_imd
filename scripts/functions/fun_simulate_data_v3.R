
# suppressPackageStartupMessages(library(odin))
Rcpp::sourceCpp('scripts/seir_model_v3.cpp')

simulate_data_v3 <- function(contact_matrix_age_imd_risk_pc,
                             known_pars,
                             input_start_of_season,
                             input_offset_start_date,
                             input_trans,
                             input_susc,
                             input_care_rates_primary,
                             input_care_rates_secondary,
                             input_imd_spline_pars,
                             input_t_end) {
  
  ng <- nrow(Table_Age_Groups_IMD_Quintiles)
  ndim <- nrow(contact_matrix_age_imd_risk_pc)
  stopifnot(ndim == 2 * ng, !anyNA(contact_matrix_age_imd_risk_pc))
  
  
  epid_periods <- known_pars$epid_periods
  
  coverage_rates <- known_pars$proportion_observed %>% filter(year == input_start_of_season)
  
  vaccinated_data_seasonal <- known_pars$vaccinated_data %>%
    filter(start_of_season == input_start_of_season) %>%
    mutate(age_grp = factor(age_grp, levels = List_Age_Groups_Names)) %>%
    arrange(subtype, desc(risk_level), imd_quintile, age_grp)
  
  list_subtypes <- known_pars$table_years_subtypes %>%
    filter(start_of_season == input_start_of_season) %>%
    pull(subtype) %>%
    unique() %>%
    sort()
  
  n_subtypes <- length(list_subtypes)
  
  
  ## PROCESS DATA ####
  
  ### population data strain 1 ####
  vaccinated_data_seasonal_no_rep_1 <- vaccinated_data_seasonal %>%
    filter(subtype == list_subtypes[1]) %>%
    arrange(desc(risk_level), imd_quintile, age_grp)
  
  
  ### susceptibility strain 1 ####
  vec_susc_age_1 <- fcn_assign_ages(list_values_broad_age_group = c(input_susc[1], input_susc[2], input_susc[3]))
  vec_susc_age_imd_risk_1 <- rep(x = vec_susc_age_1, times = ndim/length(vec_susc_age_1))
  
  
  ### relative IMD rates ####
  rel_imd_rep_rates <- data.frame(imd_quintile = 1:5,
                                  rel_primary_rates = imd_spline(input_imd_spline_pars$primary),
                                  rel_secondary_rates = imd_spline(input_imd_spline_pars$secondary))
  
  
  ### reporting rates strain 1 ####
  care_rates_1 <- input_care_rates_primary %>%
    filter(subtype == list_subtypes[1]) %>%
    left_join(input_care_rates_secondary %>%
                filter(subtype == list_subtypes[1]),
              by = c("broad_age", "risk_level", "subtype"))
  
  care_rates_age_1 <- data.table(cross_join(care_rates_1, Table_Broad_Ages_Age_Groups))[broad_age.x == broad_age.y, ]
  care_rates_age_1[, c('broad_age.x', 'broad_age.y') := NULL]
  
  reporting_rates_1 <- cross_join(care_rates_age_1, rel_imd_rep_rates) %>%
    mutate(primary_care = primary_care*rel_primary_rates,
           secondary_care = secondary_care*rel_secondary_rates) %>%
    select(!c(rel_primary_rates, rel_secondary_rates)) %>%
    dplyr::relocate(c("age_grp", "imd_quintile", "risk_level", "primary_care", "secondary_care"))
  
  
  if (n_subtypes == 2) {
    
    ### population data strain 2 ####
    vaccinated_data_seasonal_no_rep_2 <- vaccinated_data_seasonal %>%
      filter(subtype == list_subtypes[2]) %>%
      arrange(desc(risk_level), imd_quintile, age_grp)
    
    
    ### susceptibility strain 2 ####
    vec_susc_age_2 <- fcn_assign_ages(list_values_broad_age_group = c(input_susc[4], input_susc[5], input_susc[6]))
    vec_susc_age_imd_risk_2 <- rep(x = vec_susc_age_2, times = ndim/length(vec_susc_age_2))
    
    
    ### reporting rates strain 2 ####
    care_rates_2 <- input_care_rates_primary %>%
      filter(subtype == list_subtypes[2]) %>%
      left_join(input_care_rates_secondary %>%
                  filter(subtype == list_subtypes[2]),
                by = c("broad_age", "risk_level", "subtype"))
    
    care_rates_age_2 <- data.table(cross_join(care_rates_2, Table_Broad_Ages_Age_Groups))[broad_age.x == broad_age.y, ]
    care_rates_age_2[, c('broad_age.x', 'broad_age.y') := NULL]
    
    reporting_rates_2 <- cross_join(care_rates_age_2, rel_imd_rep_rates) %>%
      mutate(primary_care = primary_care*rel_primary_rates,
             secondary_care = secondary_care*rel_secondary_rates) %>%
      select(!c(rel_primary_rates, rel_secondary_rates)) %>%
      dplyr::relocate(c("age_grp", "imd_quintile", "risk_level", "primary_care", "secondary_care"))
    
  }
  
  
  ## RUN MODEL ####
  
  ### strain 1 ####
  
  # call C++ solver
  raw_1 <- run_seir_cpp_v3(pop = vaccinated_data_seasonal_no_rep_1$pop,
                           cij = contact_matrix_age_imd_risk_pc,
                           vacc_cov = vaccinated_data_seasonal_no_rep_1$vaccinated_population,
                           ve_inf = vaccinated_data_seasonal_no_rep_1$VE_INF,
                           offset_start_date = input_offset_start_date[1],
                           trans = input_trans[1],
                           susc = vec_susc_age_imd_risk_1,
                           lat_per = epid_periods[1],
                           inf_per = epid_periods[2],
                           t_end = input_t_end,
                           dt = 0.01)
  
  # raw is matrix: col 1 = t, cols 2:(2*ndim+1) = cumI per group
  out_1 <- data.table(raw_1)
  setnames(out_1, c("t", paste0("cumI[", 1:ndim, "]"), paste0("cumIv[", 1:ndim, "]")))
  out_1_tidy <- tidy_output(out_1)
  
  
  if (n_subtypes == 2) {
    
    ### strain 2 ####
    
    # call C++ solver
    raw_2 <- run_seir_cpp_v3(pop = vaccinated_data_seasonal_no_rep_2$pop,
                             cij = contact_matrix_age_imd_risk_pc,
                             vacc_cov = vaccinated_data_seasonal_no_rep_2$vaccinated_population,
                             ve_inf = vaccinated_data_seasonal_no_rep_2$VE_INF,
                             offset_start_date = input_offset_start_date[2],
                             trans = input_trans[2],
                             susc = vec_susc_age_imd_risk_2,
                             lat_per = epid_periods[1],
                             inf_per = epid_periods[2],
                             t_end = input_t_end,
                             dt = 0.01)
    
    # raw is matrix: col 1 = t, cols 2:(2*ndim+1) = cumI per group
    out_2 <- data.table(raw_2)
    setnames(out_2, c("t", paste0("cumI[", 1:ndim, "]"), paste0("cumIv[", 1:ndim, "]")))
    out_2_tidy <- tidy_output(out_2)
    
  }
  
  
  
  ## PROCESS MODEL OUTPUT ####
  if (n_subtypes == 1) {
    
    out_formatted <- out_1_tidy
    
    # infections = cumulative(t) - cumulative(t-1)
    setorder(out_formatted, age_grp, imd_quintile, risk_level, vaccinated, t)
    out_formatted[, infections := value - shift(value, fill = 0), by = .(age_grp, imd_quintile, risk_level, vaccinated)]
    out_formatted[, c("compartment") := NULL]
    
    out_formatted[, subtype := list_subtypes[1]]
    out_formatted_vaccinated <- vaccinated_data_seasonal_no_rep_1
    out_formatted_vaccinated[, c("vaccinated_proportion", "broad_age", "lad21cd", "lad21nm", "p_engreg",
                                 "risk_proportion", "pop", "start_of_season", "vaccinated_population", "effectively_vaccinated_population") := NULL]
    out_formatted <- out_formatted[out_formatted_vaccinated, on = c("age_grp", "imd_quintile", "risk_level", "subtype")]
    # join model output and data coverage
    out_formatted <- out_formatted[coverage_rates, on = c("age_grp", "imd_quintile", "risk_level", "vaccinated")]
    out_formatted[, c("pop_lad", "pop_gp", "year") := NULL]
    out_formatted <- out_formatted[reporting_rates_1, on = c("age_grp", "imd_quintile", "risk_level", "subtype")]
    out_formatted[VE_HOSP >= VE_INF & vaccinated, secondary_care := secondary_care*((1 - VE_HOSP)/(1 - VE_INF))]
    out_formatted[, c("subtype", "VE_HOSP", "VE_INF") := NULL]
    out_formatted[, infections_gp_area := prop * infections]
    out_formatted[, visits_primary := primary_care * infections_gp_area]
    out_formatted[, visits_secondary := secondary_care * infections_gp_area]
    out_formatted[, c("prop", "primary_care", "secondary_care") := NULL]
    
  }
  
  if (n_subtypes == 2) {
    
    out_formatted <- out_1_tidy
    
    # infections = cumulative(t) - cumulative(t-1)
    setorder(out_formatted, age_grp, imd_quintile, risk_level, vaccinated, t)
    out_formatted[, infections := value - shift(value, fill = 0), by = .(age_grp, imd_quintile, risk_level, vaccinated)]
    out_formatted[, value_1 := value]
    out_formatted[, infections_1 := infections]
    out_formatted[, c("value", "infections", "compartment") := NULL]
    
    out_formatted[, subtype := list_subtypes[1]]
    out_formatted_vaccinated <- vaccinated_data_seasonal_no_rep_1
    out_formatted_vaccinated[, c("vaccinated_proportion", "broad_age", "lad21cd", "lad21nm", "p_engreg",
                                 "risk_proportion", "pop", "start_of_season", "vaccinated_population", "effectively_vaccinated_population") := NULL]
    out_formatted <- out_formatted[out_formatted_vaccinated, on = c("age_grp", "imd_quintile", "risk_level", "subtype")]
    # join model output and data coverage
    out_formatted <- out_formatted[coverage_rates, on = c("age_grp", "imd_quintile", "risk_level", "vaccinated")]
    out_formatted[, c("pop_lad", "pop_gp", "year") := NULL]
    out_formatted <- out_formatted[reporting_rates_1, on = c("age_grp", "imd_quintile", "risk_level", "subtype")]
    out_formatted[VE_HOSP >= VE_INF & vaccinated, secondary_care := secondary_care*((1 - VE_HOSP)/(1 - VE_INF))]
    out_formatted[, c("subtype", "VE_HOSP", "VE_INF") := NULL]
    out_formatted[, infections_gp_area_1 := prop * infections_1]
    out_formatted[, visits_primary_1 := primary_care * infections_gp_area_1]
    out_formatted[, visits_secondary_1 := secondary_care * infections_gp_area_1]
    out_formatted[, c("prop", "primary_care", "secondary_care") := NULL]
    
    
    out_formatted_2 <- out_2_tidy
    
    # infections = cumulative(t) - cumulative(t-1)
    setorder(out_formatted_2, age_grp, imd_quintile, risk_level, vaccinated, t)
    out_formatted_2[, infections := value - shift(value, fill = 0), by = .(age_grp, imd_quintile, risk_level, vaccinated)]
    out_formatted_2[, value_2 := value]
    out_formatted_2[, infections_2 := infections]
    out_formatted_2[, c("value", "infections", "compartment") := NULL]
    
    out_formatted_2[, subtype := list_subtypes[2]]
    out_formatted_vaccinated <- vaccinated_data_seasonal_no_rep_2
    out_formatted_vaccinated[, c("vaccinated_proportion", "broad_age", "lad21cd", "lad21nm", "p_engreg",
                                 "risk_proportion", "pop", "start_of_season", "vaccinated_population", "effectively_vaccinated_population") := NULL]
    out_formatted_2 <- out_formatted_2[out_formatted_vaccinated, on = c("age_grp", "imd_quintile", "risk_level", "subtype")]
    # join model output and data coverage
    out_formatted_2 <- out_formatted_2[coverage_rates, on = c("age_grp", "imd_quintile", "risk_level", "vaccinated")]
    out_formatted_2[, c("pop_lad", "pop_gp", "year") := NULL]
    out_formatted_2 <- out_formatted_2[reporting_rates_2, on = c("age_grp", "imd_quintile", "risk_level", "subtype")]
    out_formatted_2[VE_HOSP >= VE_INF & vaccinated, secondary_care := secondary_care*((1 - VE_HOSP)/(1 - VE_INF))]
    out_formatted_2[, c("subtype", "VE_HOSP", "VE_INF") := NULL]
    out_formatted_2[, infections_gp_area_2 := prop * infections_2]
    out_formatted_2[, visits_primary_2 := primary_care * infections_gp_area_2]
    out_formatted_2[, visits_secondary_2 := secondary_care * infections_gp_area_2]
    out_formatted_2[, c("prop", "primary_care", "secondary_care") := NULL]
    
    out_formatted <- out_formatted[out_formatted_2, on = c("t", "age_grp", "imd_quintile", "risk_level", "vaccinated")]
    
    out_formatted[, value := value_1 + value_2]
    out_formatted[, infections := infections_1 + infections_2]
    out_formatted[, infections_gp_area := infections_gp_area_1 + infections_gp_area_2]
    out_formatted[, visits_primary := visits_primary_1 + visits_primary_2]
    out_formatted[, visits_secondary := visits_secondary_1 + visits_secondary_2]
    
  }
  
  return(out_formatted)
  
}


