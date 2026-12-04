

sampler_simulate_data_v1 <- function(n = 1) {
  
  ## set bounds
  min_trans <- 0; max_trans <- 1
  r0_mean <- 1.2
  r0_sd   <- 0.2
  min_r0 <- 1; max_r0 <- 4
  
  out <- matrix(NA, nrow = n, ncol = 2*n_subtypes)
  
  vaccinated_data_seasonal <- known_pars$vaccinated_data %>%
    filter(start_of_season == input_start_of_season) %>%
    mutate(age_grp = factor(age_grp, levels = List_Age_Groups_Names)) %>%
    arrange(subtype, desc(risk_level), imd_quintile, age_grp)
  
  vaccinated_data_seasonal_no_rep_1_pop <- vaccinated_data_seasonal %>%
    filter(subtype == list_subtypes[1]) %>%
    mutate(pop_susceptible = pop - VE_INF * vaccinated_population) %>%
    pull(pop_susceptible)
  
  if (n_subtypes == 2) {
    
    vaccinated_data_seasonal_no_rep_2_pop <- vaccinated_data_seasonal %>%
      filter(subtype == list_subtypes[2]) %>%
      mutate(pop_susceptible = pop - VE_INF * vaccinated_population) %>%
      pull(pop_susceptible)
    
  }
  
  for (j in 1:n) {
    
    valid <- FALSE
    
    while (!valid) {
      
      repeat {
        R0_1 <- rnorm(1, mean = r0_mean, sd = r0_sd)
        if (R0_1 >= min_r0 && R0_1 <= max_r0) break
      }
      
      trans_1 <- R0_func(susceptibility = fcn_assign_ages(list_values_broad_age_group = c(input_susc_0[1],
                                                                                          input_susc_0[2],
                                                                                          input_susc_0[3])),
                         inf_period = known_pars$epid_periods[2],
                         beta_in = 1,
                         cm_in = contact_matrix_age_imd_risk_pc,
                         per_capita = TRUE,
                         vector_effective_population = vaccinated_data_seasonal_no_rep_1_pop,
                         R0assumed = R0_1,
                         return_beta = TRUE)
      
      if (n_subtypes == 2) {
        
        repeat {
          R0_2 <- rnorm(1, mean = r0_mean, sd = r0_sd)
          if (R0_2 >= min_r0 && R0_2 <= max_r0) break
        }
        
        trans_2 <- R0_func(susceptibility = fcn_assign_ages(list_values_broad_age_group = c(input_susc_0[4],
                                                                                            input_susc_0[5],
                                                                                            input_susc_0[6])),
                           inf_period = known_pars$epid_periods[2],
                           beta_in = 1,
                           cm_in = contact_matrix_age_imd_risk_pc,
                           per_capita = TRUE,
                           vector_effective_population = vaccinated_data_seasonal_no_rep_2_pop,
                           R0assumed = R0_2,
                           return_beta = TRUE)
        
        # Check trans is within bounds
        if (trans_1 >= min_trans & trans_1 <= max_trans & trans_2 >= min_trans & trans_2 <= max_trans) {
          
          valid <- TRUE
          
        } 
        
      } else {
        
        # Check trans is within bounds
        if (trans_1 >= min_trans & trans_1 <= max_trans) {
          
          valid <- TRUE
          
        }
        
      }
      
    }
    
    mean_offset_1 <- -28
    boundary_offset <- 30
    
    out[j, ] <- if (n_subtypes == 2) {
      
      mean_offset_2 <- 14
      
      c(trans_1, min(max(rnorm(n = 1, mean = mean_offset_1, sd = 14), mean_offset_1 - boundary_offset), mean_offset_1 + boundary_offset),
        trans_2, min(max(rnorm(n = 1, mean = mean_offset_2, sd = 14), mean_offset_2 - boundary_offset), mean_offset_2 + boundary_offset))
      
    } else {
      
      c(trans_1, min(max(rnorm(n = 1, mean = mean_offset_1, sd = 14), mean_offset_1 - boundary_offset), mean_offset_1 + boundary_offset))
      
    }
    
  }
  
  print(out)
  
  return(out)
  
}


