


determine_cumulative_totals <- function(model_output,
                                        year,
                                        reporting_long_1,
                                        reporting_long_2) {
  
  model_output <- model_output %>%
    mutate(date = t + lubridate::ymd(paste0(year, "-09-01"))) %>%
    left_join(Study_Period, by = "date")
  
  model_output <- model_output %>%
    left_join(reporting_long_1 %>%
                filter(setting == "primary_care") %>%
                dplyr::select(-c("setting")), by = c("age_grp", "imd_quintile", "risk_level")) %>%
    mutate(visits_primary_lad_strain_1 = rate * infections_1) %>%
    dplyr::select(-c("rate")) %>%
    left_join(reporting_long_2 %>%
                filter(setting == "primary_care") %>%
                dplyr::select(-c("setting")), by = c("age_grp", "imd_quintile", "risk_level")) %>%
    mutate(visits_primary_lad_strain_2 = rate * infections_2) %>%
    dplyr::select(-c("rate"))
  
  model_output_summarized <- model_output %>%
    group_by(period) %>%
    summarize(visits_primary_lad_strain_1 = sum(visits_primary_lad_strain_1),
              visits_primary_lad_strain_2 = sum(visits_primary_lad_strain_2)) %>%
    ungroup() %>%
    mutate(total_visits_primary_lad = visits_primary_lad_strain_1 + visits_primary_lad_strain_2) %>%
    mutate(prop_strain_1 = visits_primary_lad_strain_1 / total_visits_primary_lad,
           prop_strain_2 = visits_primary_lad_strain_2 / total_visits_primary_lad)
  
  return(model_output_summarized)
  
}






