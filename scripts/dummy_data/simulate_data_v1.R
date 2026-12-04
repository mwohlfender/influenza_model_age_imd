## CREATE DUMMY DATA (INFECTIONS) ##

#### SETUP ####
.args <- if (interactive()) c(
  file.path(Dir_Local, Subdir_Data, "inputs", "imd_age_pop_lad.rds"),
  file.path(Dir_Local, Subdir_Data, "inputs", "contact_matrix.rds"),
  file.path(Dir_Local, Subdir_Data, "dummy_data", "known_parameters.rds"),
  file.path(Dir_Local, Subdir_Data, "dummy_data", "unknown_parameters.rds")
) else commandArgs(trailingOnly = TRUE)


set.seed(60)

input_start_of_season <- 2023

care_delays <- 1


# LOAD DATA ####

## read in population data ####
## ENSURE ALL POP ORDERS ARE IMD THEN AGE
imd_age_pop_lad <- readRDS(.args[1]) %>%
  arrange(imd_quintile, age_grp)


## read in contact matrix  ####
contact_matrix_age_imd_long <- readRDS(.args[2])

## contact matrix ####

# check the right number of rows (no extra defining variables)
if (nrow(contact_matrix_age_imd_long) != nrow(contact_matrix_age_imd_long %>% select(p_imd_q, c_imd_q, p_age_group, c_age_group) %>% unique())) {
  warning("Number of rows in contact matrix wrong")
}

contact_matrix_age_imd_long$p_age_group <- factor(contact_matrix_age_imd_long$p_age_group, levels = List_Age_Groups_Names)
contact_matrix_age_imd_long$c_age_group <- factor(contact_matrix_age_imd_long$c_age_group, levels = List_Age_Groups_Names)

# ensure ordering first by IMD, second by age group and make contact matrix per capita
contact_matrix_age_imd_long_pc <- contact_matrix_age_imd_long %>%
  arrange(p_imd_q, c_imd_q, p_age_group, c_age_group) %>%
  left_join(imd_age_pop_lad %>% dplyr::select(c("age_grp", "imd_quintile", "pop")),
            by = c("c_age_group" = "age_grp", "c_imd_q" = "imd_quintile")) %>%
  mutate(n = n/pop) %>%
  dplyr::select(-c("pop"))

# turn 'contact_matrix_age_imd_long_pc' into matrix
contact_matrix_age_imd_pc <- contact_matrix_age_imd_long_pc %>%
  ungroup() %>%
  mutate(p_var = paste0(p_imd_q, '_', p_age_group),
         c_var = paste0(c_imd_q, '_', c_age_group)) %>%
  select(p_var, c_var, n) %>%
  pivot_wider(names_from = c_var, values_from = n) %>%
  select(!p_var) %>%
  as.matrix()

# scale up for both risk groups
# (assuming per capita contacts are independent of risk level)
contact_matrix_age_imd_risk_pc <- expand_contact_matrix(contact_matrix_age_imd_pc)

stopifnot(!anyNA(contact_matrix_age_imd_risk_pc))

## read in known parameters ####
known_pars <- readRDS(.args[3])

list_subtypes <- known_pars$table_years_subtypes %>%
  filter(start_of_season == input_start_of_season) %>%
  pull(subtype) %>%
  unique() %>%
  sort()

n_subtypes <- length(list_subtypes)

vaccinated_data_seasonal <- known_pars$vaccinated_data %>%
  filter(start_of_season == input_start_of_season) %>%
  mutate(age_grp = factor(age_grp, levels = List_Age_Groups_Names)) %>%
  arrange(subtype, desc(risk_level), imd_quintile, age_grp)

# check that populations match between 'imd_age_pop_lad' and 'vaccinated_data_seasonal'
check_population_data <- vaccinated_data_seasonal %>%
  group_by(age_grp, imd_quintile, subtype) %>%
  summarize(pop = sum(pop)) %>%
  ungroup() %>%
  full_join(imd_age_pop_lad %>%
              dplyr::rename(c("pop_lad" = "pop")) %>%
              dplyr::select(c(age_grp, imd_quintile, pop_lad)),
            by = c("age_grp", "imd_quintile")) %>%
  replace_na(list(pop = 0, pop_lad = 0)) %>%
  mutate(diff = abs(pop - pop_lad)) %>%
  pull(diff) %>%
  sum()

n_risk_levels <- Table_Age_Groups_IMD_Quintiles_Risk_Levels %>% pull(risk_level) %>% unique() %>% length()

if (check_population_data > 1e-6 || !all(table(vaccinated_data_seasonal$subtype) == n_risk_levels * nrow(Table_Age_Groups_IMD_Quintiles))) {
  warning("Mismatch in population data.")
}


# read in unknown parameters ####
unknown_pars <- readRDS(.args[4])

epid_parameters_1 <- unknown_pars$epid_parameters %>%
  filter(year == input_start_of_season, subtype == list_subtypes[1])

base_care_rates_1 <- unknown_pars$base_care_rates %>%
  filter(year == input_start_of_season, subtype == list_subtypes[1])

imd_spline_pars <- unknown_pars$imd_spline_pars %>%
  filter(year == input_start_of_season)

input_trans_0 <- epid_parameters_1$transmissibility
input_offset_start_date_0 <- epid_parameters_1$offset_start_date

input_susc_1 <- c(epid_parameters_1$children_susceptibility, epid_parameters_1$adults_susceptibility, epid_parameters_1$older_adults_susceptibility)
input_care_rates_primary_1 <- base_care_rates_1 %>% dplyr::select(c("broad_age", "risk_level", "primary_care" = "gp_rate"))
input_care_rates_secondary_1 <- base_care_rates_1 %>% dplyr::select(c("broad_age", "risk_level", "secondary_care" = "hosp_rate"))

input_imd_spline_pars_0 <- imd_spline_pars %>%
  filter(year == input_start_of_season)

# input_susc_1 <- c(0.5644129, 0.4155650, 0.3959589)
# input_care_rates_primary_1 <- data.table(broad_age = rep(x = List_Broad_Age_Groups_Names, times = 2),
#                                          risk_level = rep(x = c("low", "high"), each = 3),
#                                          primary_care = c(0.05, 0.005, 0.1, 0.25, 0.15, 0.3))
# input_care_rates_secondary_1 <- data.table(broad_age = rep(x = List_Broad_Age_Groups_Names, times = 2),
#                                            risk_level = rep(x = c("low", "high"), each = 3),
#                                            secondary_care = c(0.02, 0.001, 0.02, 0.08, 0.03, 0.150))
#
# input_imd_spline_pars_0 <- data.table(primary = c(-0.1, 0.12), secondary = c(-0.07, 0.05))

input_susc_0 <- input_susc_1
input_care_rates_primary_0 <- input_care_rates_primary_1 %>% mutate(subtype = list_subtypes[1])
input_care_rates_secondary_0 <- input_care_rates_secondary_1 %>% mutate(subtype = list_subtypes[1])

input_t_end <- 300


if (n_subtypes == 2) {
  
  epid_parameters_2 <- unknown_pars$epid_parameters %>%
    filter(year == input_start_of_season, subtype == list_subtypes[2])
  
  base_care_rates_2 <- unknown_pars$base_care_rates %>%
    filter(year == input_start_of_season, subtype == list_subtypes[2])
  
  input_trans_0 <- c(input_trans_0, epid_parameters_2$transmissibility)
  input_offset_start_date_0 <- c(input_offset_start_date_0, epid_parameters_2$offset_start_date)
  
  input_susc_2 <- c(epid_parameters_2$children_susceptibility, epid_parameters_2$adults_susceptibility, epid_parameters_2$older_adults_susceptibility)
  input_care_rates_primary_2 <- base_care_rates_2 %>% dplyr::select(c("broad_age", "risk_level", "primary_care" = "gp_rate"))
  input_care_rates_secondary_2 <- base_care_rates_2 %>% dplyr::select(c("broad_age", "risk_level", "secondary_care" = "hosp_rate"))
  
  # input_susc_2 <- c(0.5599981, 0.4715401, 0.3997331)
  # input_care_rates_primary_2 <- data.table(broad_age = rep(x = List_Broad_Age_Groups_Names, times = 2),
  #                                          risk_level = rep(x = c("low", "high"), each = 3),
  #                                          primary_care = c(0.005, 0.025, 0.125, 0.3, 0.1, 0.5))
  # input_care_rates_secondary_2 <- data.table(broad_age = rep(x = List_Broad_Age_Groups_Names, times = 2),
  #                                            risk_level = rep(x = c("low", "high"), each = 3),
  #                                            secondary_care = c(0.025, 0.0014, 0.02, 0.02, 0.08, 0.12))
  
  input_susc_0 <- c(input_susc_0, input_susc_2)
  input_care_rates_primary_0 <- rbind(input_care_rates_primary_0, input_care_rates_primary_2 %>% mutate(subtype = list_subtypes[2]))
  input_care_rates_secondary_0 <- rbind(input_care_rates_secondary_0, input_care_rates_secondary_2 %>% mutate(subtype = list_subtypes[2]))
  
}

data_infections_days_all_groups_0 <- simulate_data_v3(contact_matrix_age_imd_risk_pc = contact_matrix_age_imd_risk_pc,
                                                      known_pars = known_pars,
                                                      input_start_of_season = input_start_of_season,
                                                      input_offset_start_date = input_offset_start_date_0,
                                                      input_trans = input_trans_0,
                                                      input_susc = input_susc_0,
                                                      input_care_rates_primary = input_care_rates_primary_0,
                                                      input_care_rates_secondary = input_care_rates_secondary_0,
                                                      input_imd_spline_pars = input_imd_spline_pars_0,
                                                      input_t_end = input_t_end)

# data_infections_days_all_groups_0 <- simulate_data_v3(contact_matrix_age_imd_risk_pc = contact_matrix_age_imd_risk_pc,
#                                                       known_pars = known_pars,
#                                                       input_start_of_season = input_start_of_season,
#                                                       input_offset_start_date = c(-36.05124, 11.84967),
#                                                       input_trans = c(0.2355889, 0.2159051 ),
#                                                       input_susc = input_susc_0,
#                                                       input_care_rates_primary = input_care_rates_primary_0,
#                                                       input_care_rates_secondary = input_care_rates_secondary_0,
#                                                       input_imd_spline_pars = input_imd_spline_pars_0,
#                                                       input_t_end = input_t_end)


if (n_subtypes == 1) {
  
  data_infections_days_all_groups_summarized_0 <- data_infections_days_all_groups_0 %>%
    filter(t > 0) %>%
    group_by(t) %>%
    summarize(infections_gp_area = sum(infections_gp_area))
  
  plot_prior_samples_v1 <- ggplot() +
    geom_line(data = data_infections_days_all_groups_summarized_0 %>% filter(t < 250),
              mapping = aes(x = t, y = infections_gp_area), colour = "red", linewidth = 1.5) +
    theme_bw()
  
}

if (n_subtypes == 2) {
  
  data_infections_days_all_groups_summarized_0 <- data_infections_days_all_groups_0 %>%
    filter(t > 0) %>%
    group_by(t) %>%
    summarize(infections_gp_area = sum(infections_gp_area),
              infections_gp_area_1 = sum(infections_gp_area_1),
              infections_gp_area_2 = sum(infections_gp_area_2))
  
  plot_prior_samples_v1 <- ggplot() +
    geom_line(data = data_infections_days_all_groups_summarized_0 %>% filter(t < 250),
              mapping = aes(x = t, y = infections_gp_area), colour = "red", linewidth = 1.5) +
    geom_line(data = data_infections_days_all_groups_summarized_0 %>% filter(t < 250),
              mapping = aes(x = t, y = infections_gp_area_1), colour = "blue", linewidth = 1.5) +
    geom_line(data = data_infections_days_all_groups_summarized_0 %>% filter(t < 250),
              mapping = aes(x = t, y = infections_gp_area_2), colour = "blue", linewidth = 1.5) +
    theme_bw()
  
}


for (ii in 1:15) {
  
  pars <- sampler_simulate_data_v1()
  
  input_trans_1 <- pars[1]
  input_offset_start_date_1 <- pars[2]
  
  input_offset_start_date <- input_offset_start_date_1
  input_trans <- input_trans_1
  
  if (n_subtypes == 2) {
    
    input_trans_2 <- pars[3]
    input_offset_start_date_2 <- pars[4]
    
    input_offset_start_date <- c(input_offset_start_date, input_offset_start_date_2)
    input_trans <- c(input_trans, input_trans_2)
    
  }
  
  data_infections_days_all_groups <- simulate_data_v3(contact_matrix_age_imd_risk_pc = contact_matrix_age_imd_risk_pc,
                                                      known_pars = known_pars,
                                                      input_start_of_season = input_start_of_season,
                                                      input_offset_start_date = input_offset_start_date,
                                                      input_trans = input_trans,
                                                      input_susc = input_susc_0,
                                                      input_care_rates_primary = input_care_rates_primary_0,
                                                      input_care_rates_secondary = input_care_rates_secondary_0,
                                                      input_imd_spline_pars = input_imd_spline_pars_0,
                                                      input_t_end = input_t_end)
  
  data_infections_days_all_groups_summarized <- data_infections_days_all_groups %>%
    filter(t > 0) %>%
    group_by(t) %>%
    summarize(infections_gp_area = sum(infections_gp_area))
  
  # create plot
  plot_prior_samples_v1 <- plot_prior_samples_v1 +
    geom_line(data = data_infections_days_all_groups_summarized %>% filter(t < 250),
              mapping = aes(x = t, y = infections_gp_area))
  
}

plot_prior_samples_v1

ggsave(filename = paste0(Dir_Local, "/output/figures/plot_prior_samples_v1.png"),
       plot = plot_prior_samples_v1)


