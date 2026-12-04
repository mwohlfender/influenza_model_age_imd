## TURN DUMMY INFECTIONS INTO SURVEILLANCE DATA ##

#### SETUP ####
.args <- if (interactive()) c(
  file.path(Dir_Local, Subdir_Data, "inputs", "subtype_years.rds"),
  file.path(Dir_Local, Subdir_Data, "dummy_data", "dummy_infections_v2.rds"),
  file.path(Dir_Local, Subdir_Data, "dummy_data", "known_parameters.rds"),
  file.path(Dir_Local, Subdir_Data, "dummy_data", "unknown_parameters.rds"),
  file.path(Dir_Local, Subdir_Data, "dummy_data", "dummy_surveillance_v2.rds"),
  file.path(Dir_Local, Subdir_Data, "dummy_data", "dummy_subtype_years.rds")
) else commandArgs(trailingOnly = TRUE)


set.seed(60)

#### LOAD DATA ####
infections <- readRDS(.args[2])

## KNOWN PARAMETERS
known_pars <- readRDS(.args[3])

years <- known_pars$years
vaccinated_data <- known_pars$vaccinated_data
opensafely_coverage <- known_pars$proportion_observed

## UNKNOWN PARAMETERS
unknown_pars <- readRDS(.args[4])

#### SAMPLE SURVEILLANCE DATA ####
full_df <- data.frame()

for (k in 1:length(infections)) {
  
  if (k == 1) {cat('Subtype-season: ')}
  
  SS_i <- names(infections)[k]
  year_i <- as.numeric(substr(SS_i, 1, 4))
  subtype_i <- gsub(year_i, '', gsub(' |\\(|\\)', '', SS_i))
  
  cat(SS_i, ', ', sep = '')
  
  ## merge with coverage rates and attendance rates
  infections_df <- infections[[k]] %>% 
    mutate(year = year(start_date)) %>% 
    left_join(known_pars$vaccinated_data %>% 
                filter(start_of_season == year_i, subtype == subtype_i) %>% 
                select(age_grp, imd_quintile, risk_level, VE_INF, VE_HOSP),
              by = c('age_grp', 'imd_quintile', 'risk_level')) %>%
    left_join(opensafely_coverage, by = c('age_grp', 'imd_quintile', 'risk_level', 'vaccinated', 'year')) %>% 
    left_join(unknown_pars$care_rates, by = c('age_grp', 'imd_quintile', 'risk_level', 'subtype', 'year')) %>%
    ungroup() %>%
    mutate(observed_infections = prop*infections)
  
  #### SAMPLE SECONDARY CARE ####
  # (doing first as then can aggregate by vacc status for primary care sampling)
  
  # scale hosp_rate by (1 - VE_HOSP)(1 - VE_INF) for VE against hospitalization
  infections_df <- infections_df %>% 
    mutate(ve_hosp_multiplier = case_when(!vaccinated ~ 1,
                                          vaccinated ~ (1 - VE_HOSP)/(1 - VE_INF)),
           # if VE_HOSP < VE_INF, assume no protection against hospitalization
           ve_hosp_multiplier = case_when(ve_hosp_multiplier > 1 ~ 1,
                                          T ~ ve_hosp_multiplier),
           hosp_rate = case_when(!vaccinated ~ hosp_rate,
                                 vaccinated ~ ve_hosp_multiplier*hosp_rate)) 
  # cat('VE HOSP MULTIPLIERS:', round(unique(infections_df$ve_hosp_multiplier), 3),'\n')
  
  secondary_care <- c()
  for (i in 1:nrow(infections_df)) {
    prob_i <- (infections_df$hosp_rate[i])
    if (prob_i <= 0) {prob_i <- 1e-10}
    sec_i <- rpois(n = 1, lambda = prob_i * infections_df$observed_infections[i])
    secondary_care <- c(secondary_care, sec_i)
  }
  
  infections_df$secondary_care <- secondary_care
  
  ## aggregate over vaccination status 
  infections_df <- infections_df %>% 
    summarise(.by = c(t, age_grp, imd_quintile, risk_level, pop, start_date, gp_rate, prop, subtype),
              infections = sum(infections),
              observed_infections = sum(observed_infections),
              secondary_care = sum(secondary_care))
  
  #### SAMPLE PRIMARY CARE ####
  
  primary_care <- c()
  for (i in 1:nrow(infections_df)) {
    prob_i <- (infections_df$gp_rate[i])
    if (prob_i <= 0) {prob_i <- 1e-10}
    prc_i <- rpois(n = 1, lambda = prob_i * infections_df$observed_infections[i])
    primary_care <- c(primary_care, prc_i)
  }
  
  infections_df$primary_care <- primary_care
  
  #### MAKE INTO TIME SERIES ####
  infections_df <- infections_df %>% 
    mutate(date = start_date + t)
  
  #### ADD REPORTING DELAYS ####
  key_vars <- c('date', 'age_grp', 'imd_quintile', 'risk_level', 'pop')
  key_vars_no_date <- key_vars[key_vars != 'date']
  
  infections_df <- infections_df %>% 
    group_by(!!!syms(key_vars_no_date)) %>% 
    mutate(primary_care = shift(primary_care, n = 7 * known_pars$primary_care_delay, fill = 0),
           secondary_care = shift(secondary_care, n = 7 * known_pars$secondary_care_delay, fill = 0))
  
  #### SELECT KEY VARIABLES ####
  infections_filtered <- infections_df %>% 
    select(!!!syms(key_vars), infections, observed_infections, primary_care, secondary_care, subtype, gp_rate) %>% 
    mutate(season = paste0(year_i, '-', year_i + 1))
  
  full_df <- rbind(full_df, infections_filtered)
  
}

season_df <- full_df %>%
  ungroup() %>%
  select(season) %>%
  unique() %>%
  mutate(index = 1:n())

full_df_agg <- full_df %>% 
  group_by(!!!syms(key_vars), season, gp_rate) %>% 
  summarise(infections = sum(infections),
            observed_infections = sum(observed_infections),
            primary_care = sum(primary_care), 
            secondary_care = sum(secondary_care)) %>%
  ungroup() %>% 
  left_join(season_df, by = 'season')

# full_df_agg %>%
#   mutate(date = last_monday(date)) %>% 
#   group_by(date, imd_quintile) %>%
#   summarise(primary_care = sum(primary_care),
#             secondary_care = sum(secondary_care)) %>% 
#   pivot_longer(c(primary_care, secondary_care)) %>% 
#   ggplot() +
#   geom_line(aes(date, value, col = as.factor(imd_quintile), group = imd_quintile)) +
#   geom_point(aes(date, value, col = as.factor(imd_quintile), group = imd_quintile, shape = name)) +
#   scale_shape_manual(values = c(1,2)) + 
#   theme_bw() +
#   labs(color = 'IMD') +
#   facet_grid(name ~ imd_quintile, scales = 'free') + 
#   scale_color_manual(values = imd_quintile_colors) +
#   scale_x_date(breaks = "1 year", labels = date_format("%Y"))


## print outcomes
cat('Outcomes per season:\n')

full_df_agg %>%
  group_by(season) %>%
  summarise(infections = sum(infections),
            observed_infections = sum(observed_infections),
            proportion_observed = paste0(round(100*sum(observed_infections)/sum(infections), 2), '%'),
            primary_care = sum(primary_care),
            secondary_care = sum(secondary_care))

#### SAVE DATA ####

# actual surveillance data won't include infections, and will only be weekly
table_all_dates_days <- rbind(data.frame(date = seq.Date(from = min(full_df_agg[full_df_agg$index == 1,]$date),
                                                to = max(full_df_agg[full_df_agg$index == 1,]$date), by = 1), index = 1),
                     data.frame(date = seq.Date(from = min(full_df_agg[full_df_agg$index == 2,]$date),
                                                to = max(full_df_agg[full_df_agg$index == 2,]$date), by = 1), index = 2),
                     data.frame(date = seq.Date(from = min(full_df_agg[full_df_agg$index == 3,]$date),
                                                to = max(full_df_agg[full_df_agg$index == 3,]$date), by = 1), index = 3))

table_all_dates_weeks <- table_all_dates_days %>%
  mutate(week_start = last_monday(date)) %>%
  group_by(week_start) %>%
  summarize()




surveillance_data <- cross_join(table_all_dates_days, full_df_agg %>%
                                  select(age_grp, imd_quintile, risk_level) %>%
                                  unique()) %>%
  left_join(full_df_agg %>%
              select(age_grp, imd_quintile, risk_level, date, index, primary_care, secondary_care),
            by = c('index', 'date', 'age_grp', 'imd_quintile', 'risk_level')) %>%
  mutate(primary_care = case_when(is.na(primary_care) ~ 0, T ~ primary_care),
         secondary_care = case_when(is.na(secondary_care) ~ 0, T ~ secondary_care)) %>%
  mutate(week_start = last_monday(date)) %>%
  group_by(week_start, age_grp, imd_quintile, index, risk_level) %>%
  summarise(primary_care = sum(primary_care),
            secondary_care = sum(secondary_care))

write_rds(surveillance_data, .args[5])




table_lad_subtypes_gp_visits <- full_df %>%
  mutate(week_start = last_monday(date),
         gp_visits_lad = gp_rate * infections) %>%
  group_by(week_start, subtype, season) %>%
  summarize(gp_visits_lad = sum(gp_visits_lad)) %>%
  ungroup() %>%
  pivot_wider(names_from = subtype, values_from = gp_visits_lad) %>%
  dplyr::rename(c("model_AH1N1" = "AH1N1", "model_AH3N2" = "AH3N2", "model_B" = "B")) %>%
  replace_na(list(model_AH1N1 = 0, model_AH3N2 = 0, model_B = 0)) %>%
  mutate(prop_AH1N1 = model_AH1N1 / (model_AH1N1 + model_AH3N2 + model_B),
         prop_AH3N2 = model_AH3N2 / (model_AH1N1 + model_AH3N2 + model_B),
         prop_B = model_B / (model_AH1N1 + model_AH3N2 + model_B))


table_lad_subtypes_gp_visits <- table_all_dates_weeks %>%
  left_join(table_lad_subtypes_gp_visits, by = c("week_start")) %>%
  filter(week_start >= lubridate::ymd("2023-09-01"))


## SUBTYPE-SEASONS
subtype_seasons <- readRDS(.args[1])

subtype_seasons_total <- subtype_seasons %>%
  group_by(date_formatted) %>%
  summarize(detected_total = sum(value))

# subtype_seasons_summarized <- subtype_seasons %>% 
#   dplyr::select(c("date_formatted", "subtype", "value")) %>%
#   pivot_wider(names_from = subtype, values_from = value) %>%
#   dplyr::rename(c("detected_AH1N1" = "AH1N1", "detected_AH3N2" = "AH3N2", "detected_B" = "B")) %>%
#   replace_na(list(detected_AH1N1 = 0, detected_AH3N2 = 0, detected_B = 0)) %>%
#   left_join(subtype_seasons_total, by = c("date_formatted"))

table_lad_subtypes_gp_visits <- table_lad_subtypes_gp_visits %>%
  left_join(subtype_seasons_total, by = c("week_start" = "date_formatted")) %>%
  replace_na(list(detected_total = 0))


table_lad_subtypes_gp_visits <- table_lad_subtypes_gp_visits %>%
  mutate(detected_AH1N1 = 0,
         detected_AH3N2 = 0,
         detected_B = 0)

for (ii in 1:nrow(table_lad_subtypes_gp_visits)) {
  
  sample_ii <- sample(x = 1:3, size = table_lad_subtypes_gp_visits$detected_total[ii], replace = TRUE,
                      prob = c(table_lad_subtypes_gp_visits$prop_AH1N1[ii],
                               table_lad_subtypes_gp_visits$prop_AH3N2[ii],
                               table_lad_subtypes_gp_visits$prop_B[ii]))
  
  table_lad_subtypes_gp_visits$detected_AH1N1[ii] <- sum(sample_ii == 1)
  table_lad_subtypes_gp_visits$detected_AH3N2[ii] <- sum(sample_ii == 2)
  table_lad_subtypes_gp_visits$detected_B[ii] <- sum(sample_ii == 3)
  
}




dummy_subtype_years_1 <- table_lad_subtypes_gp_visits %>%
  dplyr::select(c("date_formatted" = "week_start", "season", "detected_AH1N1", "detected_AH3N2", "detected_B")) %>%
  dplyr::rename(c("AH1N1" = "detected_AH1N1", "AH3N2" = "detected_AH3N2", "B" = "detected_B")) %>%
  pivot_longer(!c(date_formatted, season), names_to = "subtype", values_to = "value") %>%
  left_join(table_lad_subtypes_gp_visits %>% dplyr::select(c("date_formatted" = "week_start", "season", "total" = "detected_total")),
            by = c("date_formatted", "season"))


dummy_subtype_years_2 <- table_lad_subtypes_gp_visits %>%
  dplyr::select(c("date_formatted" = "week_start", "season", "prop_AH1N1", "prop_AH3N2", "prop_B")) %>%
  dplyr::rename(c("AH1N1" = "prop_AH1N1", "AH3N2" = "prop_AH3N2", "B" = "prop_B")) %>%
  pivot_longer(!c(date_formatted, season), names_to = "subtype", values_to = "proportion")


dummy_subtype_years <- dummy_subtype_years_1 %>%
  left_join(dummy_subtype_years_2, by = c("date_formatted", "season", "subtype"))


write_rds(dummy_subtype_years, .args[6])


# # create plot
# surveillance_data %>%
#   filter(index == 1) %>%
#   filter(month(week_start) >= 9) %>%
#   ggplot() +
#   geom_line(aes(week_start, primary_care, col = as.factor(imd_quintile), group = imd_quintile)) +
#   geom_line(aes(week_start, secondary_care, col = as.factor(imd_quintile), group = imd_quintile), lty = 2) +
#   theme_bw() +
#   labs(color = 'IMD') +
#   facet_grid(risk_level ~ age_grp, scales = 'free') +
#   scale_color_manual(values = imd_quintile_colors)
# 
# surveillance_data %>%
#   filter(index == 2) %>%
#   filter(month(week_start) >= 9) %>%
#   ggplot() +
#   geom_line(aes(week_start, primary_care, col = as.factor(imd_quintile), group = imd_quintile)) +
#   geom_line(aes(week_start, secondary_care, col = as.factor(imd_quintile), group = imd_quintile), lty = 2) +
#   theme_bw() +
#   labs(color = 'IMD') +
#   facet_grid(risk_level ~ age_grp, scales = 'free') +
#   scale_color_manual(values = imd_quintile_colors)
# 
# surveillance_data %>%
#   filter(index == 3) %>%
#   filter(month(week_start) >= 9) %>%
#   ggplot() +
#   geom_line(aes(week_start, primary_care, col = as.factor(imd_quintile), group = imd_quintile)) +
#   geom_line(aes(week_start, secondary_care, col = as.factor(imd_quintile), group = imd_quintile), lty = 2) +
#   theme_bw() +
#   labs(color = 'IMD') +
#   facet_grid(risk_level ~ age_grp, scales = 'free') +
#   scale_color_manual(values = imd_quintile_colors)
# 
# sd_plot <- surveillance_data %>%
#   left_join(vaccinated_data %>% select(start_of_season, age_grp, imd_quintile, risk_level, pop) %>%
#               rename(index = start_of_season) %>% mutate(index = index - years[1] + 1) %>% unique(),
#             by = c('age_grp','imd_quintile','risk_level','index')) %>%
#   left_join(opensafely_coverage %>%
#               group_by(age_grp, imd_quintile, risk_level, year) %>%
#               summarize(pop_lad = sum(pop_lad),
#                         pop_gp = sum(pop_gp)) %>%
#               mutate(index = year - 2022,
#                      prop = pop_gp / pop_lad),
#             by = c('age_grp', 'imd_quintile', 'risk_level', 'index')) %>%
#   left_join(Table_Broad_Ages_Age_Groups, by = 'age_grp') %>%
#   ## aggregate adult cases
#   mutate(age_grp = case_when(broad_age == 'adults' ~ '18-64', T ~ age_grp)) %>%
#   group_by(week_start, age_grp, imd_quintile) %>%
#   summarise(index = unique(index),
#             primary_care = sum(primary_care),
#             secondary_care = sum(secondary_care),
#             pop_gp = sum(pop_gp)) %>%
#   mutate(primary_care = 100000*primary_care/pop_gp,
#          secondary_care = 100000*secondary_care/pop_gp)
# 
# sd_plot$age_grp <- factor(sd_plot$age_grp,
#                           levels = c('0-4','5-11','12-17','18-64','65-74','75-84','85+'))
# 
# sd_plot %>%
#   ggplot() +
#   geom_line(aes(week_start, primary_care, col = as.factor(imd_quintile), group = imd_quintile)) +
#   geom_point(data = sd_plot %>% filter(primary_care > 0),
#              aes(week_start, primary_care, col = as.factor(imd_quintile), group = imd_quintile),
#              alpha = 0.3) +
#   geom_point(data = sd_plot %>% filter(primary_care > 0),
#              aes(week_start, primary_care, col = as.factor(imd_quintile), group = imd_quintile),
#              alpha = 1, shape = 1) +
#   theme_bw() + labs(color='IMD') + facet_wrap(. ~ age_grp, scales = 'free') +
#   scale_color_manual(values = imd_quintile_colors) +
#   labs(y = 'Primary care attendance per 100,000', x='')
# ggsave(file.path('output/figures/dummy_infections/dummy_primary_care.png'), width = 16, height = 8)
# 
# sd_plot %>%
#   ggplot() +
#   geom_line(aes(week_start, secondary_care, col = as.factor(imd_quintile), group = imd_quintile)) +
#   geom_point(data = sd_plot %>% filter(secondary_care > 0),
#              aes(week_start, secondary_care, col = as.factor(imd_quintile), group = imd_quintile),
#              alpha = 0.3) +
#   geom_point(data = sd_plot %>% filter(secondary_care > 0),
#              aes(week_start, secondary_care, col = as.factor(imd_quintile), group = imd_quintile),
#              alpha = 1, shape = 1) +
#   theme_bw() + labs(color='IMD') + facet_wrap(. ~ age_grp, scales = 'free') +
#   scale_color_manual(values = imd_quintile_colors) +
#   labs(y = 'Hospital attendance per 100,000', x='')
# ggsave(file.path('output/figures/dummy_infections/dummy_secondary_care.png'), width = 16, height = 8)
# 
# base3 <- sd_plot %>%
#   filter(imd_quintile == 3) %>%
#   mutate(prim_base = primary_care/pop_gp,
#          sec_base = secondary_care/pop_gp) %>%
#   select(week_start, age_grp, prim_base, sec_base)
# 
# sd_plot %>%
#   left_join(base3, by = c('week_start', 'age_grp')) %>%
#   mutate(prim_ratio = (primary_care/pop_gp)/prim_base,
#          sec_ratio = (secondary_care/pop_gp)/sec_base,
#          yr1 = year(week_start - 7*26),
#          season = paste0(yr1, '-', yr1 + 1)) %>%
#   filter(imd_quintile != 3) %>%
#   ungroup() %>%
#   select(season, age_grp, imd_quintile, prim_ratio, sec_ratio) %>%
#   pivot_longer(!c(season, age_grp, imd_quintile)) %>%
#   drop_na() %>%
#   filter(value != Inf) %>%
#   summarise(m = median(value),
#             l = quantile(value, 0.25),
#             u = quantile(value, 0.95),
#             .by = c(season, age_grp, imd_quintile, name)) %>%
#   ggplot() +
#   geom_hline(yintercept = 1, lty = 2, alpha = 0.4) +
#   geom_point(aes(season, m, col = as.factor(imd_quintile), shape = name,
#                  group = interaction(season, imd_quintile, name)),
#              position = position_dodge(width = 0.6), size = 3) +
#   geom_errorbar(aes(season, ymin = l, ymax = u, col = as.factor(imd_quintile),
#                     group = interaction(season, imd_quintile, name)),
#                 position = position_dodge(width = 0.6)) +
#   theme_bw() +
#   facet_wrap(. ~ age_grp, scales = 'free') +
#   ylim(c(0, NA)) +
#   scale_color_manual(values = imd_quintile_colors) +
#   labs(y = 'Relative healthcare attendance rates', x = '', col = 'IMD')
# ggsave(file.path('output/figures/dummy_infections/healthcare_ratios.png'), width = 16, height = 8)





# test <- surveillance_data %>%
#   group_by(week_start, age_grp, imd_quintile) %>%
#   summarize(primary_care = sum(primary_care),
#             secondary_care = sum(secondary_care))
# 
# ggplot(data = test %>% filter(week_start >= lubridate::ymd("2023-09-01"), week_start <= lubridate::ymd("2024-04-30"))) +
#   geom_line(aes(x = week_start, y = primary_care)) +
#   facet_grid(vars(age_grp), vars(imd_quintile))
# 
# ggplot(data = test %>% filter(week_start >= lubridate::ymd("2024-09-01"), week_start <= lubridate::ymd("2025-04-30"))) +
#   geom_line(aes(x = week_start, y = primary_care)) +
#   facet_grid(vars(age_grp), vars(imd_quintile))
# 
# ggplot(data = test %>% filter(week_start >= lubridate::ymd("2025-09-01"), week_start <= lubridate::ymd("2026-04-30"))) +
#   geom_line(aes(x = week_start, y = primary_care)) +
#   facet_grid(vars(age_grp), vars(imd_quintile))




# data_pop_gp_temp <- sd_plot %>% filter(week_start == sd_plot$week_start[1]) %>% 
#   group_by(imd_quintile) %>%
#   summarize(pop_gp = sum(pop_gp))
# 
# surveillance_data_imd_temp <- surveillance_data %>%
#   group_by(imd_quintile, index) %>%
#   summarize(primary_care = sum(primary_care),
#             secondary_care = sum(secondary_care)) %>%
#   left_join(data_pop_gp_temp, by = "imd_quintile") %>%
#   mutate(frac_prim = primary_care / pop_gp,
#          frac_sec = secondary_care / pop_gp)
# 
# surveillance_data_imd_3_temp <- surveillance_data_imd_temp %>%
#   filter(imd_quintile ==  3)
# 
# surveillance_data_imd_temp <- surveillance_data_imd_temp %>%
#   left_join(surveillance_data_imd_3_temp %>%
#               ungroup() %>%
#               dplyr::select(c("index", "frac_base_prim" = "frac_prim", "frac_base_sec" = "frac_sec")),
#             by = "index") %>%
#   mutate(frac_rel_prim = frac_prim / frac_base_prim,
#          frac_rel_sec = frac_sec / frac_base_sec)


