## holiday mixing changes, by broad age group ##

suppressPackageStartupMessages(require(ggplot2))
suppressPackageStartupMessages(require(tidyverse))
suppressPackageStartupMessages(require(data.table))
suppressPackageStartupMessages(require(readr))
suppressPackageStartupMessages(require(readxl))
suppressPackageStartupMessages(require(patchwork))
suppressPackageStartupMessages(require(viridis))
suppressPackageStartupMessages(require(scales))
suppressPackageStartupMessages(require(socialmixr))
suppressPackageStartupMessages(require(contactsurveys))
options(dplyr.summarise.inform = FALSE) 

.args <- if (interactive()) c(
  file.path("data", "inputs", "contact_matrix.rds"),
  file.path('data','inputs','imd_age_pop.rds'),
  file.path("data", "contact_matrix", "reconnect_part_holidays.rds"),
  file.path("data", "inputs", "holiday_contact_matrix.rds")
) else commandArgs(trailingOnly = TRUE)

source(file.path('scripts','setup','base_functions.R'))
source(file.path('scripts','setup','colors.R'))

broad_age_limits <- c(0, 18, 65)
broad_age_vals <- broad_age_limits[broad_age_limits != 0]
broad_age_labels <- c(paste0(c(0, broad_age_vals[1:length(broad_age_vals)-1]), '-', c(broad_age_vals-1)), paste0(broad_age_vals[length(broad_age_vals)], '+'))

## read in main contact matrix
cm <- readRDS(.args[1])

#### POPULATION DATA ####

imd_age_pop <- readRDS(.args[2])
broad_ages <- data.table(
  age_grp = unique(imd_age_pop$age_grp),
  age_group = fcn_assign_ages(list_values_broad_age_groups = c("[0,18)", "[18,65)", "[65,Inf)")))
broad_age_pop <- imd_age_pop %>% 
  left_join(broad_ages, by = 'age_grp') %>%
  group_by(age_group) %>% 
  summarise(population = sum(pop))

#### RECONNECT DATA ####

c_survey <- contactsurveys::download_survey("https://doi.org/10.5281/zenodo.16845074",
                                            overwrite = T)
reconnect <- load_survey(c_survey, participant_key = c("part_id", "cont_id"))

# change age grouping of participants
reconnect$participants <- reconnect$participants %>% 
  mutate(part_age_group = cut(part_age_exact, 
                              breaks = c(-Inf, broad_age_vals, Inf),
                              labels = broad_age_labels,
                              right = F))

# check old issue resolved
if(sum(table(reconnect$participants$part_id) != 1) != 0){warning('Some participant IDs repeated')}

#### ADD WEIGHTS ####
## load population representativeness data
{
  # from census 2021 (https://www.ons.gov.uk/peoplepopulationandcommunity/culturalidentity
  # /ethnicity/datasets/ethnicgroupbyageandsexinenglandandwales)
  eth_age_sex <- suppressWarnings(data.table(read_xlsx(file.path("data","population","ethnicgroupagesex11.xlsx"), sheet = 6, skip = 3)))
  eth_age_sex <- eth_age_sex[get(colnames(eth_age_sex)[1])=='K04000001',]
  eth_age_sex[grepl('100 or over', Age), Age := 100]
  eth_age_sex <- eth_age_sex[, lapply(.SD, c_to_0)]
  eth_age_sex[, 3:ncol(eth_age_sex)] <- lapply(eth_age_sex[, 3:ncol(eth_age_sex)], as.numeric)
  for(ethn in c('Asian','Black','Mixed','White','Other')){
    for(sex in c('Female','Male')){
      vec <- (substr(colnames(eth_age_sex),1,5) == ethn) & grepl(sex,colnames(eth_age_sex))
      eth_age_sex$next_col <- rowSums(eth_age_sex[, ..vec])
      colnames(eth_age_sex)[length(colnames(eth_age_sex))] <- paste0(ethn,'_',sex)
    }
  }
  eth_age_sex <- eth_age_sex %>% select('Age',contains('_')) %>% mutate('p_age_group' = cut(Age,
                                                                                            breaks = c(-Inf, broad_age_vals, Inf),
                                                                                            labels = broad_age_labels,
                                                                                            right = F)) %>% 
    mutate('p_adult_child' = cut(Age, breaks = c(-Inf, 18, Inf), labels = c('Child','Adult'), right = F)) %>% 
    select(!Age) %>% pivot_longer(!c(p_age_group, p_adult_child)) %>% 
    separate_wider_delim(name, delim = "_", names = c("p_ethnicity", "p_gender")) %>% 
    summarise(value = sum(value), .by = c(p_age_group, p_adult_child, p_ethnicity, p_gender)) %>% ungroup() %>% 
    mutate(proportion = value/sum(value)) %>% complete(p_adult_child, p_age_group, p_ethnicity, p_gender,
                                                       fill = list(value = 0, proportion = 0))
}

## join weights
part_data <- reconnect$participants %>% 
  mutate(part_gender = case_when(part_gender == 'F' ~ 'female', part_gender == 'M' ~ 'male'))
colnames(part_data) <- gsub('part_', 'p_', colnames(part_data))
weights <- weight_participants(part_data, 
                               weighting = c('p_age_group','p_gender','p_ethnicity','day_week'),
                               group_vars = 'p_age_group')
if(F){ ## can plot
  ggplot(weights) + 
  geom_hline(yintercept = 1, lty = 2, alpha = 0.5) +
  geom_jitter(aes(p_ethnicity, y = post_strat_weight, col = p_ethnicity, shape = day_week), height = 0.01, alpha = 0.7) + 
  theme_lg() + facet_grid(p_gender~p_age_group, scales = 'fixed')
  }

# merge
reconnect$participants <- reconnect$participants %>% left_join(weights %>% 
                                       select(p_id, post_strat_weight) %>% rename(part_id = p_id),
                                     by = 'part_id')

reconnect <- reconnect %>% weigh("post_strat_weight")

# not important about assigning large group contacts' ages since the
# age groups are the same as the estimated bands used in the survey
RC_dist <- socialmixr::contact_age_distribution(reconnect)

#### ADDITIONAL PARTICIPANT COLUMNS ####

# add country and holiday factor
rc_holidays <- readRDS(.args[3]) %>% rename(part_id = p_id) %>% 
  mutate(IS_XMAS = case_when(p_termtime == 'xmas_holiday' ~ T, T ~ F))

reconnect$participants <- reconnect$participants %>% 
  left_join(rc_holidays, by = 'part_id')

reconnect$participants %>% filter(p_country == 'England') %>% 
  group_by(part_age_group, p_broad_hols, p_termtime) %>% 
  count()

reconnect$participants %>% filter(p_country == 'England') %>% 
  group_by(part_age_group, c_contact_date, p_broad_hols, p_termtime) %>% 
  count() %>% 
  drop_na() %>% 
  ggplot() +
  geom_bar(aes(x = c_contact_date, y = n, fill = p_termtime),
           stat = 'identity', position = 'stack', width = 1) +
  facet_grid(part_age_group ~ ., scales = 'free') +
  scale_fill_manual(values = c('#FF8A5B','#EA526F','#25CED1')) +
  theme_lg() + labs(x = '', fill = '', y = 'N participants')

## filter to England only
reconnect$participants <- reconnect$participants %>% 
  filter(p_country == 'England')
reconnect$contacts <- reconnect$contacts %>% 
  filter(part_id %in% reconnect$participants$part_id)

#### MEAN CONTACTS ####
## by broad age and holiday

reconnect$contacts <- reconnect$contacts %>% 
  mutate(cnt_location = case_when(
    cnt_school ~ 'School',
    cnt_work ~ 'Work',
    cnt_otherplace ~ 'Other',
    cnt_home ~ 'Home'
  ))
 
hols_analysis <- copy(reconnect$participants) %>% 
  select(part_id, part_age_group, IS_XMAS) %>% 
  left_join(reconnect$contacts %>% 
              group_by(part_id) %>% count(), 
            by = 'part_id') %>% filter(!is.na(IS_XMAS))
hols_analysis$n <- na_to_0(hols_analysis$n)
hols_analysis <- hols_analysis %>% select(!part_id)

mean_contacts_hols <- hols_analysis[, lapply(.SD, neg_bin_fcn), by = c('part_age_group','IS_XMAS')]

mean_contacts_hols %>% 
  ggplot() + geom_point(aes(x = part_age_group, y = n, col = IS_XMAS),
                        size = 3) + 
  theme_lg() +
  ylim(c(0,NA))

hols_analysis_stratified <- copy(reconnect$participants) %>% 
  select(part_id, part_age_group, p_termtime) %>% 
  left_join(reconnect$contacts %>% 
              group_by(part_id) %>% count(), 
            by = 'part_id') %>% filter(!is.na(p_termtime))
hols_analysis_stratified$n <- na_to_0(hols_analysis_stratified$n)
hols_analysis_stratified <- hols_analysis_stratified %>% select(!part_id)
mean_contacts_hols_stratified <- hols_analysis_stratified[, lapply(.SD, neg_bin_fcn), by = c('part_age_group','p_termtime')]

p1 <- mean_contacts_hols_stratified %>% 
  ggplot() +
  geom_point(aes(x = part_age_group, y = n, col = p_termtime),
                        size = 4, alpha = 0.5) + 
  geom_point(aes(x = part_age_group, y = n, col = p_termtime),
             size = 4, shape = 1, alpha = 1, stroke = 2) + 
  theme_bw() + labs(x = '', col = '', y = 'Mean daily contacts') +
  scale_color_manual(values = c('#FF8A5B','#EA526F','#25CED1')) +
  ylim(c(0,NA))

hols_analysis_locn <- copy(reconnect$participants) %>% 
  select(part_id, part_age_group, p_termtime) %>% ungroup() %>% 
  left_join(reconnect$contacts %>% 
              group_by(part_id, cnt_location) %>% count(), 
            by = 'part_id') %>% 
  group_by(part_id, part_age_group, p_termtime) %>% 
  complete(cnt_location = c('Home','School','Work','Other')) %>% 
  filter(!is.na(cnt_location)) %>% ungroup()
# check correct nrow
if(nrow(hols_analysis_locn) != 4*n_distinct(reconnect$participants$part_id)){warning('Holiday-setting rows incorrect!')}
hols_analysis_locn$n <- na_to_0(hols_analysis_locn$n)
hols_analysis_locn <- hols_analysis_locn %>% filter(!is.na(p_termtime)) %>% select(!part_id)
hols_analysis_locn <- data.table(hols_analysis_locn)

mean_contacts_hols_locn <- hols_analysis_locn[, lapply(.SD, neg_bin_fcn), by = c('part_age_group','p_termtime','cnt_location')]

p2 <- mean_contacts_hols_locn %>% 
  ggplot() +
  geom_point(aes(x = part_age_group, y = n, col = p_termtime),
             size = 4, alpha = 0.5) + 
  geom_point(aes(x = part_age_group, y = n, col = p_termtime),
             size = 4, shape = 1, alpha = 1, stroke = 2) + 
  theme_lg() + labs(x = '', col = '', y = 'Mean daily contacts') +
  scale_color_manual(values = c('#FF8A5B','#EA526F','#25CED1')) +
  ylim(c(0,NA)) + facet_wrap(cnt_location ~ ., scales = 'free')

p1 + p2 + plot_layout(nrow = 2, heights = c(2,4))

ggsave(file.path('output','figures','exploration','winter_mixing','mean_holiday_contacts.png'),
       width = 13, height = 13)

hols_analysis_locn %>% 
  filter(cnt_location == 'School') %>% 
  ggplot() + 
  geom_histogram(aes(n, fill = p_termtime), bins = 50) +
  theme_lg() + labs(fill = '', x = 'Daily contacts') +
  scale_fill_manual(values = c('#FF8A5B','#EA526F','#25CED1')) +
  xlim(c(0,50)) + 
  facet_grid(part_age_group ~ p_termtime, scales = 'free')

#### CONTACT MATRICES ####

# filtered to IS_XMAS
reconnect_XMAS <- copy(reconnect)
reconnect_XMAS$participants <- reconnect_XMAS$participants %>% 
  filter(IS_XMAS)
reconnect_XMAS$contacts <- reconnect_XMAS$contacts %>% 
  filter(part_id %in% reconnect_XMAS$participants$part_id)

# filtered to !IS_XMAS
reconnect_NOT_XMAS <- copy(reconnect)
reconnect_NOT_XMAS$participants <- reconnect_NOT_XMAS$participants %>% 
  filter(!IS_XMAS)
reconnect_NOT_XMAS$contacts <- reconnect_NOT_XMAS$contacts %>% 
  filter(part_id %in% reconnect_NOT_XMAS$participants$part_id)

# calculated
reciprocal_FLAG <- T
xmas_matrix <- calc_matrix(reconnect_XMAS, 
                           reciprocal = reciprocal_FLAG,
                           age_pop = broad_age_pop,
                           age_limits_in = broad_age_limits)
not_xmas_matrix <- calc_matrix(reconnect_NOT_XMAS, 
                               reciprocal = reciprocal_FLAG,
                               age_pop = broad_age_pop,
                               age_limits_in = broad_age_limits)
main_matrix <- calc_matrix(reconnect, 
                           reciprocal = reciprocal_FLAG,
                           age_pop = broad_age_pop,
                           age_limits_in = broad_age_limits)

# combine
holiday_cm <- main_matrix %>% 
  left_join(xmas_matrix, by = c('part_age','cont_age'), suffix = c('','_winter_holiday')) %>% 
  mutate(diff = value_winter_holiday - value,
         propdiff = diff/value) 

holiday_cm %>% 
  group_by(part_age) %>% 
  summarise(sum_value = sum(value),
            sum_value_winter_holiday = sum(value_winter_holiday)) %>% 
  mutate(overall_propdiff = 100*(sum_value_winter_holiday - sum_value)/sum_value)

#### PLOT ####
max_value <- max(c(xmas_matrix$value,
                   main_matrix$value))

p_wh <- xmas_matrix %>% 
  ggplot() + 
  geom_tile(aes(x = part_age, y = cont_age, 
                fill = value)) +
  geom_label(aes(x = part_age, y = cont_age,
                label = round(value, 2)), col = 'black', fill = 'white', alpha = 0.5) + 
  labs(x = 'Participant age group', y = 'Contact age group', fill = 'Mean contacts',
       title = 'Winter holidays') +
  theme_lg() + scale_fill_viridis(limits = c(0,max_value)) +
  coord_fixed(); p_wh

p_main <- main_matrix %>% 
  ggplot() + 
  geom_tile(aes(x = part_age, y = cont_age, 
                fill = value)) +
  geom_label(aes(x = part_age, y = cont_age,
                 label = round(value, 2)), col = 'black', fill = 'white', alpha = 0.5) + 
  labs(x = 'Participant age group', y = 'Contact age group', fill = 'Mean contacts',
       title = 'All contacts') +
  theme_lg() + scale_fill_viridis(limits = c(0,max_value)) +
  coord_fixed(); p_main

pdiff <- holiday_cm %>% 
  ggplot() + 
  geom_tile(aes(x = part_age, y = cont_age, 
                fill = diff)) +
  geom_label(aes(x = part_age, y = cont_age,
                 label = round(diff, 2)), col = 'black', fill = 'white', alpha = 0.5) + 
  labs(x = 'Participant age group', y = 'Contact age group', fill = 'Difference',
       title = 'Difference in mean contacts\n(positive = more in winter holidays)') +
  theme_lg() + scale_fill_gradient2(low = muted("blue"), mid = "white", 
                                    high = muted("red")) +
  coord_fixed(); pdiff

pdiffprop <- holiday_cm %>% 
  ggplot() + 
  geom_tile(aes(x = part_age, y = cont_age, 
                fill = propdiff)) +
  geom_label(aes(x = part_age, y = cont_age,
                 label = paste0(100*round(propdiff, 2),'%')), 
             col = 'black', fill = 'white', alpha = 0.5) + 
  labs(x = 'Participant age group', y = 'Contact age group', fill = 'Difference',
       title = 'Percentage difference in mean contacts\n(positive = more in winter holidays)') +
  theme_lg() + scale_fill_gradient2(low = muted("green"), mid = "white", 
                                    high = muted("purple")) +
  coord_fixed(); pdiffprop

p_main + p_wh + 
  pdiff + pdiffprop + plot_layout(nrow = 2)
ggsave(file.path('output','figures','exploration','winter_mixing','holiday_contacts.png'),
       width = 16, height = 13)

#### SETTING-SPECIFIC CONTACT MATRICES ####

remove_large_contacts <- F

setting_and_holiday <- data.table()

for(holiday in c(T, F, NA)){
  for(locn in c('Home','School','Work','Other')){
    
    # filtered contact data
    reconnect_copy <- copy(reconnect)
    reconnect_copy$participants <- if(is.na(holiday)){
      reconnect_copy$participants
    }else{
      reconnect_copy$participants %>% 
        filter(IS_XMAS == holiday)
    }
    reconnect_copy$contacts <- if(remove_large_contacts){
      reconnect_copy$contacts %>% 
      filter(part_id %in% reconnect_copy$participants$part_id, 
             cnt_location == locn,
             !is.na(cnt_age_exact))
    }else{
      reconnect_copy$contacts %>% 
        filter(part_id %in% reconnect_copy$participants$part_id, 
               cnt_location == locn)
    }
    
    matr <- calc_matrix(reconnect_copy, 
                reciprocal = reciprocal_FLAG,
                age_pop = broad_age_pop,
                age_limits_in = broad_age_limits)
    
    holiday_name <- if(is.na(holiday)){
      'all'
    }else{if(holiday){'winter_hols'}else{'not_winter_hols'}}
    
    setting_and_holiday <- rbind(
      setting_and_holiday,
      matr %>% mutate(locn = locn, winter_holiday = holiday_name)
    )
    
  }
}

setting_and_holiday_w <- setting_and_holiday %>% 
  pivot_wider(names_from = winter_holiday, values_from = value) %>% 
  mutate(diff = winter_hols - all,
         propdiff = diff/all) 

setting_and_holiday_w %>% 
  group_by(part_age, locn) %>% 
  summarise(sum_all = sum(all),
            sum_winter_hols = sum(winter_hols)) %>% 
  mutate(overall_propdiff = 100*(sum_winter_hols - sum_all)/sum_all)

#### PLOT ####
max_value <- max(c(setting_and_holiday_w$all,
                   setting_and_holiday_w$winter_hols))

p_wh <- setting_and_holiday_w %>% 
  ggplot() + 
  geom_tile(aes(x = part_age, y = cont_age, 
                fill = winter_hols)) +
  geom_label(aes(x = part_age, y = cont_age,
                 label = round(winter_hols, 2)), col = 'black', fill = 'white', alpha = 0.5) + 
  labs(x = 'Participant age group', y = 'Contact age group', fill = 'Mean contacts',
       title = 'Winter holidays') +
  theme_lg() + scale_fill_viridis(limits = c(0,max_value)) +
  facet_wrap(locn ~ ., scales = 'free'); p_wh

p_main <- setting_and_holiday_w %>% 
  ggplot() + 
  geom_tile(aes(x = part_age, y = cont_age, 
                fill = all)) +
  geom_label(aes(x = part_age, y = cont_age,
                 label = round(all, 2)), col = 'black', fill = 'white', alpha = 0.5) + 
  labs(x = 'Participant age group', y = 'Contact age group', fill = 'Mean contacts',
       title = 'Winter holidays') +
  theme_lg() + scale_fill_viridis(limits = c(0,max_value)) +
  facet_wrap(locn ~ ., scales = 'free'); p_main

pdiff <- setting_and_holiday_w %>% 
  ggplot() + 
  geom_tile(aes(x = part_age, y = cont_age, 
                fill = diff)) +
  geom_label(aes(x = part_age, y = cont_age,
                 label = round(diff, 2)), col = 'black', fill = 'white', alpha = 0.5) + 
  labs(x = 'Participant age group', y = 'Contact age group', fill = 'Difference',
       title = 'Difference in mean contacts\n(positive = more in winter holidays)') +
  theme_lg() + scale_fill_gradient2(low = muted("blue"), mid = "white", 
                                    high = muted("red")) +
  facet_wrap(locn ~ ., scales = 'free'); pdiff

pdiffprop <- setting_and_holiday_w %>% 
  ggplot() + 
  geom_tile(aes(x = part_age, y = cont_age, 
                fill = propdiff)) +
  geom_label(aes(x = part_age, y = cont_age,
                 label = paste0(100*round(propdiff, 2),'%')), 
             col = 'black', fill = 'white', alpha = 0.5) + 
  labs(x = 'Participant age group', y = 'Contact age group', fill = 'Difference',
       title = 'Percentage difference in mean contacts\n(positive = more in winter holidays)') +
  theme_lg() + scale_fill_gradient2(low = muted("green"), mid = "white", 
                                    high = muted("purple")) +
  facet_wrap(locn ~ ., scales = 'free'); pdiffprop

p_main + p_wh + 
  pdiff + pdiffprop + plot_layout(nrow = 2)
ggsave(file.path('output','figures','exploration','winter_mixing','holiday_contacts_locn.png'),
       width = 22, height = 20)

pdiffprop 
ggsave(file.path('output','figures','exploration','winter_mixing','PROP_holiday_contacts_locn.png'),
       width = 14, height = 13)

#### SAVE HOLIDAY MATRIX ####
write_rds(holiday_cm, .args[4])
