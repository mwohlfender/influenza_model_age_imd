
# load libraries ####
suppressMessages(require(BayesianTools))
suppressPackageStartupMessages(require(dplyr))
suppressPackageStartupMessages(require(ggplot2))
# suppressPackageStartupMessages(require(tidyverse))
suppressPackageStartupMessages(require(data.table))
suppressMessages(require(patchwork))
suppressMessages(require(parallel))
suppressPackageStartupMessages(require(readr))
suppressMessages(require(readODS))
suppressPackageStartupMessages(require(readxl))
suppressPackageStartupMessages(require(stringr))
suppressPackageStartupMessages(require(tidyr))
suppressMessages(require(scales))
suppressMessages(require(viridis))
options(dplyr.summarise.inform = FALSE)

library(RcppArmadillo)


# define directories ####
Dir_Local <- "C:/Users/MartinWohlfender/Documents/documents_msw/projects/winter_pressures/local/influenza_model_age_imd"

SubDir_Code <- "scripts"
Subdir_Data <- "data"
Subdir_Output <- "output"



# source R functions ####
list_functions_R <- dir(path = file.path(SubDir_Code, "functions"), recursive = TRUE)
invisible(lapply(X = list_functions_R, FUN = function(x) {source(file.path(SubDir_Code, "functions", x), echo = FALSE)}))
remove(list_functions_R)



# define global variables ####

## number of years of data
Years <- 2023:2025 # 2023-24 to 2025-26

## define parameters ####
List_Age_Groups_Breaks <- c(0, 5, 12, 18, 30, 50, 65, 75, 85)
List_Age_Groups_Names <- paste0(List_Age_Groups_Breaks, "-", lead(List_Age_Groups_Breaks) - 1)
List_Age_Groups_Names[length(List_Age_Groups_Names)] <- "85+"
List_Age_Groups_Names <- factor(x = List_Age_Groups_Names, levels = List_Age_Groups_Names)

# numer of age groups
N_Age_Groups <- length(List_Age_Groups_Names)

# number of IMD groups (quintiles)
N_IMD_Groups <- 5

Table_Age_Groups_IMD_Quintiles <- data.table(age_grp = rep(x = List_Age_Groups_Names, times = N_IMD_Groups),
                                             imd_quintile = rep(x = 1:N_IMD_Groups, each = length(List_Age_Groups_Names)))

# 'List_Broad_Age_Groups_Breaks' must be a subset of 'List_Age_Groups_Breaks'
List_Broad_Age_Groups_Breaks <- c(0, 18, 65)
List_Broad_Age_Groups_Names <- factor(x = c("children", "adults", "older_adults"), levels = c("children", "adults", "older_adults"))

if (length(List_Broad_Age_Groups_Breaks) != length(List_Broad_Age_Groups_Names)) {
  
  warning("List_Broad_Age_Groups_Breaks and List_Broad_Age_Groups_Names don't have the same length.")
  
}

N_Broad_Age_Groups <- length(List_Broad_Age_Groups_Names)

Table_Broad_Ages_Age_Groups <- data.table(age_grp = List_Age_Groups_Names, 
                                          broad_age = fcn_assign_ages(list_values_broad_age_groups = c("children", "adults", "older_adults")))

Table_Age_Groups_IMD_Quintiles_Risk_Levels <- Table_Age_Groups_IMD_Quintiles %>%
  mutate(risk_level = "high") %>%
  bind_rows(Table_Age_Groups_IMD_Quintiles %>%
              mutate(risk_level = "low"))

# variation of risk by broad age and IMD
Table_Broad_Ages_Risk_IMD <- data.table(broad_age = unique(Table_Broad_Ages_Age_Groups$broad_age),
                                        var_risk_imd = c(0.15, 0.25, 0.08))


Table_Periods <- data.table(month = 1:12,
                            period = c(2, 3, 3, 3, 0, 0, 0, 0, 1, 1, 1, 2))

Study_Period <- data.table(date = seq(from = lubridate::ymd("2023-07-01"), to = lubridate::ymd("2026-06-30"), by = 1)) %>%
  mutate(start_of_season = ifelse(month(date) >= 7, year(date), year(date)-1)) %>%
  mutate(month = month(date)) %>%
  left_join(Table_Periods, by = "month") %>%
  dplyr::select(-"month")






## define LAD for which we model an Influenza season (code based on 2021 LADs)
Lad_Code <- "E08000032"





# source R scripts ####
source(file.path("scripts", "setup", "colors.R"))




# source(file.path("scripts", "setup", "load_pop_data.R"))
# source(file.path("scripts", "setup", "load_contact_data.R"))
# source(file.path("scripts", "setup", "subtype_setup.R"))
# source(file.path("scripts", "dummy_data", "produce_known_parameters.R"))
# source(file.path("scripts", "dummy_data", "produce_unknown_parameters.R"))


# source(file.path("scripts", "seir_model.R"))
# source(file.path("scripts", "dummy_mcmc", "mcmc_functions.R"))


