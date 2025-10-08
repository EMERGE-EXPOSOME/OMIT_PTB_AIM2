rm(list=(ls()))
# 1- Prepare steps =====================================
# load package ---------
pacman::p_load("readxl", 
               "purrr", 
               "lubridate", 
               "dplyr", 
               "magrittr",
               "stringr", 
               "rlist", 
               "tidyverse")

# set work directory-----------------------
work.dir = str_c(getwd(), "/1_Aim2_TRAP_metabolome_PTB")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs")


# 2- Import demographic data-----------------------
read_csv(str_c(outpath, "/ATL_AA_Demographics_data.csv")) -> df

# 2.1 data clean for covaraites and outcome variables------------------------
# 2.1.1 clean the covariates in the minimum adjustment set, including: -------------------
# Age, no steps are need to clean for this var
df$age_enrollment %>% summary()

# BMI, no steps are need to clean for this var
df$FirstPrenatalBMI %>% summary()

# Smoking and other behaviors(alcohol, cannabis...)
df %<>% 
  dplyr::mutate(across(any_of(c("TobaccoUse_MR", "TobaccoUse_MRorSR", 
                                  "MarijuanaUse_MR", "MarijuanaUse_MRorSR", 
                                  "AlcoholUse_MR", "AlcoholUse_MRorSR")), 
                       ~ factor(as.factor(.x), labels = c("No", "Yes"))))

# Family income
df$income %>% table(useNA = "always")
df %<>% 
  dplyr::mutate(income_3cat = case_when(income == 0 ~ "<100%", 
                                        income  %in% c(1,2) ~ "100-149%", 
                                        income  %in% c(3,4,5,6) ~ ">=150%", 
                                        TRUE ~ NA)) %>% 
  dplyr::mutate(across(income_3cat, ~ factor(as.factor(.x), levels = c("<100%", "100-149%", ">=150%", NA))))

# insurance
df$PresInsurance_3.level %>% table(useNA = "always")
df %<>% 
  dplyr::mutate(insurrance = case_when(PresInsurance_3.level %in% c(1,2) ~ "Medicaid", 
                                       PresInsurance_3.level == 3 ~ "Private", 
                                       TRUE ~ NA)) %>% 
  dplyr::mutate(across(insurrance, ~ factor(as.factor(.x), levels = c("Medicaid", "Private", NA))))

# Gestational age (GA) at sample collection (as modifier of metabolome)
df$gasamp1_wk.10 %>% summary() # no needs to clean this variable
df$gasamp2_wk.10 %>% summary() # no needs to clean

# Fetal sex (as potential modifier for all sets of analysis) values of "11" "12" and "22" represent twins, so we excluded (set them as NA)
df$Sex %>% table(useNA = "always") 
df %<>% 
  dplyr::mutate(infant_sex = case_when(Sex %in% c(11, 12, 21, 22) ~ NA, 
                                       Sex == 1 ~ "Male", 
                                       Sex == 2 ~ "Female", 
                                       TRUE ~ NA)) %>% 
  dplyr::mutate(across(infant_sex, ~ factor(.x, levels = c("Male", "Female", NA))))

# 2.1.2 clean all of the other covariates exist in DAG plot, including: --------------------------------
# Parity
df$parity %>% table()
df %<>% 
  dplyr::mutate(parity_3cat = case_when(parity == 0 ~ "Nulliparity", 
                                        parity == 1 ~ "Primiparity", 
                                        parity >= 2 ~ "Multiparity", 
                                        TRUE ~ NA)) %>% 
  dplyr::mutate(across(parity_3cat, ~ factor(.x, levels = c("Nulliparity", "Primiparity", "Multiparity", NA))))

# Pre-pregnancy chronic disease, like hypertension and diabetes
df$c_htn %>% table(useNA = "always")
df %<>% 
  dplyr::mutate(c_htn = case_when(c_htn == 0 ~ "No", 
                                  c_htn == 1 ~ "Yes", 
                                  TRUE ~ NA)) %>% 
  dplyr::mutate(across(c_htn, ~ factor(.x, levels = c("No", "Yes", NA))))

# Pregnancy complications, like HDP, GDM...
df$g_htn %>% table(useNA = "always")
df %<>% 
  dplyr::mutate(across(g_htn, ~ factor(.x, levels = c(0, 1, 2, NA), labels = c("No", "Gestational Hypertension", "Preeclampsia"))))
# gestational hypertension and preeclampsia
df %<>% 
  dplyr::mutate(gh = case_when(g_htn == "No" ~ "No", 
                               g_htn %in% c("Gestational Hypertension", "Preeclampsia") ~ "Yes", 
                               TRUE ~ NA)) %>% 
  dplyr::mutate(across(gh, ~ factor(.x, levels = c("No", "Yes", NA))))

# gestational diabetes mellitus
df %<>% 
  dplyr::mutate(gdm = case_when(g_dm == 0 ~ "No", 
                                g_dm == 1 ~ "Yes", 
                                TRUE ~ NA)) %>% 
  dplyr::mutate(across(gdm, ~ factor(.x, levels = c("No", "Yes", NA))))

# Education
df$Education_4.level %>% table(useNA = "always")
df$Education_2.level %>% table(useNA = "always")
df$Education_3.level %>% table(useNA = "always")

df %<>% 
  dplyr::mutate(across(Education_3.level, ~ factor(.x, labels = c("Less than high school", "High school", "Some college or more"))))

# 2.1.3 clean outcomes variables, including: -------------------------------------------------
# Gestational age (continuous variable)
df %<>% 
  dplyr::mutate(GA_deli = GA_WKS + GA_DAYS/7) %>% 
  dplyr::mutate(GA_deli = case_when(birthoutcome %in% c("FullTerm", "EarlyTerm", "Preterm") ~ GA_deli, 
                                    TRUE ~ NA))

# Preterm, EarlyTerm and FullTerm (categorical variable)
df %<>% 
  dplyr::mutate(preterm_3cat = case_when(birthoutcome == "Preterm" ~ "Preterm", 
                                         birthoutcome == "EarlyTerm" ~ "EarlyTerm", 
                                         birthoutcome == "FullTerm" ~ "FullTerm",
                                         TRUE ~ NA))# all live births
# preterm -1: AllPTBvsFullTerm (control: only full term birth)
df %<>% 
  dplyr::mutate(AllPTBvsFullTerm = case_when(preterm_3cat == "FullTerm" ~ 0, 
                                             preterm_3cat == "Preterm" ~ 1,
                                             TRUE ~ NA)) %>%
  dplyr::mutate(across(AllPTBvsFullTerm, ~ factor(.x, levels = c("0", "1", NA), labels = c("FullTerm", "Preterm"))))
df$AllPTBvsFullTerm %>% table(useNA = "always")
# preterm -2: AllPTBvsAllTerm (control: early term birth plus full term birth)
df %<>% 
  dplyr::mutate(AllPTBvsAllTerm = case_when(preterm_3cat %in%  c("EarlyTerm","FullTerm") ~ 0, 
                                            preterm_3cat == "Preterm" ~ 1,
                                            TRUE ~ NA)) %>%
  dplyr::mutate(across(AllPTBvsAllTerm, ~ factor(.x, levels = c("0", "1", NA), labels = c("AllTerm", "Preterm"))))
df$AllPTBvsAllTerm %>% table(useNA = "always")
# preterm -3: AllsPTBvsHealthyFullTerm (control: health full term birth, which indicates that  they didn’t experience with any medical conditions like IUGR, maternal GDM/ hypertension etc, nothing to do with labor method)
df %<>% 
  dplyr::mutate(SpPTBvsHealthyFullTerm = case_when(preterm_3cat == "Preterm" & Comp_SpPTBvsALLFullTerm == 1 ~ 1, 
                                                   preterm_3cat == "FullTerm" & Comp_SpPTBSpETBvsHealthyFullTerm == 0 ~ 0,
                                                   TRUE ~ NA)) %>%
  dplyr::mutate(across(SpPTBvsHealthyFullTerm, ~ factor(.x, levels = c("0", "1", NA), labels = c("Healthy FullTerm", "Spontaneous Preterm"))))
df$SpPTBvsHealthyFullTerm %>% table(useNA = "always")

# preterm -4: AllsPTBvsHealthyTerm (control: health term birth, which includes healthy early-term-birth and full-term-birth.
df %<>% 
  dplyr::mutate(SpPTBvsHealthyTerm = case_when(preterm_3cat == "Preterm" & Comp_SpPTBvsALLFullTerm == 1 ~ 1, 
                                               preterm_3cat %in%  c("EarlyTerm","FullTerm") & !is.na(Comp_SpPTBSpETBvsHealthyFullTerm) ~ 0,
                                               TRUE ~ NA)) %>%
  dplyr::mutate(across(SpPTBvsHealthyTerm, ~ factor(.x, levels = c("0", "1", NA), labels = c("Healthy AllTerm", "Spontaneous Preterm"))))
df$SpPTBvsHealthyTerm %>% table(useNA = "always")

# export
df %>% 
  saveRDS(str_c(outpath, "/1-ATL AA_Cleaned data_Demographics.rds"))


