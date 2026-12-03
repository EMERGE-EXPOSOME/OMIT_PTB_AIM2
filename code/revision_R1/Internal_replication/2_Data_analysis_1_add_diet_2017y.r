rm(list=(ls()))
# 1- Prepare steps -------------------------------------
# load package ---------
pacman::p_load("readxl", 
               "purrr", 
               "lubridate", 
               "dplyr", 
               "magrittr",
               "stringr", 
               "rlist", 
               "tidyverse", 
               "tableone", 
               "gghalves", 
               "ddpcr",
               "ggpubr", 
               "corrplot", 
               "glue", 
               "qgcomp", 
               "data.table", 
               "lme4", 
               "lmerTest", 
               "apLCMS", 
               "xMSanalyzer",
               "statmod", 
               "mediation"
               )

# set work directory----------
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs/0_Appeal/3_Internal_validation")

# 1. read and clean confirmed metabolites list-----------------------------
## 1.1 read confirmed metabolites list --- 
fread(str_c(outpath, '/1_Met2017_metabolites_to_be_modelled.csv')) -> meta
meta %>% View()

meta[-12,] %>% 
  dplyr::select(14:ncol(meta)) %>%
  t() %>% 
  as_tibble() %>% 
  dplyr::mutate(Sample_ID = colnames(meta[, 14:ncol(meta)]), 
                subjectid = str_extract(Sample_ID, "\\w+\\d+(?=_)"), 
                visit = str_extract(Sample_ID, "(?<=[A-Z]\\d{4}\\_)\\d")) %>% 
  dplyr::select(Sample_ID, subjectid, visit,  everything()) %>% 
  dplyr::filter(!str_detect(subjectid, "^nist|^q3")) -> meta.data
# impute missing values
meta.data %<>% 
  dplyr::mutate(across(all_of(matches("V\\d+")), ~ifelse(is.na(.x), min(.x/2, na.rm = TRUE), .x)))

## 1.2 read demographic table --- 
df = readRDS(str_c(work.dir, "/3_Outputs/1-ATL AA_Cleaned data_Demographics.rds"))
colnames(df)

## 1.3 import air pollution data ----
# import and merge
read_csv(str_c(inpath, "/Air Pollution/0_Cleaned_data/ATL_AA_CO_average_level_N732.csv")) %>% 
  full_join(
read_csv(str_c(inpath, "/Air Pollution/0_Cleaned_data/ATL_AA_NOx_average_level_N732.csv")), 
  by = "subjectid") %>% 
  full_join(
read_csv(str_c(inpath, "/Air Pollution/0_Cleaned_data/ATL_AA_PM25_average_level_N732.csv")), 
  by = "subjectid") -> ap.data

## 1.4 merging staff ----
# merge demo with air pollution
df %>% 
  dplyr::filter(!is.na(GA_deli)) %>% # select participants with live births: 608
  left_join(ap.data, by = "subjectid") -> df # merged air pollution data containing participants
colnames(df)
# visit-1
df %>% 
  dplyr::filter(!is.na(PM25_avg_1m.visit1)) %>% 
  dplyr::select(subjectid:SpPTBvsHealthyTerm, matches("(1y|6m|3m|1m|cpt).visit1")) -> tmp_v1 # N=547 participants have both [air pollution data] and [live birth delivery] information
colnames(tmp_v1) = str_replace(colnames(tmp_v1), "\\.visit1$", "")
# visit-2
df %>% 
  dplyr::filter(!is.na(PM25_avg_1m.visit2)) %>% 
  dplyr::select(subjectid:SpPTBvsHealthyTerm, matches("(1y|6m|3m|1m|cpt).visit2")) -> tmp_v2 # N=405 participants have both [air pollution data] and [live birth delivery] information
colnames(tmp_v2) = str_replace(colnames(tmp_v2), "\\.visit2$", "")
tmp_v1 %<>% 
  dplyr::mutate(TAM_comb = case_when(TobaccoUse_MRorSR == "Yes"| MarijuanaUse_MRorSR == "Yes" ~ 1, 
                                     TRUE ~ 0), 
                TAM_comb = factor(TAM_comb, labels = c("No", "Yes"), levels = c(0, 1)))
tmp_v2 %<>% 
  dplyr::mutate(TAM_comb = case_when(TobaccoUse_MRorSR == "Yes"| MarijuanaUse_MRorSR == "Yes" ~ 1, 
                                     TRUE ~ 0), 
                TAM_comb = factor(TAM_comb, labels = c("No", "Yes"), levels = c(0, 1)))
# merge main with metabolites data
meta.data %>% 
  dplyr::filter(visit == "1") 
meta.data %>% 
  dplyr::filter(visit == "2")

tmp_v1 %>% 
  left_join(meta.data %>% 
  dplyr::filter(visit == "1"), by = "subjectid") %>% 
  dplyr::filter(visit == "1") -> df.v1 # 288 for visit-1

tmp_v2 %>% 
  left_join(meta.data %>% 
  dplyr::filter(visit == "2"), by = "subjectid") %>% 
  dplyr::filter(visit == "2") -> df.v2 # 256 for visit-2
colnames(df.v2)

# save image
save.image(str_c(outpath, "/DataAnalysis_for_traditional_mediation_2017y.rdata"))

# 2-Diet data merge------------------------------------------------------------
# load data
load(str_c(outpath, "/DataAnalysis_for_traditional_mediation_2017y.rdata"))

load(str_c(work.dir, "/3_Outputs/DataAnalysis_3_AirPollution_Metabolome/!Data_for_DataAnalysis_4.rdata"))
ls()

s1 = df.v1$subjectid %>% unique()
s2 = df_c18.1$subjectid %>% unique()
intersect(s1, s2) # 208 overlaps
union(s1, s2) # 406 union

###########################################
# df.v1 and df.v2 were used for validation
##########################################

# import diet data
fread(str_c(inpath, "/Maternal Diet Data", 
                      "/Block-Bodnar FFQ Data with Assigned Diet Indices_all_June 2024.csv")) -> diet

# filter the participants occured in the demo table
diet %<>% 
  dplyr::filter(subjectid %in% unique(df.v1$subjectid) & visit %in% c("1", "2"))

# select diet patterns we will use in the following analysis
diet %<>% 
  dplyr::select(subjectid, visit,
                DT_CAFFN, 
                # calculated DII variables
                DII_ALL, DII_CAFFEINE
                )
colnames(diet)

# have a glance between serving and scoring
hist(diet$DT_CAFFN)
hist(diet$DII_ALL)

# merge diet data
df.v1 %>% # 288
  left_join(diet %>% dplyr::filter(visit == "1"), by = "subjectid") %>% 
  dplyr::filter(!is.na(DT_CAFFN)) -> df.v1.diet # n=181 out of 288 for 1st visit

df.v2 %>% # 256
  left_join(diet %>% dplyr::filter(visit == "2"), by = "subjectid") %>% 
  dplyr::filter(!is.na(DT_CAFFN)) -> df.v2.diet # n=141 out of 256 for 2st visit


# 3. pairwise mediation analysis -----------------------------------------------------------
## 3.1 import metabolite to be validated ---------------
meta.index = read_xlsx(str_c(work.dir, '/3_Outputs/1_Internal_validation/0_Met2020_metabolites_to_be_validated.xlsx'))

# import scenarios
pair1 = fread(str_c(work.dir, "/3_Outputs/0_Appeal/2_Mediation", 
            "/1_pairwise_mediation_results.csv")) # these are models without GA at sample collection

pair1 %>% 
  dplyr::select(Exposure, Window, Mediator, Mode, Outcome, Visit, contains("IDE")) -> pair2

# re-assign mediator name "V**"
pair2 %>% 
  left_join(meta.index %>% 
              dplyr::select(Metabolite_name, Mediator, Mode, all_of(c("...7"))) %>% 
              dplyr::rename(new.M = "...7")
  ,by = c("Mediator", "Mode")) %>% 
  dplyr::select(-Mediator) %>% 
  dplyr::rename(Mediator = new.M) -> final.pair

colnames(df.v2)

##  3.2 Run pairwise mediation analysis -----------------------------------
### 3.2.1-Run mediation in validation datasets (without adding diet data, N=288 and N=256)--------------------------------------
i = 1
Pairwise_1 = function(i){
  pair_1 = final.pair
  df.1 = df.v1#df.pure.v1
  df.2 = df.v2#df.pure.v2
  # assign data
  if(pair_1$Visit[i] == "v1"){
    data = df.1[which(!is.na(df.1[[glue("{pair_1$Outcome[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10)
  } else if(pair_1$Visit[i] == "v2"){
    data = df.2[which(!is.na(df.2[[glue("{pair_1$Outcome[i]}")]])),]  %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10)
  }
  # pairwise mediation model
  coding1 = glue("{pair_1$Mediator[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  fit1 = lm(as.formula(coding1), data = data)
  coding2 = glue("{pair_1$Outcome[i]} ~ {pair_1$Mediator[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  if(pair_1$Outcome[i] == "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = inverse.gaussian(link = "log")) # inverse gaussian model
  } else if(pair_1$Outcome[i] != "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = binomial(link = "logit")) # logistic model
  }
  summary(fit1)
  summary(fit2)

  medi = mediate(fit1, fit2, treat = glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}"), mediator = glue("{pair_1$Mediator[i]}"), sims = 5000)
  summary(medi)
  
  IQR = quantile(as.matrix(data[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.75) - quantile(as.matrix(data[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.25)
  ddpcr::quiet(
    tmp <- tibble::as_tibble(dplyr::bind_cols(
      Exposure = pair_1$Exposure[i],
      Window = pair_1$Window[i],
      Mediator = pair_1$Mediator[i],
      Metabolite_name = pair_1$Metabolite_name[i],
      Mode = pair_1$Mode[i],
      Outcome = pair_1$Outcome[i],
      Visit = pair_1$Visit[i],
      medi$tau.coef*IQR, medi$tau.ci[1]*IQR,   medi$tau.ci[2]*IQR,   medi$tau.p,  # Total effect
      medi$d.avg*IQR,    medi$d.avg.ci[1]*IQR, medi$d.avg.ci[2]*IQR, medi$d.avg.p,# Indirect effect
      medi$z.avg*IQR,    medi$z.avg.ci[1]*IQR, medi$z.avg.ci[2]*IQR, medi$z.avg.p,# Direct effect
      medi$n.avg*IQR,    medi$n.avg.ci[1]*IQR, medi$n.avg.ci[2]*IQR, medi$n.avg.p # PropMediation
    ))
  )
  colnames(tmp) <- c("Exposure","Window", "Mediator", "Metabolite_name", "Mode", "Outcome", "Visit",
                     "TE",  "TE.LCI",  "TE.UCI",  "TE.Pvalue",
                     "IDE", "IDE.LCI", "IDE.UCI", "IDE.Pvalue",
                     "DE",  "DE.LCI",  "DE.UCI",  "DE.Pvalue",
                     "PropMedi", "PropMedi.LCI", "PropMedi.UCI", "PropMedi.Pvalue")
  return(tmp)
}

# execute 
tictoc::tic()
res.medi.1 = purrr::map_dfr(1:nrow(final.pair), ~ Pairwise_1(.x))
tictoc::toc() # ~43 min
# export
res.medi.1 %>% 
  fwrite(str_c(work.dir, "/3_Outputs/0_Appeal/3_Internal_validation/2_Mediation",
              "/1_pairwise_mediation_results_in2017.csv"))

### 3.2.2-Run mediation in validation datasets (without adding diet data, N=181 and N=141)--------------------------------------
Pairwise_1 = function(i){
  pair_1 = final.pair
  df.1 = df.v1.diet
  df.2 = df.v2.diet
  # assign data
  if(pair_1$Visit[i] == "v1"){
    data = df.1[which(!is.na(df.1[[glue("{pair_1$Outcome[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10)
  } else if(pair_1$Visit[i] == "v2"){
    data = df.2[which(!is.na(df.2[[glue("{pair_1$Outcome[i]}")]])),]  %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10)
  }
  # pairwise mediation model
  coding1 = glue("{pair_1$Mediator[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  fit1 = lm(as.formula(coding1), data = data)
  coding2 = glue("{pair_1$Outcome[i]} ~ {pair_1$Mediator[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  if(pair_1$Outcome[i] == "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = inverse.gaussian(link = "log")) # inverse gaussian model
  } else if(pair_1$Outcome[i] != "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = binomial(link = "logit")) # logistic model
  }
  summary(fit1)
  summary(fit2)

  medi = mediate(fit1, fit2, treat = glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}"), mediator = glue("{pair_1$Mediator[i]}"), sims = 5000)
  summary(medi)
  
  IQR = quantile(as.matrix(data[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.75) - quantile(as.matrix(data[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.25)
  ddpcr::quiet(
    tmp <- tibble::as_tibble(dplyr::bind_cols(
      Exposure = pair_1$Exposure[i],
      Window = pair_1$Window[i],
      Mediator = pair_1$Mediator[i],
      Metabolite_name = pair_1$Metabolite_name[i],
      Mode = pair_1$Mode[i],
      Outcome = pair_1$Outcome[i],
      Visit = pair_1$Visit[i],
      medi$tau.coef*IQR, medi$tau.ci[1]*IQR,   medi$tau.ci[2]*IQR,   medi$tau.p,  # Total effect
      medi$d.avg*IQR,    medi$d.avg.ci[1]*IQR, medi$d.avg.ci[2]*IQR, medi$d.avg.p,# Indirect effect
      medi$z.avg*IQR,    medi$z.avg.ci[1]*IQR, medi$z.avg.ci[2]*IQR, medi$z.avg.p,# Direct effect
      medi$n.avg*IQR,    medi$n.avg.ci[1]*IQR, medi$n.avg.ci[2]*IQR, medi$n.avg.p # PropMediation
    ))
  )
  colnames(tmp) <- c("Exposure","Window", "Mediator", "Metabolite_name", "Mode", "Outcome", "Visit",
                     "TE",  "TE.LCI",  "TE.UCI",  "TE.Pvalue",
                     "IDE", "IDE.LCI", "IDE.UCI", "IDE.Pvalue",
                     "DE",  "DE.LCI",  "DE.UCI",  "DE.Pvalue",
                     "PropMedi", "PropMedi.LCI", "PropMedi.UCI", "PropMedi.Pvalue")
  return(tmp)
}

# execute 
tictoc::tic()
res.medi.2 = purrr::map_dfr(1:nrow(final.pair), ~ Pairwise_1(.x))
tictoc::toc() # ~43 min
# export
res.medi.2 %>% 
  fwrite(str_c(work.dir, "/3_Outputs/0_Appeal/3_Internal_validation/1_Diet",
              "/1_pairwise_mediation_results_in2017_null.csv"))


### 3.2.3-Run mediation in validation datasets (adding DT_CAFFN, N=181 and N=141)--------------------------------------
Pairwise_1 = function(i){
  pair_1 = final.pair
  df.1 = df.v1.diet
  df.2 = df.v2.diet
  # assign data
  if(pair_1$Visit[i] == "v1"){
    data = df.1[which(!is.na(df.1[[glue("{pair_1$Outcome[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10)
  } else if(pair_1$Visit[i] == "v2"){
    data = df.2[which(!is.na(df.2[[glue("{pair_1$Outcome[i]}")]])),]  %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10)
  }
  # pairwise mediation model
  coding1 = glue("{pair_1$Mediator[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + DT_CAFFN + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  fit1 = lm(as.formula(coding1), data = data)
  coding2 = glue("{pair_1$Outcome[i]} ~ {pair_1$Mediator[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + DT_CAFFN + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  if(pair_1$Outcome[i] == "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = inverse.gaussian(link = "log")) # inverse gaussian model
  } else if(pair_1$Outcome[i] != "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = binomial(link = "logit")) # logistic model
  }
  summary(fit1)
  summary(fit2)

  medi = mediate(fit1, fit2, treat = glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}"), mediator = glue("{pair_1$Mediator[i]}"), sims = 5000)
  summary(medi)
  
  IQR = quantile(as.matrix(data[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.75) - quantile(as.matrix(data[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.25)
  ddpcr::quiet(
    tmp <- tibble::as_tibble(dplyr::bind_cols(
      Exposure = pair_1$Exposure[i],
      Window = pair_1$Window[i],
      Mediator = pair_1$Mediator[i],
      Metabolite_name = pair_1$Metabolite_name[i],
      Mode = pair_1$Mode[i],
      Outcome = pair_1$Outcome[i],
      Visit = pair_1$Visit[i],
      medi$tau.coef*IQR, medi$tau.ci[1]*IQR,   medi$tau.ci[2]*IQR,   medi$tau.p,  # Total effect
      medi$d.avg*IQR,    medi$d.avg.ci[1]*IQR, medi$d.avg.ci[2]*IQR, medi$d.avg.p,# Indirect effect
      medi$z.avg*IQR,    medi$z.avg.ci[1]*IQR, medi$z.avg.ci[2]*IQR, medi$z.avg.p,# Direct effect
      medi$n.avg*IQR,    medi$n.avg.ci[1]*IQR, medi$n.avg.ci[2]*IQR, medi$n.avg.p # PropMediation
    ))
  )
  colnames(tmp) <- c("Exposure","Window", "Mediator", "Metabolite_name", "Mode", "Outcome", "Visit",
                     "TE",  "TE.LCI",  "TE.UCI",  "TE.Pvalue",
                     "IDE", "IDE.LCI", "IDE.UCI", "IDE.Pvalue",
                     "DE",  "DE.LCI",  "DE.UCI",  "DE.Pvalue",
                     "PropMedi", "PropMedi.LCI", "PropMedi.UCI", "PropMedi.Pvalue")
  return(tmp)
}

# execute 
tictoc::tic()
res.medi.3 = purrr::map_dfr(1:nrow(final.pair), ~ Pairwise_1(.x))
tictoc::toc() # ~43 min
# export
res.medi.3 %>% 
  fwrite(str_c(work.dir, "/3_Outputs/0_Appeal/3_Internal_validation/1_Diet",
              "/1_pairwise_mediation_results_in2017_add_[DT_CAFFN].csv"))


### 3.2.4-Run mediation in validation datasets (adding DII_ALL, N=181 and N=141)--------------------------------------
Pairwise_1 = function(i){
  pair_1 = final.pair
  df.1 = df.v1.diet
  df.2 = df.v2.diet
  # assign data
  if(pair_1$Visit[i] == "v1"){
    data = df.1[which(!is.na(df.1[[glue("{pair_1$Outcome[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10)
  } else if(pair_1$Visit[i] == "v2"){
    data = df.2[which(!is.na(df.2[[glue("{pair_1$Outcome[i]}")]])),]  %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10)
  }
  # pairwise mediation model
  coding1 = glue("{pair_1$Mediator[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + DII_ALL + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  fit1 = lm(as.formula(coding1), data = data)
  coding2 = glue("{pair_1$Outcome[i]} ~ {pair_1$Mediator[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + DII_ALL + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  if(pair_1$Outcome[i] == "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = inverse.gaussian(link = "log")) # inverse gaussian model
  } else if(pair_1$Outcome[i] != "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = binomial(link = "logit")) # logistic model
  }
  summary(fit1)
  summary(fit2)

  medi = mediate(fit1, fit2, treat = glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}"), mediator = glue("{pair_1$Mediator[i]}"), sims = 5000)
  summary(medi)
  
  IQR = quantile(as.matrix(data[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.75) - quantile(as.matrix(data[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.25)
  ddpcr::quiet(
    tmp <- tibble::as_tibble(dplyr::bind_cols(
      Exposure = pair_1$Exposure[i],
      Window = pair_1$Window[i],
      Mediator = pair_1$Mediator[i],
      Metabolite_name = pair_1$Metabolite_name[i],
      Mode = pair_1$Mode[i],
      Outcome = pair_1$Outcome[i],
      Visit = pair_1$Visit[i],
      medi$tau.coef*IQR, medi$tau.ci[1]*IQR,   medi$tau.ci[2]*IQR,   medi$tau.p,  # Total effect
      medi$d.avg*IQR,    medi$d.avg.ci[1]*IQR, medi$d.avg.ci[2]*IQR, medi$d.avg.p,# Indirect effect
      medi$z.avg*IQR,    medi$z.avg.ci[1]*IQR, medi$z.avg.ci[2]*IQR, medi$z.avg.p,# Direct effect
      medi$n.avg*IQR,    medi$n.avg.ci[1]*IQR, medi$n.avg.ci[2]*IQR, medi$n.avg.p # PropMediation
    ))
  )
  colnames(tmp) <- c("Exposure","Window", "Mediator", "Metabolite_name", "Mode", "Outcome", "Visit",
                     "TE",  "TE.LCI",  "TE.UCI",  "TE.Pvalue",
                     "IDE", "IDE.LCI", "IDE.UCI", "IDE.Pvalue",
                     "DE",  "DE.LCI",  "DE.UCI",  "DE.Pvalue",
                     "PropMedi", "PropMedi.LCI", "PropMedi.UCI", "PropMedi.Pvalue")
  return(tmp)
}

# execute 
tictoc::tic()
res.medi.4 = purrr::map_dfr(1:nrow(final.pair), ~ Pairwise_1(.x))
tictoc::toc() # ~43 min
# export
res.medi.4 %>% 
  fwrite(str_c(work.dir, "/3_Outputs/0_Appeal/3_Internal_validation/1_Diet",
              "/1_pairwise_mediation_results_in2017_add_[DII_ALL].csv"))



#######################################################################################
outpath
outpath <- str_c(work.dir, "/3_Outputs/0_Appeal/3_Internal_validation")

# 4-Visualize results with various strategies --------------------------------
# 4.1 read data ------
# main analysis results:(appeal version)
fread(str_c(work.dir, "/3_Outputs/0_Appeal/2_Mediation",
            "/1_pairwise_mediation_results.csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> main
# s0: Internal validation merge.Results
fread(str_c(outpath, "/2_Mediation",
            "/1_pairwise_mediation_results_in2017.csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s0

# s1: only included those have diet data (smaller sample size), but diet data were not used in the analyses
fread(str_c(outpath, "/1_Diet",
            "/1_pairwise_mediation_results_in2017_null.csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s1

# s2: add DT_CAFFN (raw caffeine intake, based on FFQ data)
fread(str_c(outpath, "/1_Diet",
            "/1_pairwise_mediation_results_in2017_add_[DT_CAFFN].csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s2
# s3: add DII_ALL, which indicates overall inflammatory diet index of individuals, including caffeine consumption 
fread(str_c(outpath, "/1_Diet",
            "/1_pairwise_mediation_results_in2017_add_[DII_ALL].csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s3

# 4.2 read metabolites information ----
fread(str_c(work.dir, "/3_Outputs/DataAnalysis_8_PairwiseMediation", 
      "/0_Confirmed_metabolites_XtoM_rawp0.05.csv")) %>%
  dplyr::select(Components, Mode, Metabolite_1) %>% unique() %>% 
  dplyr::rename(Mediator = "Components") -> metabolites
readxl::read_excel(str_c(work.dir, "/3_Outputs/1_Internal_validation", 
      "/0_Met2020_metabolites_to_be_validated.xlsx")) %>%
  dplyr::select(Mode, Metabolite_name, all_of("...7")) %>% unique() %>% 
  dplyr::rename(Mediator = "...7", Metabolite_1 = "Metabolite_name") -> metabolites.new

#integrate metabolite information into results
main %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Metabolite_1 = str_replace(Metabolite_1, "(D-|L-)", "")) %>%
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "main", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>% 
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  dplyr::mutate(P_fdr = p.adjust(IDE.Pvalue, method = "BH"))
s0 %<>% 
  left_join(metabolites.new, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s0", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  dplyr::mutate(P_fdr = p.adjust(IDE.Pvalue, method = "BH"))
s1 %<>% 
  left_join(metabolites.new, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s1", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  dplyr::mutate(P_fdr = p.adjust(IDE.Pvalue, method = "BH"))
s2 %<>% 
  left_join(metabolites.new, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s2", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  dplyr::mutate(P_fdr = p.adjust(IDE.Pvalue, method = "BH"))
s3 %<>% 
  left_join(metabolites.new, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s3", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  dplyr::mutate(P_fdr = p.adjust(IDE.Pvalue, method = "BH"))

# 4.3 combine results ----
fig.sensi <- rbind(main, s0, s1, s2, s3) %>%
  dplyr::mutate(sig = ifelse(IDE.Pvalue < 0.05, 1, 0)) # set p-value < 0.05 as significant
fig.sensi$Pair %>% unique() %>% as.matrix() %>% as.vector() -> pair.levels

library(patchwork)
library(RColorBrewer)

fig.sensi %<>% 
  dplyr::mutate(Group = factor(Group, levels = c("main", "s0", "s1", "s2", "s3")), 
                Pair = factor(Pair, levels = pair.levels), 
                Visit = factor(Visit, levels = c("v1", "v2")), 
                Exposure = factor(Exposure, levels = c("CO", "NOx", "PM25")), 
                Metabolite = factor(Metabolite, levels = fig.sensi$Metabolite %>% unique()), 
                Outcome = factor(Outcome, levels = fig.sensi$Outcome %>% unique()))

fig.sensi %>% View()                
# visit-1 ====
fig.sensi %>% 
  dplyr::mutate(Metabolite = str_replace(Metabolite, "(D-|L-)", "")) %>%
  dplyr::filter(Visit == "v1") -> fig.sensi.v1
fig.sensi.v1 %>% 
  dplyr::filter(Group == "main" & sig == 1) %>% 
  .$Pair %>% unique() -> sig.idx 
fig.sensi.v1 %<>% 
  dplyr::filter(Pair  %in% sig.idx)
fig.sensi.v1$Pair %>% unique()

# p1: time windows
p1 = fig.sensi.v1 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Window)) + 
  scale_fill_manual(values = c("#FCEFC9", "#ACA6D1", "#8881BC", "#4850A0", "#103B95")) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p2: pollutants
p2 = fig.sensi.v1 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Exposure)) + 
  scale_fill_manual(values = c("lightgrey", "#dd9ba9", "#9085a4", "#c490b4")) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p3: metabolites
p3 = fig.sensi.v1 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Metabolite)) + 
  scale_fill_manual(values = brewer.pal(11, "Set3")[1:3]) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p4: outcomes
p4 = fig.sensi.v1 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Outcome)) + 
  scale_fill_manual(values = c("#C4C41A", "#BE1160", "#BAD3E9", "#F7C667", "#664498")) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p5: main figure
p5 = fig.sensi.v1 %>%       
  ggplot(aes(Group, Pair)) +
  geom_tile(aes(fill = IDE)) + 
  scale_fill_gradient2(low = "#16a0ca", high = "#dd4444ed", mid = "white", midpoint = 0) + 
  theme_bw() + 
  theme(panel.spacing = unit(0, "cm", data = NULL), 
        axis.text = element_text(size = 14), 
        axis.title = element_text(size = 14), 
        plot.title = element_text(size = 14, face = "bold")) +
  geom_point(data = fig.sensi.v1 %>% dplyr::filter(sig == 1),  # remember change datasets here
             aes(Group, Pair), 
             shape = 42, size = 8, color = "#4e4c4cf5") + 
  theme_bw() + 
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom")
# COMBINE
(p1|p2|p3|p4|p5) + plot_layout(widths = c(0.5,0.5,0.5,0.5, 5), guides = "collect") &
  theme(plot.margin = unit(c(0,0,0,0), "cm"), 
        legend.position = "right", 
        axis.text = element_text(size = 18))
# export
ggsave(str_c(outpath, "/1_Diet/Attempts(visit-1)", ".png"), 
       height = 15, width = 10, dpi = 600)


# another way to plot visit-1------------------
fig.sensi.v1 %<>% 
  dplyr::mutate(EMD = paste(Exposure, Metabolite, Outcome, sep = "_"))

fig.sensi.v1 %>% 
  ggplot(
    aes(
      y = Group,
      x = IDE,
      xmin = IDE.LCI,
      xmax = IDE.UCI
    )
  ) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbarh(height = 0.2, size = 0.8) +
    geom_point(size = 2) +
    facet_grid(
      rows = vars(EMD),
      cols = vars(Window),
      scales = "free_x",
      space  = "free_x"
    ) +
    theme_bw() +
    labs(
      x = "Effect estimate (95% CI)",
      y = NULL
    ) +
    theme(
      strip.text = element_text(size = 12),
      axis.text.y = element_text(size = 11),
      axis.text.x = element_text(size = 11),
      panel.grid.minor = element_blank()
    )

plots <- lapply(split(fig.sensi.v1, fig.sensi.v1$EMD), function(d) {
  ggplot(d, aes(y = Group, x = IDE, xmin = IDE.LCI, xmax = IDE.UCI)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbarh(height = 0.2) +
    geom_point() +
    facet_wrap(~Window, nrow = 1, scales = "fixed") +
    theme_bw() +
    labs(title = unique(d$EMD), y = NULL, x = "Effect (95% CI)")
})

wrap_plots(plots, ncol = 1)
# export
ggsave(str_c(outpath, "/1_Diet/Forest_plot(visit-1)", ".png"), 
       height = 15, width = 10, dpi = 600)


# visit-2====
fig.sensi %>% 
  dplyr::mutate(Metabolite = str_replace(Metabolite, "(D-|L-)", "")) %>%
  dplyr::filter(Visit == "v2") -> fig.sensi.v2
fig.sensi.v2 %>% 
  dplyr::filter(Group == "main" & sig == 1) %>% 
  .$Pair %>% unique() -> sig.idx 
fig.sensi.v2 %<>% 
  dplyr::filter(Pair  %in% sig.idx)
fig.sensi.v2$Pair %>% unique()
fig.sensi.v2 %>% View()
# p1: time windows
p1 = fig.sensi.v2 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Window)) + 
  scale_fill_manual(values = c("#FCEFC9", "#ACA6D1", "#8881BC", "#4850A0", "#103B95")) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p2: pollutants
p2 = fig.sensi.v2 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Exposure)) + 
  scale_fill_manual(values = c("lightgrey", "#dd9ba9", "#9085a4", "#c490b4")) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p3: metabolites
p3 = fig.sensi.v2 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Metabolite)) + 
  scale_fill_manual(values = brewer.pal(11, "Set3")[1:7]) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p4: outcomes
p4 = fig.sensi.v2 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Outcome)) + 
  scale_fill_manual(values = c("#C4C41A", "#BE1160", "#BAD3E9", "#F7C667", "#664498")) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p5: main figure
p5 = fig.sensi.v2 %>%       
  ggplot(aes(Group, Pair)) +
  geom_tile(aes(fill = IDE)) + 
  scale_fill_gradient2(low = "#16a0ca", high = "#dd4444ed", mid = "white", midpoint = 0) + 
  theme_bw() + 
  theme(panel.spacing = unit(0, "cm", data = NULL), 
        axis.text = element_text(size = 14), 
        axis.title = element_text(size = 14), 
        plot.title = element_text(size = 14, face = "bold")) +
  geom_point(data = fig.sensi.v2 %>% dplyr::filter(sig == 1),  # remember change datasets here
             aes(Group, Pair), 
             shape = 42, size = 8, color = "#4e4c4cf5") + 
  theme_bw() + 
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom")
# COMBINE
(p1|p2|p3|p4|p5) + plot_layout(widths = c(0.5,0.5,0.5,0.5, 5), guides = "collect") &
  theme(plot.margin = unit(c(0,0,0,0), "cm"), 
        legend.position = "right", 
        axis.text = element_text(size = 18))
# export
ggsave(str_c(outpath, "/1_Diet/Attempts(visit-2)", ".png"), 
       height = 15, width = 10, dpi = 600)


# another way to plot visit-2------------------
fig.sensi.v2 %<>% 
  dplyr::mutate(EMD = paste(Exposure, Metabolite, Outcome, sep = "_"))

fig.sensi.v2 %>% 
  ggplot(
    aes(
      y = Group,
      x = IDE,
      xmin = IDE.LCI,
      xmax = IDE.UCI
    )
  ) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbarh(height = 0.2, size = 0.8) +
    geom_point(size = 2) +
    facet_grid(
      rows = vars(EMD),
      cols = vars(Window),
      scales = "free_x",
      space  = "free_x"
    ) +
    theme_bw() +
    labs(
      x = "Effect estimate (95% CI)",
      y = NULL
    ) +
    theme(
      strip.text = element_text(size = 12),
      axis.text.y = element_text(size = 11),
      axis.text.x = element_text(size = 11),
      panel.grid.minor = element_blank()
    )

plots <- lapply(split(fig.sensi.v2, fig.sensi.v2$EMD), function(d) {
  ggplot(d, aes(y = Group, x = IDE, xmin = IDE.LCI, xmax = IDE.UCI)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbarh(height = 0.2) +
    geom_point() +
    facet_wrap(~Window, nrow = 1, scales = "free") +
    theme_bw() +
    labs(title = unique(d$EMD), y = NULL, x = "Effect (95% CI)")
})

wrap_plots(plots, ncol = 1)
# export
ggsave(str_c(outpath, "/1_Diet/Forest_plot(visit-2)", ".png"), 
       height = 15, width = 10, dpi = 600)




























###################################################
# 4-Tidy results: combine main analysis and validation results together for manuscript-----------------------
# set work directory----------
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs/1_Internal_validation")
# below we extract results from main analysis according to 
pairs_2

# 4.1 TRAP-MWAS   individual pollutant----
pairs_2 %>% 
  dplyr::filter(Exposure != "mixture") %>% 
  dplyr::select(-Outcome) %>% 
  unique()  -> main.pair_1
# import rdata containing main analysis results
res1 = readRDS(file = str_c(work.dir, "/3_Outputs/DataAnalysis_3_AirPollution_Metabolome", 
                                   "/MWAS_AirPollution_Metabolome_visit1.rds"))
res2 = readRDS(file = str_c(work.dir, "/3_Outputs/DataAnalysis_3_AirPollution_Metabolome", 
                                   "/MWAS_AirPollution_Metabolome_visit2.rds"))

i = 1
F_ext_res = function(i){
  expo = str_c(main.pair_1$Exposure[i], "_avg_", main.pair_1$Window[i])
  meta = main.pair_1$Mediator[i]
  switch(main.pair_1$Visit[i], 
         "v1" = { # 1st visit
           res = res1
         }, 
         "v2" = { # 2nd visit
           res = res2
         })
  switch(main.pair_1$Mode[i],
        "Positive"={
          mode = "hilic" # hilic
        },
        "Negative"={
          mode = "c18" # c18
        })
  res[[expo]][[mode]] %>% 
    dplyr::filter(Components == main.pair_1$Mediator[i]) %>% 
    dplyr::select(aCoef:Pvalue_a) -> tmp
  return(tmp)
}
#execute
main.pair_1 %>% 
  cbind(
    purrr::map_dfr(1:nrow(main.pair_1), F_ext_res)
  ) %>% 
  arrange(Visit, Exposure, Window, Metabolite_name) -> main.res.1

# 4.2 TRAP-MWAS   mixture pollutant ----
pairs_2 %>% 
  dplyr::filter(Exposure == "mixture") %>% 
  dplyr::select(-Outcome) %>% 
  unique()  -> main.pair_2
# import rdata containing main analysis results
res = readRDS(file = str_c(work.dir, "/3_Outputs/DataAnalysis_3_AirPollution_Metabolome/Mixture_analysis_qgcomp", 
                                   "/MWAS_AirPollution_mixture_All(cros_and_long)_results.rds"))

res[["v1"]][["c18"]][["coef"]][["1m"]]
i = 1
F_ext_res.2 = function(i){
  main.pair = main.pair_2
  res = res

  window = main.pair$Window[i]
  meta = main.pair$Mediator[i]
  visit = main.pair$Visit[i]
  switch(main.pair$Mode[i],
        "Positive"={
          mode = "hilic" # hilic
        },
        "Negative"={
          mode = "c18" # c18
        })
  res[[visit]][[mode]][["coef"]][[window]] %>% 
    dplyr::filter(Outcome == main.pair$Mediator[i]) %>% 
    dplyr::select(MixEffect:P.value) -> tmp
  return(tmp)
}
#execute
main.pair_2 %>% 
  cbind(
    purrr::map_dfr(1:nrow(main.pair_2), F_ext_res.2)
  ) %>% 
  arrange(Visit, Exposure, Window, Metabolite_name) -> main.res.2


# 4.3 birthga-MWAS ----
library(glue)
pairs_2 %>% 
  dplyr::filter(Outcome == "birthga") %>% 
  dplyr::select(-Exposure, -Window) %>% 
  unique()  -> main.pair_3

i = 2
F_ext_res.3 = function(i){
  main.pair = main.pair_3

  meta = main.pair$Mediator[i]
  visit = main.pair$Visit[i]
  switch(main.pair$Mode[i],
        "Positive"={
          mode = "hilic" # hilic
        },
        "Negative"={
          mode = "c18" # c18
        })
  res = read_xlsx(glue(work.dir, "/3_Outputs/DataAnalysis_2_Metabolome_PTB","/MWAS_{main.pair$Outcome[i]}_{visit}_{mode}.xlsx"))
  res %>% 
    dplyr::filter(Components == main.pair$Mediator[i]) %>% 
    dplyr::select(aPctCg:Pvalue_a) -> tmp

  return(tmp)
}
#execute
main.pair_3 %>% 
  cbind(
    purrr::map_dfr(1:nrow(main.pair_3), F_ext_res.3)
  ) %>% 
  arrange(Visit, Outcome,Metabolite_name) -> main.res.3


# 4.4 PTBs-MWAS ----
pairs_2 %>% 
  dplyr::filter(Outcome != "birthga") %>% 
  dplyr::select(-Exposure, -Window) %>% 
  unique()  -> main.pair_4

i = 2
F_ext_res.4 = function(i){
  main.pair = main.pair_4

  meta = main.pair$Mediator[i]
  visit = main.pair$Visit[i]
  switch(main.pair$Mode[i],
        "Positive"={
          mode = "hilic" # hilic
        },
        "Negative"={
          mode = "c18" # c18
        })
  res = read_xlsx(glue(work.dir, "/3_Outputs/DataAnalysis_2_Metabolome_PTB","/MWAS_{main.pair$Outcome[i]}_{visit}_{mode}.xlsx"))
  res %>% 
    dplyr::filter(Components == main.pair$Mediator[i]) %>% 
    dplyr::select(aOR:Pvalue_a) -> tmp

  return(tmp)
}
#execute
main.pair_4 %>% 
  cbind(
    purrr::map_dfr(1:nrow(main.pair_4), F_ext_res.4)
  ) %>% 
  arrange(Visit, Outcome, Metabolite_name) -> main.res.4

# 4.5 export results ----
dfs = list("Individual_pollutant" = main.res.1, 
           "Mixture_pollutant" = main.res.2)
dfs %>% 
  openxlsx::write.xlsx(file = str_c(outpath, "/0_MWAS_results_Exposure MWAS_main.xlsx"))

main.res.3 %>% 
  fwrite(str_c(outpath, "/0_MWAS_birthga_main.csv"))
main.res.4 %>% 
  fwrite(str_c(outpath, "/0_MWAS_PTB_subtypes_main.csv"))