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
outpath <- str_c(work.dir, "/3_Outputs")

# 1. read and clean confirmed metabolites list-----------------------------
## 1.1 read confirmed metabolites list
readxl::read_xlsx(str_c(outpath,"/@_mzMine", 
                        "/Part_1_Metabolite_Signatures_for_mzMine_Jan21.2026.xlsx")) %>% # metabolites in individual TRAP
  dplyr::select(mz, time, Components, Mode, Metabolite_1:Metabolite_6, all_of(c("Score #1-Youran", "Score #3-Donghai"))) %>% 
  dplyr::rename(Score_1 = "Score #1-Youran",
                Score_3 = "Score #3-Donghai") %>% 
  dplyr::filter(Score_1 == 3 | Score_3 == 3)  -> confirmed_metabolites_p1
readxl::read_xlsx(str_c(outpath,"/@_mzMine", 
                        "/Part_2_Metabolite_Signatures_for_mzMine_update_mixture_Jan21.2026.xlsx")) %>% # extra metabolites in TRAP mixture
  dplyr::select(mz, time, Components, Mode,  all_of(c("Score #1-Youran", "Score #3-Donghai"))) %>% 
  dplyr::rename(Score_1 = "Score #1-Youran",
                Score_3 = "Score #3-Donghai") %>% 
  dplyr::filter(Score_1 == 3 | Score_3 == 3)  -> confirmed_metabolites_p2
# merge
confirmed_metabolites_p1 %>% 
  dplyr::mutate(Score_1 = as.character(Score_1), Score_3 = as.character(Score_3)) %>% 
  bind_rows(confirmed_metabolites_p2 %>% 
              dplyr::mutate(Score_1 = as.character(Score_1), Score_3 = as.character(Score_3))) %>% 
  unique() -> confirmed_metabolites

## 1.2 read metabolite information ---- 
fread(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
                    "/0_Metabolite_Signatures_for_mzMine_Both_individual_and_mixture_pollutants.csv")) %>% 
  dplyr::select(mz, time, Components, Mode, Metabolite_1:Metabolite_6) %>% 
  # dplyr::rename(Metabolite_1 = metabolite_1,
  #               Metabolite_2 = metabolite_2,
  #               Metabolite_3 = metabolite_3,
  #               Metabolite_4 = metabolite_4,
  #               Metabolite_5 = metabolite_5,
  #               Metabolite_6 = metabolite_6) %>%
  unique() -> m.name
m.name %>% as_tibble()

# extract subset that does not have metabolites information
confirmed_metabolites %>% 
  dplyr::filter(is.na(Metabolite_1)) -> tmp

confirmed_metabolites = m.name %>% 
  dplyr::filter(mz %in% confirmed_metabolites$mz & time %in% confirmed_metabolites$time & Components %in% confirmed_metabolites$Components & Mode %in% confirmed_metabolites$Mode)

# confirmed metabolite list to be used for pairwise mediation
confirmed_metabolites

# 2. pairwise mediation analysis ---- 
## 2.1 assign metabolites into corresponding scenarios (visits, exposures, outcomes, and detective modes) that being identified in MWAS ----
# Metabolites to Outcomes
fread(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
                    "/Candidate_mediators_MtoY_v1.csv")) %>% 
  dplyr::select(mz, time, Components, MWAS_grp, Phenotype, Visit, Mode) %>% 
rbind(
fread(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
                    "/Candidate_mediators_MtoY_v2.csv")) %>% 
  dplyr::select(mz, time, Components, MWAS_grp, Phenotype, Visit, Mode)  
) %>% 
rbind(
fread(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
                    "/Candidate_mediators_MtoY_v12.csv")) %>% 
  dplyr::select(mz, time, Components, MWAS_grp, Phenotype, Visit, Mode)  
) -> MtoY 
MtoY %>% 
  unique() %>% 
  left_join(confirmed_metabolites %>% 
              dplyr::select(mz, time, Components, Mode, Metabolite_1:Metabolite_6),
            by = c("mz", "time", "Components", "Mode")) %>% 
  dplyr::filter(!is.na(Metabolite_1)) -> MtoY_list
MtoY_list %>% 
  as_tibble()

# Exposures to Metabolites
fread(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
                    "/Candidate_mediators_XtoM_v1.csv")) %>% 
  dplyr::select(mz, time, Components, MWAS_grp, Exposure, Window, Visit, Mode) %>% 
rbind(
fread(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
                    "/Candidate_mediators_XtoM_v2.csv")) %>% 
  dplyr::select(mz, time, Components, MWAS_grp, Exposure, Window, Visit, Mode)  
) %>% 
rbind(
fread(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
                    "/Candidate_mediators_XtoM_v12.csv")) %>% 
  dplyr::select(mz, time, Components, MWAS_grp, Exposure, Window, Visit, Mode)  
) -> XtoM 

XtoM %>% 
  unique() %>% 
  left_join(confirmed_metabolites %>% 
              dplyr::select(mz, time, Components, Mode, Metabolite_1:Metabolite_6),
            by = c("mz", "time", "Components", "Mode")) %>% 
  dplyr::filter(!is.na(Metabolite_1)) -> XtoM_list
XtoM_list %>% 
  as_tibble()

## 2.2 export confirmed metabolites for further processing ----
# XtoM_list %>%
#   fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation", 
#                         "/0_Confirmed_metabolites_XtoM_rawp0.05.csv"))
# MtoY_list %>%
#   fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation", 
#                         "/0_Confirmed_metabolites_MtoY_rawp0.05.csv"))

## 2.3 Conduct Pairwise mediation analyses ----
load(str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome", 
                          "/!Data_for_DataAnalysis_4.rdata"))
ls()

# extract XtoM pairs in different mode, visit and window
XtoM_list %>% 
  dplyr::select(Components, Mode, Exposure, Window, Visit) %>% 
  unique() %>% 
full_join(
  MtoY_list %>% 
    dplyr::select(Components, Mode, Phenotype, Visit) %>% 
    unique(),
  by = c("Components", "Mode", "Visit"), 
  relationship = "many-to-many"
) %>% 
  dplyr::filter(!is.na(Exposure) & !is.na(Phenotype)) -> pairs

pairs$Exposure %>% table()

# 3 Run pairwise mediation analysis ---- 
## 3.1 individual pollutant and cross-sectional setting ---- 
pairs  %>% 
  dplyr::filter(Exposure != "mixture" & Visit != "v12") -> pair_1


## 3.1 Stratification analysis  ----
df_c18.1$insurrance  %>% table(useNA = "always") # no need to modify model as those in main analysis
df_c18.1$MarriedCohab_Not %>% table(useNA = "always") # no need to modify model as those in main analysis
df_c18.1$infant_sex %>% table(useNA = "always") # for infant sex, we need to exclude this as covariate from our model

i = 39
strat = "Insurrance" # other options include "MarriedStatus" "InfantSex"

### 3.1.1 individual pollutant
Pairwise_1 = function(i, strat){

  # assign data, this step is necessary because for SpPTB we will need to exclude obs with "missing" values, which means they were medically-indicated newborns
  if(pair_1$Mode[i] == "Positive" & pair_1$Visit[i] == "v1"){ 
    data = df_hilic.1[which(!is.na(df_hilic.1[[glue("{pair_1$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10)
  } else if(pair_1$Mode[i] == "Negative" & pair_1$Visit[i] == "v1"){
    data = df_c18.1[which(!is.na(df_c18.1[[glue("{pair_1$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10)
  } else if(pair_1$Mode[i] == "Positive" & pair_1$Visit[i] == "v2"){
    data = df_hilic.2[which(!is.na(df_hilic.2[[glue("{pair_1$Phenotype[i]}")]])),]  %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10)
  } else if(pair_1$Mode[i] == "Negative" & pair_1$Visit[i] == "v2"){
    data = df_c18.2[which(!is.na(df_c18.2[[glue("{pair_1$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10)
  }
  
  # code equations for pairwise mediation
  switch(strat, 
  "Insurrance" = {
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]}  + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]}  + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    },
  "MarriedStatus" = {
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]}  + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]}  + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  }, 
  "InfantSex" = {
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]}  + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]}  + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    } 
  )

  # split datasets into subdata according to strat
  if(strat == "Insurrance"){
    data.1 = data %>% dplyr::filter(insurrance == "Medicaid")
    data.2 = data %>% dplyr::filter(insurrance == "Private")
    strat.1 = "Medicaid"
    strat.2 = "Private"
  } else if(strat == "MarriedStatus"){
    data.1 = data %>% dplyr::filter(MarriedCohab_Not == 0) # married or cohabitated ?
    data.2 = data %>% dplyr::filter(MarriedCohab_Not == 1) # not married or cohabitated ?
    strat.1 = "Married or Cohabitated"
    strat.2 = "Not Married or Cohabitated"
  } else if(strat == "InfantSex"){
    data.1 = data %>% dplyr::filter(infant_sex == "Female") # female
    data.2 = data %>% dplyr::filter(infant_sex == "Male") # male
    strat.1 = "Female"
    strat.2 = "Male"
  }

  # fit mediation models for data.1 ----
  # fit mediation models: m fit
  fit1 = lm(as.formula(coding1), data = data.1)
  # fit mediation models: y fit
  if(pair_1$Phenotype[i] == "birthga"){
    fit2 = glm(as.formula(coding2), data = data.1, family = inverse.gaussian(link = "log")) # inverse gaussian model
  } else if(pair_1$Phenotype[i] != "birthga"){
    fit2 = glm(as.formula(coding2), data = data.1, family = binomial(link = "logit")) # logistic model
  }
  medi = NULL
  tryCatch(
    {
      medi = mediate(fit1, fit2, treat = glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}"), mediator = glue("{pair_1$Components[i]}"), sims = 5000)
    }, error=function(e){})  
  IQR = quantile(as.matrix(data.1[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.75) - quantile(as.matrix(data.1[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.25)
  if(is.null(medi)){
    tmp.1 <- tibble::as_tibble(dplyr::bind_cols(
      Strat_grp = str_c(strat, "_", strat.1),
      Exposure = pair_1$Exposure[i],
      Window = pair_1$Window[i],
      Mediator = pair_1$Components[i],
      Mode = pair_1$Mode[i],
      Outcome = pair_1$Phenotype[i],
      Visit = pair_1$Visit[i],
      NA,    NA,   NA,   NA,  # Total effect
      NA,    NA,   NA,   NA,# Indirect effect
      NA,    NA,   NA,   NA,# Direct effect
      NA,    NA,   NA,   NA # PropMediation
    ))
    colnames(tmp.1) <- c("Strat_grp", "Exposure", "Window", "Mediator", "Mode", "Outcome", "Visit",
                     "TE",  "TE.LCI",  "TE.UCI",  "TE.Pvalue",
                     "IDE", "IDE.LCI", "IDE.UCI", "IDE.Pvalue",
                     "DE",  "DE.LCI",  "DE.UCI",  "DE.Pvalue",
                     "PropMedi", "PropMedi.LCI", "PropMedi.UCI", "PropMedi.Pvalue")  
  } else{
    tmp.1 <- tibble::as_tibble(dplyr::bind_cols(
      Strat_grp = str_c(strat, "_", strat.1),
      Exposure = pair_1$Exposure[i],
      Window = pair_1$Window[i],
      Mediator = pair_1$Components[i],
      Mode = pair_1$Mode[i],
      Outcome = pair_1$Phenotype[i],
      Visit = pair_1$Visit[i],
      medi$tau.coef*IQR, medi$tau.ci[1]*IQR,   medi$tau.ci[2]*IQR,   medi$tau.p,  # Total effect
      medi$d.avg*IQR,    medi$d.avg.ci[1]*IQR, medi$d.avg.ci[2]*IQR, medi$d.avg.p,# Indirect effect
      medi$z.avg*IQR,    medi$z.avg.ci[1]*IQR, medi$z.avg.ci[2]*IQR, medi$z.avg.p,# Direct effect
      medi$n.avg*IQR,    medi$n.avg.ci[1]*IQR, medi$n.avg.ci[2]*IQR, medi$n.avg.p # PropMediation
    ))
    colnames(tmp.1) <- c("Strat_grp", "Exposure", "Window", "Mediator", "Mode", "Outcome", "Visit",
                     "TE",  "TE.LCI",  "TE.UCI",  "TE.Pvalue",
                     "IDE", "IDE.LCI", "IDE.UCI", "IDE.Pvalue",
                     "DE",  "DE.LCI",  "DE.UCI",  "DE.Pvalue",
                     "PropMedi", "PropMedi.LCI", "PropMedi.UCI", "PropMedi.Pvalue")
  }
  rm(fit1, fit2, medi)

  # fit mediation models for data.2 ----
  # fit mediation models: m fit
  fit1 = lm(as.formula(coding1), data = data.2)
  # fit mediation models: y fit
  if(pair_1$Phenotype[i] == "birthga"){
    fit2 = glm(as.formula(coding2), data = data.2, family = inverse.gaussian(link = "log")) # inverse gaussian model
  } else if(pair_1$Phenotype[i] != "birthga"){
    fit2 = glm(as.formula(coding2), data = data.2, family = binomial(link = "logit")) # logistic model
  }
  medi = NULL
  tryCatch(
    {
      medi = mediate(fit1, fit2, treat = glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}"), mediator = glue("{pair_1$Components[i]}"), sims = 5000)
    }, error=function(e){})
  IQR = quantile(as.matrix(data.2[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.75) - quantile(as.matrix(data.2[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.25)
  if(is.null(medi)){
    tmp.2 <- tibble::as_tibble(dplyr::bind_cols(
      Strat_grp = str_c(strat, "_", strat.2),
      Exposure = pair_1$Exposure[i],
      Window = pair_1$Window[i],
      Mediator = pair_1$Components[i],
      Mode = pair_1$Mode[i],
      Outcome = pair_1$Phenotype[i],
      Visit = pair_1$Visit[i],
      NA,    NA,   NA,   NA,  # Total effect
      NA,    NA,   NA,   NA,# Indirect effect
      NA,    NA,   NA,   NA,# Direct effect
      NA,    NA,   NA,   NA # PropMediation
    ))
    colnames(tmp.2) <- c("Strat_grp", "Exposure", "Window", "Mediator", "Mode", "Outcome", "Visit",
                     "TE",  "TE.LCI",  "TE.UCI",  "TE.Pvalue",
                     "IDE", "IDE.LCI", "IDE.UCI", "IDE.Pvalue",
                     "DE",  "DE.LCI",  "DE.UCI",  "DE.Pvalue",
                     "PropMedi", "PropMedi.LCI", "PropMedi.UCI", "PropMedi.Pvalue")  
  } else{
    tmp.2 <- tibble::as_tibble(dplyr::bind_cols(
      Strat_grp = str_c(strat, "_", strat.2),
      Exposure = pair_1$Exposure[i],
      Window = pair_1$Window[i],
      Mediator = pair_1$Components[i],
      Mode = pair_1$Mode[i],
      Outcome = pair_1$Phenotype[i],
      Visit = pair_1$Visit[i],
      medi$tau.coef*IQR, medi$tau.ci[1]*IQR,   medi$tau.ci[2]*IQR,   medi$tau.p,  # Total effect
      medi$d.avg*IQR,    medi$d.avg.ci[1]*IQR, medi$d.avg.ci[2]*IQR, medi$d.avg.p,# Indirect effect
      medi$z.avg*IQR,    medi$z.avg.ci[1]*IQR, medi$z.avg.ci[2]*IQR, medi$z.avg.p,# Direct effect
      medi$n.avg*IQR,    medi$n.avg.ci[1]*IQR, medi$n.avg.ci[2]*IQR, medi$n.avg.p # PropMediation
    ))
    colnames(tmp.2) <- c("Strat_grp", "Exposure", "Window", "Mediator", "Mode", "Outcome", "Visit",
                     "TE",  "TE.LCI",  "TE.UCI",  "TE.Pvalue",
                     "IDE", "IDE.LCI", "IDE.UCI", "IDE.Pvalue",
                     "DE",  "DE.LCI",  "DE.UCI",  "DE.Pvalue",
                     "PropMedi", "PropMedi.LCI", "PropMedi.UCI", "PropMedi.Pvalue")
  }
  rm(fit1, fit2, medi)

  tmp = rbind(tmp.1, tmp.2)

  return(tmp)
}

# strat = "Insurrance" # other options include "MarriedStatus" "InfantSex"

# 1. execute for insurrance
tictoc::tic()
res.insurance = purrr::map2_dfr(1:nrow(pair_1),
                                  rep("Insurrance", nrow(pair_1)),
                                  ~ Pairwise_1(.x, .y))
tictoc::toc()
res.insurance %>%
  fwrite(str_c(outpath, "/0_Appeal/2_Mediation",
              "/1_pairwise_mediation_strat_Insurrance.csv"))

# 2. execute for MarriedStatus
tictoc::tic()
res.MarriedStatus = purrr::map2_dfr(1:nrow(pair_1),
                                  rep("MarriedStatus", nrow(pair_1)),
                                  ~ Pairwise_1(.x, .y))
tictoc::toc()
res.MarriedStatus %>%
  fwrite(str_c(outpath, "/0_Appeal/2_Mediation",
              "/1_pairwise_mediation_strat_MarriedStatus.csv"))

# 3. execute for InfantSex
tictoc::tic()
res.InfantSex = purrr::map2_dfr(1:nrow(pair_1),
                                  rep("InfantSex", nrow(pair_1)),
                                  ~ Pairwise_1(.x, .y))
tictoc::toc()
res.InfantSex %>%
  fwrite(str_c(outpath, "/0_Appeal/2_Mediation",
              "/1_pairwise_mediation_strat_InfantSex.csv"))


