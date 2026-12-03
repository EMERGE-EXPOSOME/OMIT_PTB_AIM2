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
               "statmod", 
               "mediation")
# set work directory----------
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs")

# 2- load data -------------------------------
load(str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome", 
                          "/!Data_for_DataAnalysis_4.rdata"))
ls()
# import diet data
fread(str_c(inpath, "/Maternal Diet Data", 
                      "/Block-Bodnar FFQ Data with Assigned Diet Indices_all_June 2024.csv")) -> diet

# filter the participants occured in the demo table
diet %<>% 
  dplyr::filter(subjectid %in% unique(df_hilic.1$subjectid) & visit %in% c("1", "2"))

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
df_hilic.1 %<>% 
  left_join(diet %>% dplyr::filter(visit == "1"), by = "subjectid") %>% 
  dplyr::filter(!is.na(DT_CAFFN)) # n=208 for 1st visit
df_c18.1 %<>% 
  left_join(diet %>% dplyr::filter(visit == "1"), by = "subjectid") %>% 
  dplyr::filter(!is.na(DT_CAFFN)) # n=208 for 1st visit

df_hilic.2 %<>% 
  left_join(diet %>% dplyr::filter(visit == "2"), by = "subjectid") %>% 
  dplyr::filter(!is.na(DT_CAFFN)) # n=146 for 2st visit
df_c18.2 %<>% 
  left_join(diet %>% dplyr::filter(visit == "2"), by = "subjectid") %>% 
  dplyr::filter(!is.na(DT_CAFFN)) # n=146 for 2st visit


# 3- import confirmed metabolites for further processing ----
XtoM_list = fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation", 
                        "/0_Confirmed_metabolites_XtoM_rawp0.05.csv"))
MtoY_list = fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation", 
                        "/0_Confirmed_metabolites_MtoY_rawp0.05.csv"))

## 3.1 Conduct Pairwise mediation analyses ----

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

pairs %>% 
  dplyr::filter(Visit == "v2")  %>% 
  dplyr::select(Components, Mode) %>% 
  unique() # 4 in visit-1 and 8 in visit-2


# 3 Run pairwise mediation analysis ----
## 3.1 use smaller sample size (for comparison) ---- 
pairs  %>% 
  dplyr::filter(Exposure != "mixture" & Visit != "v12") -> pair_1

pair_1 %<>% 
  left_join(XtoM_list %>% 
              dplyr::select(Components, Mode, Metabolite_1) %>% 
              unique(), 
            by = c("Components", "Mode"))


Pairwise_1 = function(i){
  # assign data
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
  
  # pairwise mediation model
  coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  fit1 = lm(as.formula(coding1), data = data)
  coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  if(pair_1$Phenotype[i] == "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = inverse.gaussian(link = "log")) # inverse gaussian model
  } else if(pair_1$Phenotype[i] != "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = binomial(link = "logit")) # logistic model
  }
  summary(fit1)
  summary(fit2)

  medi = mediate(fit1, fit2, treat = glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}"), mediator = glue("{pair_1$Components[i]}"), sims = 5000)
  summary(medi)
  
  IQR = quantile(as.matrix(data[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.75) - quantile(as.matrix(data[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.25)

  tmp <- tibble::as_tibble(dplyr::bind_cols(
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
  colnames(tmp) <- c("Exposure","Window", "Mediator", "Mode", "Outcome", "Visit",
                     "TE",  "TE.LCI",  "TE.UCI",  "TE.Pvalue",
                     "IDE", "IDE.LCI", "IDE.UCI", "IDE.Pvalue",
                     "DE",  "DE.LCI",  "DE.UCI",  "DE.Pvalue",
                     "PropMedi", "PropMedi.LCI", "PropMedi.UCI", "PropMedi.Pvalue")
  return(tmp)
}

# execute
tictoc::tic()
res.medi.1 = purrr::map_dfr(1:nrow(pair_1), ~ Pairwise_1(.x))
tictoc::toc() # ~40 min
# export
res.medi.1 %>%
  dplyr::mutate(P_fdr_IDE = p.adjust(IDE.Pvalue, method = "BH")) %>% 
  left_join(pair_1 %>% 
              dplyr::select(Components, Mode, Metabolite_1) %>% 
              dplyr::rename(Mediator = "Components") %>% 
              unique(),
            by = c("Mediator", "Mode")) %>% 
  fwrite(str_c(outpath, "/0_Appeal",
              "/1_Pairwise_mediation_results_null.csv"))


## 3.2 Add diet info into models ---- 
Pairwise_2 = function(i, cov){
  # assign data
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
  
  # pairwise mediation model
  coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + {cov} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  fit1 = lm(as.formula(coding1), data = data)
  coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + {cov} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  if(pair_1$Phenotype[i] == "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = inverse.gaussian(link = "log")) # inverse gaussian model
  } else if(pair_1$Phenotype[i] != "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = binomial(link = "logit")) # logistic model
  }
  summary(fit1)
  summary(fit2)

  medi = mediate(fit1, fit2, treat = glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}"), mediator = glue("{pair_1$Components[i]}"), sims = 5000)
  summary(medi)
  
  IQR = quantile(as.matrix(data[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.75) - quantile(as.matrix(data[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.25)

  tmp <- tibble::as_tibble(dplyr::bind_cols(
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
  colnames(tmp) <- c("Exposure","Window", "Mediator", "Mode", "Outcome", "Visit",
                     "TE",  "TE.LCI",  "TE.UCI",  "TE.Pvalue",
                     "IDE", "IDE.LCI", "IDE.UCI", "IDE.Pvalue",
                     "DE",  "DE.LCI",  "DE.UCI",  "DE.Pvalue",
                     "PropMedi", "PropMedi.LCI", "PropMedi.UCI", "PropMedi.Pvalue")
  return(tmp)
}



# execute for DT_CAFFN
tictoc::tic()
res.medi.1 = purrr::map2_dfr(1:nrow(pair_1), 
                            rep("DT_CAFFN", nrow(pair_1)),
                            ~ Pairwise_2(.x, .y))
tictoc::toc() # ~40 min
# export
res.medi.1 %>%
  dplyr::mutate(P_fdr_IDE = p.adjust(IDE.Pvalue, method = "BH")) %>% 
  left_join(pair_1 %>% 
              dplyr::select(Components, Mode, Metabolite_1) %>% 
              dplyr::rename(Mediator = "Components") %>% 
              unique(),
            by = c("Mediator", "Mode")) %>%
  fwrite(str_c(outpath, "/0_Appeal",
              "/1_Pairwise_mediation_results_add_[DT_CAFFN].csv"))


# execute for DII_ALL
tictoc::tic()
res.medi.2 = purrr::map2_dfr(1:nrow(pair_1), 
                            rep("DII_ALL", nrow(pair_1)),
                            ~ Pairwise_2(.x, .y))
tictoc::toc() # ~40 min
# export
res.medi.2 %>%
  dplyr::mutate(P_fdr_IDE = p.adjust(IDE.Pvalue, method = "BH")) %>% 
  left_join(pair_1 %>% 
              dplyr::select(Components, Mode, Metabolite_1) %>% 
              dplyr::rename(Mediator = "Components") %>% 
              unique(),
            by = c("Mediator", "Mode")) %>% 
  fwrite(str_c(outpath, "/0_Appeal",
              "/1_Pairwise_mediation_results_add_[DII_ALL].csv"))



## 3.3 Add diet info, and remove unnecessary covariates from models ---- 

Pairwise_3 = function(i, cov){
  # assign data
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
  
  # pairwise mediation model
  coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + {cov} +  infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  fit1 = lm(as.formula(coding1), data = data)
  coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + {cov} +  infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  if(pair_1$Phenotype[i] == "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = inverse.gaussian(link = "log")) # inverse gaussian model
  } else if(pair_1$Phenotype[i] != "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = binomial(link = "logit")) # logistic model
  }
  summary(fit1)
  summary(fit2)

  medi = mediate(fit1, fit2, treat = glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}"), mediator = glue("{pair_1$Components[i]}"), sims = 5000)
  summary(medi)
  
  IQR = quantile(as.matrix(data[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.75) - quantile(as.matrix(data[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]]),0.25)

  tmp <- tibble::as_tibble(dplyr::bind_cols(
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
  colnames(tmp) <- c("Exposure","Window", "Mediator", "Mode", "Outcome", "Visit",
                     "TE",  "TE.LCI",  "TE.UCI",  "TE.Pvalue",
                     "IDE", "IDE.LCI", "IDE.UCI", "IDE.Pvalue",
                     "DE",  "DE.LCI",  "DE.UCI",  "DE.Pvalue",
                     "PropMedi", "PropMedi.LCI", "PropMedi.UCI", "PropMedi.Pvalue")
  return(tmp)
}

# execute for DT_CAFFN
tictoc::tic()
res.medi.1 = purrr::map2_dfr(1:nrow(pair_1), 
                            rep("DT_CAFFN", nrow(pair_1)),
                            ~ Pairwise_3(.x, .y))
tictoc::toc() # ~40 min
# export
res.medi.1 %>%
  dplyr::mutate(P_fdr_IDE = p.adjust(IDE.Pvalue, method = "BH")) %>% 
  left_join(pair_1 %>% 
              dplyr::select(Components, Mode, Metabolite_1) %>% 
              dplyr::rename(Mediator = "Components") %>% 
              unique(),
            by = c("Mediator", "Mode")) %>% 
  fwrite(str_c(outpath, "/0_Appeal",
              "/1_Pairwise_mediation_results_add_[DT_CAFFN]_rm_ga.csv"))

# execute for DII_ALL
tictoc::tic()
res.medi.2 = purrr::map2_dfr(1:nrow(pair_1), 
                            rep("DII_ALL", nrow(pair_1)),
                            ~ Pairwise_3(.x, .y))
tictoc::toc() # ~40 min
# export
res.medi.2 %>%
  dplyr::mutate(P_fdr_IDE = p.adjust(IDE.Pvalue, method = "BH")) %>% 
  left_join(pair_1 %>% 
              dplyr::select(Components, Mode, Metabolite_1) %>% 
              dplyr::rename(Mediator = "Components") %>% 
              unique(),
            by = c("Mediator", "Mode")) %>% 
  fwrite(str_c(outpath, "/0_Appeal",
              "/1_Pairwise_mediation_results_add_[DII_ALL]_rm_ga.csv"))


#######################################################################################

# 4-Visualize results with various strategies --------------------------------
# 4.1 read data ------
# main analysis results
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation",
            "/1_Pairwise_mediation_results_p1_individual_pollutant_and_cross_sectional_setting.csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> main
# s1: only included those have diet data (smaller sample size), but diet data were not used in the analyses
fread(str_c(outpath, "/0_Appeal/1_Diet",
            "/1_Pairwise_mediation_results_null.csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s1
# s2: add DT_CAFFN (raw caffeine intake, based on FFQ data)
fread(str_c(outpath, "/0_Appeal/1_Diet",
            "/1_Pairwise_mediation_results_add_[DT_CAFFN].csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s2
# s3: add DII_ALL, which indicates overall inflammatory diet index of individuals, including caffeine consumption 
fread(str_c(outpath, "/0_Appeal/1_Diet",
            "/1_Pairwise_mediation_results_add_[DII_ALL].csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s3
# s4: add DT_CAFFN, and remove [gestational age of sample collection]
fread(str_c(outpath, "/0_Appeal/1_Diet",
            "/1_Pairwise_mediation_results_add_[DT_CAFFN]_rm_ga.csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s4
# s5: add DII_ALL, and remove [gestational age of sample collection]
fread(str_c(outpath, "/0_Appeal/1_Diet",
            "/1_Pairwise_mediation_results_add_[DII_ALL]_rm_ga.csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s5

# 4.2 read metabolites information ----
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation", 
      "/0_Confirmed_metabolites_XtoM_rawp0.05.csv")) %>%
  dplyr::select(Components, Mode, Metabolite_1) %>% unique() %>% 
  dplyr::rename(Mediator = "Components") -> metabolites
#integrate metabolite information into results
main %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "main", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>% 
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  dplyr::mutate(P_fdr = p.adjust(IDE.Pvalue, method = "BH"))
s1 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s1", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  dplyr::mutate(P_fdr = p.adjust(IDE.Pvalue, method = "BH"))
s2 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s2", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  dplyr::mutate(P_fdr = p.adjust(IDE.Pvalue, method = "BH"))
s3 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s3", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  dplyr::mutate(P_fdr = p.adjust(IDE.Pvalue, method = "BH"))
s4 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s4", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  dplyr::mutate(P_fdr = p.adjust(IDE.Pvalue, method = "BH"))
s5 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s5", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  dplyr::mutate(P_fdr = p.adjust(IDE.Pvalue, method = "BH"))

# 4.3 combine results ----
fig.sensi <- rbind(main, s1, s2, s3, s4, s5) %>%
  dplyr::mutate(sig = ifelse(IDE.Pvalue < 0.05, 1, 0)) # set p-value < 0.05 as significant
fig.sensi$Pair %>% unique() %>% as.matrix() %>% as.vector() -> pair.levels

library(patchwork)
library(RColorBrewer)

fig.sensi %<>% 
  dplyr::mutate(Group = factor(Group, levels = c("main", "s1", "s2", "s3", "s4", "s5")), 
                Pair = factor(Pair, levels = pair.levels), 
                Visit = factor(Visit, levels = c("v1", "v2")), 
                Exposure = factor(Exposure, levels = c("CO", "NOx", "PM25")), 
                Metabolite = factor(Metabolite, levels = fig.sensi$Metabolite %>% unique()), 
                Outcome = factor(Outcome, levels = fig.sensi$Outcome %>% unique()))
                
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
ggsave(str_c(outpath, "/0_Appeal/Attempts(visit-1)", ".png"), 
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
ggsave(str_c(outpath, "/0_Appeal/1_Diet/Forest_plot(visit-1)", ".png"), 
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
ggsave(str_c(outpath, "/0_Appeal/1_Diet/Attempts(visit-2)", ".png"), 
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
ggsave(str_c(outpath, "/0_Appeal/1_Diet/Forest_plot(visit-2)", ".png"), 
       height = 15, width = 10, dpi = 600)
