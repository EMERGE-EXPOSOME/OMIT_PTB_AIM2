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
# create directory
if(!file.exists(str_c(outpath,"/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis"))){
  dir.create(str_c(outpath,"/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis"))
}

# 1. read and clean confirmed metabolites list-----------------------------
## 1.1 read confirmed metabolites list
readxl::read_xlsx(str_c(outpath,"/@_mzMine", 
                        "/Part_1_Metabolite_Signatures_for_mzMine_new.xlsx")) %>% # metabolites in individual TRAP
  dplyr::select(mz, time, Components, Mode, Metabolite_1:Metabolite_6, all_of(c("Score #1-Youran", "Score #3-Donghai"))) %>% 
  dplyr::rename(Score_1 = "Score #1-Youran",
                Score_3 = "Score #3-Donghai") %>% 
  dplyr::filter(Score_1 == 3 | Score_3 == 3)  -> confirmed_metabolites_p1
readxl::read_xlsx(str_c(outpath,"/@_mzMine", 
                        "/Part_2_Metabolite_Signatures_for_mzMine_update_mixture.xlsx")) %>% # extra metabolites in TRAP mixture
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
)  -> MtoY 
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

## 3.2 generate season variable  ----
df_c18.1  %<>% 
  dplyr::mutate(season = case_when(month(datevisit1) %in% c(12, 1, 2) ~ "winter", 
                                   month(datevisit1) %in% c( 3, 4, 5) ~ "spring", 
                                   month(datevisit1) %in% c( 6, 7, 8) ~ "summer", 
                                   month(datevisit1) %in% c( 9,10,11) ~ "autumn", 
                                   TRUE ~ NA)  %>% as.factor())
df_hilic.1  %<>%  
  dplyr::mutate(season = case_when(month(datevisit1) %in% c(12, 1, 2) ~ "winter", 
                                   month(datevisit1) %in% c( 3, 4, 5) ~ "spring", 
                                   month(datevisit1) %in% c( 6, 7, 8) ~ "summer", 
                                   month(datevisit1) %in% c( 9,10,11) ~ "autumn", 
                                   TRUE ~ NA) %>% as.factor())
df_c18.2  %<>% 
  dplyr::mutate(season = case_when(month(datevisit2) %in% c(12, 1, 2) ~ "winter", 
                                   month(datevisit2) %in% c( 3, 4, 5) ~ "spring", 
                                   month(datevisit2) %in% c( 6, 7, 8) ~ "summer", 
                                   month(datevisit2) %in% c( 9,10,11) ~ "autumn", 
                                   TRUE ~ NA)  %>% as.factor())
df_hilic.2  %<>%  
  dplyr::mutate(season = case_when(month(datevisit2) %in% c(12, 1, 2) ~ "winter", 
                                   month(datevisit2) %in% c( 3, 4, 5) ~ "spring", 
                                   month(datevisit2) %in% c( 6, 7, 8) ~ "summer", 
                                   month(datevisit2) %in% c( 9,10,11) ~ "autumn", 
                                   TRUE ~ NA) %>% as.factor())

## 3.3 Run pairwise mediation analysis ----
i = 1
cov = "season" # other options include "parity" "fullDAG" "all" "miniDAG"
Pairwise_1 = function(i, cov){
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
  switch(cov, 
  "season" = {
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + season + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + season + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  },
  "parity" = {
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  }, 
  "fullDAG" = {
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    },
  "all" = {
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + season + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + season + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  },
  "miniDAG" = {
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + age_enrollment + FirstPrenatalBMI + TAM_comb")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + age_enrollment + FirstPrenatalBMI + TAM_comb")
  } 
  )

  # fit mediation models: m fit
  fit1 = lm(as.formula(coding1), data = data)
  # fit mediation models: y fit
  if(pair_1$Phenotype[i] == "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = inverse.gaussian(link = "log")) # inverse gaussian model
  } else if(pair_1$Phenotype[i] != "birthga"){
    fit2 = glm(as.formula(coding2), data = data, family = binomial(link = "logit")) # logistic model
  }

  # summary(fit1)
  # summary(fit2)

  medi = mediate(fit1, fit2, treat = glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}"), mediator = glue("{pair_1$Components[i]}"), sims = 5000)
  # summary(medi)
  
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

# 1. execute for season
tictoc::tic()
res.medi.season = purrr::map2_dfr(1:nrow(pair_1),
                                  rep("season", nrow(pair_1)),
                                  ~ Pairwise_1(.x, .y))
tictoc::toc() # ~40 min
res.medi.season %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_season_p1_individual_pollutant.csv"))

# 2. execute for parity
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(pair_1),
                                  rep("parity", nrow(pair_1)),
                                  ~ Pairwise_1(.x, .y))
tictoc::toc() # ~40 min
res.medi %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_parity_p1_individual_pollutant.csv"))


# 3. execute for fullDAG
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(pair_1),
                                  rep("fullDAG", nrow(pair_1)),
                                  ~ Pairwise_1(.x, .y))
tictoc::toc()
res.medi %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_fullDAG_p1_individual_pollutant.csv"))

# 4. execute for all
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(pair_1),
                                  rep("all", nrow(pair_1)),
                                  ~ Pairwise_1(.x, .y))
tictoc::toc()
res.medi %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_all_p1_individual_pollutant.csv"))

# 5. execute for miniDAG
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(pair_1),
                                  rep("miniDAG", nrow(pair_1)),
                                  ~ Pairwise_1(.x, .y))
tictoc::toc()
res.medi %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_miniDAG_p1_individual_pollutant.csv"))


## 3.2 mixture pollutants and cross-sectional setting ----
### since there is no built-in function for mediation analysis where environmental mixture as exposures ###
### here we conducted bootstrap procedure to estimate ###
pairs  %>% 
  dplyr::filter(Exposure == "mixture" & Visit != "v12") -> pair_2

pair_2

Pairwise_2 = function(i, cov){
  # assign data
  if(pair_2$Mode[i] == "Positive" & pair_2$Visit[i] == "v1"){
    data = df_hilic.1[which(!is.na(df_hilic.1[[glue("{pair_2$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10)
  } else if(pair_2$Mode[i] == "Negative" & pair_2$Visit[i] == "v1"){
    data = df_c18.1[which(!is.na(df_c18.1[[glue("{pair_2$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10)
  } else if(pair_2$Mode[i] == "Positive" & pair_2$Visit[i] == "v2"){
    data = df_hilic.2[which(!is.na(df_hilic.2[[glue("{pair_2$Phenotype[i]}")]])),]  %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10)
  } else if(pair_2$Mode[i] == "Negative" & pair_2$Visit[i] == "v2"){
    data = df_c18.2[which(!is.na(df_c18.2[[glue("{pair_2$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10)
  }

  switch(cov, 
  "season" = {
    coding1 = glue("{pair_2$Components[i]} ~ PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + season + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_2$Phenotype[i]} ~ {pair_2$Components[i]} + PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + season + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  },
  "parity" = {
    coding1 = glue("{pair_2$Components[i]} ~ PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_2$Phenotype[i]} ~ {pair_2$Components[i]} + PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  }, 
  "fullDAG" = {
    coding1 = glue("{pair_2$Components[i]} ~ PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_2$Phenotype[i]} ~ {pair_2$Components[i]} + PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    },
  "all" = {
    coding1 = glue("{pair_2$Components[i]} ~ PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + season + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_2$Phenotype[i]} ~ {pair_2$Components[i]} + PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + season + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  },
  "miniDAG" = {
    coding1 = glue("{pair_2$Components[i]} ~ PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + age_enrollment + FirstPrenatalBMI + TAM_comb")
    coding2 = glue("{pair_2$Phenotype[i]} ~ {pair_2$Components[i]} + PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + age_enrollment + FirstPrenatalBMI + TAM_comb")
  } 
  )

  Ex_abc = function(data, j){

    df = data[j, ] # allow bootstrap samples
    df$c_htn = as.numeric(df$c_htn)
    df$gh = as.numeric(df$gh)
    fit1 <- qgcomp.glm.noboot(
      as.formula(coding1),
      expnms = c(glue("PM25_avg_{pair_2$Window[i]}"), glue("CO_avg_{pair_2$Window[i]}"), glue("NOx_avg_{pair_2$Window[i]}")),
      data = df,
      family = gaussian(),  # linear model
      q = 4  # Quartiles for exposure quantiles
    )
    b = fit1$psi # coefficient: X to M

    if(pair_2$Phenotype[i] == "birthga"){
      fit2 <- qgcomp.glm.noboot(
        as.formula(coding2),
        expnms = c(glue("PM25_avg_{pair_2$Window[i]}"), glue("CO_avg_{pair_2$Window[i]}"), glue("NOx_avg_{pair_2$Window[i]}")),
        data = df,
        family = inverse.gaussian(),  # inverse gaussian model
        q = 4  # Quartiles for exposure quantiles
      )
    } else if(pair_2$Phenotype[i] != "birthga"){
      fit2 <- qgcomp.glm.noboot(
        as.formula(coding2),
        expnms = c(glue("PM25_avg_{pair_2$Window[i]}"), glue("CO_avg_{pair_2$Window[i]}"), glue("NOx_avg_{pair_2$Window[i]}")),
        data = df,
        family = binomial(),  # binary model
        q = 4  # Quartiles for exposure quantiles
      )
    }    
    a = fit2$psi # coefficient: X to Y
    c = fit2$fit$coefficients[[glue("{pair_2$Components[i]}")]] # coefficient: M to Y
    return(c(a,b,c))
  }

  # bootstrapping
  set.seed(1)
  b3 = boot::boot(data = data, statistic = Ex_abc, R = 5000) # at least 1000 iteration, since too few iters will lead to failure calculating ci and unstable results
  
  # plot(b3, index = 1) # visualize for a
  # plot(b3, index = 2) # visualize for b
  # plot(b3, index = 3) # visualize for c

  # b3$t[, 1] # bootstraps for a
  # b3$t[, 2] # bootstraps for b
  # b3$t[, 3] # bootstraps for c

  # b3$t0[1] # a
  # b3$t0[2] # b
  # b3$t0[3] # c

  # t0
  b3$t0[1] # DE: a
  b3$t0[2] = b3$t0[2] * b3$t0[3] # IDE: b*c
  b3$t0[3] = b3$t0[1] + b3$t0[2] # TE: a + b*c
  b3$t0[4] = b3$t0[2]/b3$t0[3] # PropMedi: b/a
  # t
  b3$t[, 1] # DE: a
  b3$t[, 2] = b3$t[, 2] * b3$t[, 3] # IDE: b*c
  b3$t[, 3] = b3$t[, 1] + b3$t[, 2] # TE: a + b*c
  b3$t = cbind(b3$t, b3$t[,1])
  b3$t[, 4] = (b3$t[, 2]/b3$t[, 3]) # PropMedi: b/a

  # direct effect: a
  DE.coef = b3$t0[1]
  DE.ci = boot::boot.ci(b3, type = "norm", index = 1)$norm[2:3]
  DE.p = mean(abs(b3$t[,1] - mean(b3$t[,1])) > abs(b3$t0[1])) # p values for a

  # indirect effect coef: b*c 
  IDE.coef = b3$t0[2]
  IDE.ci = boot::boot.ci(b3, type = "norm", index = 2)$norm[2:3]
  IDE.p = mean(abs(b3$t[,2] - mean(b3$t[,2])) > abs(b3$t0[2])) # p values for b*c

  # total effect coef: a + b*c
  TE.coef = b3$t0[3]
  TE.ci = boot::boot.ci(b3, type = "norm", index = 3)$norm[2:3]
  TE.p = mean(abs(b3$t[,3] - mean(b3$t[,3])) > abs(b3$t0[3])) # p values for a+bc

  # IDE.coef/TE.coef
  Prop = b3$t0[4]
  Prop.ci = boot::boot.ci(b3, type = "norm", index = 4)$norm[2:3]
  Prop.p = mean(abs(b3$t[,4] - mean(b3$t[,4])) > abs(b3$t0[4])) # p values for a+bc

  tmp = tibble::as_tibble(
    dplyr::bind_cols(
      Exposure = pair_2$Exposure[i],
      Window = pair_2$Window[i],
      Mediator = pair_2$Components[i],
      Mode = pair_2$Mode[i],
      Outcome = pair_2$Phenotype[i],
      Visit = pair_2$Visit[i],
      TE = TE.coef, TE.LCI = TE.ci[1], TE.UCI = TE.ci[2], TE.Pvalue = TE.p, # Total effect
      IDE = IDE.coef, IDE.LCI = IDE.ci[1], IDE.UCI = IDE.ci[2], IDE.Pvalue = IDE.p, # Indirect effect
      DE = DE.coef, DE.LCI = DE.ci[1], DE.UCI = DE.ci[2], DE.Pvalue = DE.p, # Direct effect
      PropMedi = Prop, PropMedi.LCI = Prop.ci[1], PropMedi.UCI = Prop.ci[2], PropMedi.Pvalue = Prop.p # PropMediation
    )
  )

  return(tmp)   
}

# 1. execute for season
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(pair_2),
                           rep("season", nrow(pair_2)),
                           ~ Pairwise_2(.x, .y))
tictoc::toc()
# export
res.medi %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_season_p2_mixture_pollutant.csv"))

# 2. execute for parity
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(pair_2),
                           rep("parity", nrow(pair_2)),
                           ~ Pairwise_2(.x, .y))
tictoc::toc()
# export
res.medi %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_parity_p2_mixture_pollutant.csv"))

# 3. execute for fullDAG
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(pair_2),
                           rep("fullDAG", nrow(pair_2)),
                           ~ Pairwise_2(.x, .y))
tictoc::toc()
# export
res.medi %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_fullDAG_p2_mixture_pollutant.csv"))

# 4. execute for all
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(pair_2),
                           rep("all", nrow(pair_2)),
                           ~ Pairwise_2(.x, .y))
tictoc::toc()
# export
res.medi %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_all_p2_mixture_pollutant.csv")) 

# 5. execute for miniDAG
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(pair_2),
                           rep("miniDAG", nrow(pair_2)),
                           ~ Pairwise_2(.x, .y))
tictoc::toc()
# export
res.medi %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_miniDAG_p2_mixture_pollutant.csv")) 


## 3.3 Stratification analysis  ----
df_c18.1$insurrance  %>% table(useNA = "always") # no need to modify model as those in main analysis
df_c18.1$MarriedCohab_Not %>% table(useNA = "always") # no need to modify model as those in main analysis
df_c18.1$infant_sex %>% table(useNA = "always") # for infant sex, we need to exclude this as covariate from our model

i = 39
strat = "Insurrance" # other options include "MarriedStatus" "InfantSex"

### 3.3.1 individual pollutant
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
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    },
  "MarriedStatus" = {
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  }, 
  "InfantSex" = {
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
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
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_Stratification_analyses_Insurance_p1_individual_pollutant.csv"))

# 2. execute for MarriedStatus
tictoc::tic()
res.MarriedStatus = purrr::map2_dfr(1:nrow(pair_1),
                                  rep("MarriedStatus", nrow(pair_1)),
                                  ~ Pairwise_1(.x, .y))
tictoc::toc()
res.MarriedStatus %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_Stratification_analyses_MarriedStatus_p1_individual_pollutant.csv"))

# 3. execute for InfantSex
tictoc::tic()
res.InfantSex = purrr::map2_dfr(1:nrow(pair_1),
                                  rep("InfantSex", nrow(pair_1)),
                                  ~ Pairwise_1(.x, .y))
tictoc::toc()
res.InfantSex %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_Stratification_analyses_InfantSex_p1_individual_pollutant.csv"))


### 3.3.4 mixture pollutant
i = 1
strat = "Insurrance" # other options include "MarriedStatus" "InfantSex"

Pairwise_2 = function(i, strat){
  # assign data
  if(pair_2$Mode[i] == "Positive" & pair_2$Visit[i] == "v1"){
    data = df_hilic.1[which(!is.na(df_hilic.1[[glue("{pair_2$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10)
  } else if(pair_2$Mode[i] == "Negative" & pair_2$Visit[i] == "v1"){
    data = df_c18.1[which(!is.na(df_c18.1[[glue("{pair_2$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10)
  } else if(pair_2$Mode[i] == "Positive" & pair_2$Visit[i] == "v2"){
    data = df_hilic.2[which(!is.na(df_hilic.2[[glue("{pair_2$Phenotype[i]}")]])),]  %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10)
  } else if(pair_2$Mode[i] == "Negative" & pair_2$Visit[i] == "v2"){
    data = df_c18.2[which(!is.na(df_c18.2[[glue("{pair_2$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10)
  }

  # code equations for pairwise mediation
  switch(strat, 
  "Insurrance" = {
    coding1 = glue("{pair_2$Components[i]} ~ PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_2$Phenotype[i]} ~ {pair_2$Components[i]} + PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    },
  "MarriedStatus" = {
    coding1 = glue("{pair_2$Components[i]} ~ PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_2$Phenotype[i]} ~ {pair_2$Components[i]} + PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  }, 
  "InfantSex" = {
    coding1 = glue("{pair_2$Components[i]} ~ PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_2$Phenotype[i]} ~ {pair_2$Components[i]} + PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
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

  Ex_abc = function(data, j){

    df = data[j, ] # allow bootstrap samples
    
    # XtoM
    fit1 <- qgcomp.glm.noboot(
      as.formula(coding1),
      expnms = c(glue("PM25_avg_{pair_2$Window[i]}"), glue("CO_avg_{pair_2$Window[i]}"), glue("NOx_avg_{pair_2$Window[i]}")),
      data = df,
      family = gaussian(),  # linear model
      q = 4  # Quartiles for exposure quantiles
    )
    b = fit1$psi # coefficient: X to M

    if(pair_2$Phenotype[i] == "birthga"){
      fit2 <- qgcomp.glm.noboot(
        as.formula(coding2),
        expnms = c(glue("PM25_avg_{pair_2$Window[i]}"), glue("CO_avg_{pair_2$Window[i]}"), glue("NOx_avg_{pair_2$Window[i]}")),
        data = df,
        family = inverse.gaussian(),  # inverse gaussian model
        q = 4  # Quartiles for exposure quantiles
      )
    } else if(pair_2$Phenotype[i] != "birthga"){
      fit2 <- qgcomp.glm.noboot(
        as.formula(coding2),
        expnms = c(glue("PM25_avg_{pair_2$Window[i]}"), glue("CO_avg_{pair_2$Window[i]}"), glue("NOx_avg_{pair_2$Window[i]}")),
        data = df,
        family = binomial(),  # binary model
        q = 4  # Quartiles for exposure quantiles
      )
    }    
    a = fit2$psi # coefficient: X to Y
    c = fit2$fit$coefficients[[glue("{pair_2$Components[i]}")]] # coefficient: M to Y
    return(c(a,b,c))
  }

  # bootstrapping
  set.seed(1)
  # for stratification level-1 ----
  b3.1 = NULL
  tryCatch(
    {
    b3.1 = boot::boot(data = data.1, statistic = Ex_abc, R = 5000) # at least 1000 iteration, since too few iters will lead to failure calculating ci and unstable results
    }, error = function(e){})
  if(is.null(b3.1)){
    tmp.1 = tibble::as_tibble(
      dplyr::bind_cols(
        Strat_grp = str_c(strat, "_", strat.1), 
        Exposure = pair_2$Exposure[i],
        Window = pair_2$Window[i],
        Mediator = pair_2$Components[i],
        Mode = pair_2$Mode[i],
        Outcome = pair_2$Phenotype[i],
        Visit = pair_2$Visit[i],
        TE = NA, TE.LCI = NA, TE.UCI = NA, TE.Pvalue = NA, # Total effect
        IDE = NA, IDE.LCI = NA, IDE.UCI = NA, IDE.Pvalue = NA, # Indirect effect
        DE = NA, DE.LCI = NA, DE.UCI = NA, DE.Pvalue = NA, # Direct effect
        PropMedi = NA, PropMedi.LCI = NA, PropMedi.UCI = NA, PropMedi.Pvalue = NA # PropMediation
      )
    )
  } else {
     # t0
  b3.1$t0[1] # DE: a
  b3.1$t0[2] = b3.1$t0[2] * b3.1$t0[3] # IDE: b*c
  b3.1$t0[3] = b3.1$t0[1] + b3.1$t0[2] # TE: a + b*c
  b3.1$t0[4] = b3.1$t0[2]/b3.1$t0[3] # PropMedi: b/a
  # t
  b3.1$t[, 1] # DE: a
  b3.1$t[, 2] = b3.1$t[, 2] * b3.1$t[, 3] # IDE: b*c
  b3.1$t[, 3] = b3.1$t[, 1] + b3.1$t[, 2] # TE: a + b*c
  b3.1$t = cbind(b3.1$t, b3.1$t[,1])
  b3.1$t[, 4] = (b3.1$t[, 2]/b3.1$t[, 3]) # PropMedi: b/a

  # direct effect: a
  DE.coef = b3.1$t0[1]
  DE.ci = boot::boot.ci(b3.1, type = "norm", index = 1)$norm[2:3]
  DE.p = mean(abs(b3.1$t[,1] - mean(b3.1$t[,1])) > abs(b3.1$t0[1])) # p values for a

  # indirect effect coef: b*c 
  IDE.coef = b3.1$t0[2]
  IDE.ci = boot::boot.ci(b3.1, type = "norm", index = 2)$norm[2:3]
  IDE.p = mean(abs(b3.1$t[,2] - mean(b3.1$t[,2])) > abs(b3.1$t0[2])) # p values for b*c

  # total effect coef: a + b*c
  TE.coef = b3.1$t0[3]
  TE.ci = boot::boot.ci(b3.1, type = "norm", index = 3)$norm[2:3]
  TE.p = mean(abs(b3.1$t[,3] - mean(b3.1$t[,3])) > abs(b3.1$t0[3])) # p values for a+bc

  # IDE.coef/TE.coef
  Prop = b3.1$t0[4]
  Prop.ci = boot::boot.ci(b3.1, type = "norm", index = 4)$norm[2:3]
  Prop.p = mean(abs(b3.1$t[,4] - mean(b3.1$t[,4])) > abs(b3.1$t0[4])) # p values for a+bc

  tmp.1 = tibble::as_tibble(
    dplyr::bind_cols(
      Strat_grp = str_c(strat, "_", strat.1), 
      Exposure = pair_2$Exposure[i],
      Window = pair_2$Window[i],
      Mediator = pair_2$Components[i],
      Mode = pair_2$Mode[i],
      Outcome = pair_2$Phenotype[i],
      Visit = pair_2$Visit[i],
      TE = TE.coef, TE.LCI = TE.ci[1], TE.UCI = TE.ci[2], TE.Pvalue = TE.p, # Total effect
      IDE = IDE.coef, IDE.LCI = IDE.ci[1], IDE.UCI = IDE.ci[2], IDE.Pvalue = IDE.p, # Indirect effect
      DE = DE.coef, DE.LCI = DE.ci[1], DE.UCI = DE.ci[2], DE.Pvalue = DE.p, # Direct effect
      PropMedi = Prop, PropMedi.LCI = Prop.ci[1], PropMedi.UCI = Prop.ci[2], PropMedi.Pvalue = Prop.p # PropMediation
    ))
  }
  
  # for stratification level-2 ----
  b3.2 = NULL
  tryCatch(
    {
    b3.2 = boot::boot(data = data.2, statistic = Ex_abc, R = 5000) # at least 1000 iteration, since too few iters will lead to failure calculating ci and unstable results
    }
    , error = function(e){}
  )
  if(is.null(b3.2)){
    tmp.2 = tibble::as_tibble(
      dplyr::bind_cols(
        Strat_grp = str_c(strat, "_", strat.2), 
        Exposure = pair_2$Exposure[i],
        Window = pair_2$Window[i],
        Mediator = pair_2$Components[i],
        Mode = pair_2$Mode[i],
        Outcome = pair_2$Phenotype[i],
        Visit = pair_2$Visit[i],
        TE = NA, TE.LCI = NA, TE.UCI = NA, TE.Pvalue = NA, # Total effect
        IDE = NA, IDE.LCI = NA, IDE.UCI = NA, IDE.Pvalue = NA, # Indirect effect
        DE = NA, DE.LCI = NA, DE.UCI = NA, DE.Pvalue = NA, # Direct effect
        PropMedi = NA, PropMedi.LCI = NA, PropMedi.UCI = NA, PropMedi.Pvalue = NA # PropMediation
      )
    )
  } else{
    # t0
    b3.2$t0[1] # DE: a
    b3.2$t0[2] = b3.2$t0[2] * b3.2$t0[3] # IDE: b*c
    b3.2$t0[3] = b3.2$t0[1] + b3.2$t0[2] # TE: a + b*c
    b3.2$t0[4] = b3.2$t0[2] / b3.2$t0[3] # PropMedi: b/a
    # t
    b3.2$t[, 1] # DE: a
    b3.2$t[, 2] =  b3.2$t[, 2] * b3.2$t[, 3] # IDE: b*c
    b3.2$t[, 3] =  b3.2$t[, 1] + b3.2$t[, 2] # TE: a + b*c
    b3.2$t = cbind(b3.2$t,       b3.2$t[,1])
    b3.2$t[, 4] = (b3.2$t[, 2] / b3.2$t[, 3]) # PropMedi: b/a

    # direct effect: a
    DE.coef = b3.2$t0[1]
    DE.ci = boot::boot.ci(b3.2, type = "norm", index = 1)$norm[2:3]
    DE.p = mean(abs(b3.2$t[,1] - mean(b3.2$t[,1])) > abs(b3.2$t0[1])) # p values for a

    # indirect effect coef: b*c 
    IDE.coef = b3.2$t0[2]
    IDE.ci = boot::boot.ci(b3.2, type = "norm", index = 2)$norm[2:3]
    IDE.p = mean(abs(b3.2$t[,2] - mean(b3.2$t[,2])) > abs(b3.2$t0[2])) # p values for b*c

    # total effect coef: a + b*c
    TE.coef = b3.2$t0[3]
    TE.ci = boot::boot.ci(b3.2, type = "norm", index = 3)$norm[2:3]
    TE.p = mean(abs(b3.2$t[,3] - mean(b3.2$t[,3])) > abs(b3.2$t0[3])) # p values for a+bc

    # IDE.coef/TE.coef
    Prop = b3.2$t0[4]
    Prop.ci = boot::boot.ci(b3.2, type = "norm", index = 4)$norm[2:3]
    Prop.p = mean(abs(b3.2$t[,4] - mean(b3.2$t[,4])) > abs(b3.2$t0[4])) # p values for a+bc

    tmp.2 = tibble::as_tibble(
      dplyr::bind_cols(
        Strat_grp = str_c(strat, "_", strat.2), 
        Exposure = pair_2$Exposure[i],
        Window = pair_2$Window[i],
        Mediator = pair_2$Components[i],
        Mode = pair_2$Mode[i],
        Outcome = pair_2$Phenotype[i],
        Visit = pair_2$Visit[i],
        TE = TE.coef, TE.LCI = TE.ci[1], TE.UCI = TE.ci[2], TE.Pvalue = TE.p, # Total effect
        IDE = IDE.coef, IDE.LCI = IDE.ci[1], IDE.UCI = IDE.ci[2], IDE.Pvalue = IDE.p, # Indirect effect
        DE = DE.coef, DE.LCI = DE.ci[1], DE.UCI = DE.ci[2], DE.Pvalue = DE.p, # Direct effect
        PropMedi = Prop, PropMedi.LCI = Prop.ci[1], PropMedi.UCI = Prop.ci[2], PropMedi.Pvalue = Prop.p # PropMediation
      ))
  }

  tmp = rbind(tmp.1, tmp.2)

  return(tmp)   

}

# 1. execute for insurrance
tictoc::tic()
res.insurance = purrr::map2_dfr(1:nrow(pair_2),
                                rep("Insurrance", nrow(pair_2)),
                                ~ Pairwise_2(.x, .y))
tictoc::toc()
res.insurance %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_Stratification_analyses_Insurance_p2_mixture_pollutant.csv"))


# 2. execute for MarriedStatus
tictoc::tic()
res.MarriedStatus = purrr::map2_dfr(1:nrow(pair_2),
                                rep("MarriedStatus", nrow(pair_2)),
                                ~ Pairwise_2(.x, .y))
tictoc::toc()
res.MarriedStatus %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_Stratification_analyses_MarriedStatus_p2_mixture_pollutant.csv"))

# 3. execute for InfantSex
tictoc::tic()
res.InfantSex = purrr::map2_dfr(1:nrow(pair_2),
                                rep("InfantSex", nrow(pair_2)),
                                ~ Pairwise_2(.x, .y))
tictoc::toc()
res.InfantSex %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
              "/1_Pairwise_mediation_results_Stratification_analyses_InfantSex_p2_mixture_pollutant.csv"))