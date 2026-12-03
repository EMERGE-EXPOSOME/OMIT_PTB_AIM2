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
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + season + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]}  + season + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  },
  "parity" = {
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  }, 
  "fullDAG" = {
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]}  + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]}  + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    },
  "all" = {
    coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]}  + season + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]}  + season + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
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
  dplyr::mutate(P_fdr_IDE = p.adjust(IDE.Pvalue, method = "BH")) %>% 
  left_join(confirmed_metabolites %>% 
              dplyr::select(Components, Mode, Metabolite_1) %>% 
              dplyr::rename(Mediator = "Components"),
            by = c("Mediator", "Mode")) %>% 
  fwrite(str_c(outpath, "/0_Appeal/2_Mediation",
              "/1_pairwise_mediation_s1_season.csv"))

# 2. execute for parity
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(pair_1),
                                  rep("parity", nrow(pair_1)),
                                  ~ Pairwise_1(.x, .y))
tictoc::toc() # ~40 min
res.medi %>%
  dplyr::mutate(P_fdr_IDE = p.adjust(IDE.Pvalue, method = "BH")) %>% 
  left_join(confirmed_metabolites %>% 
              dplyr::select(Components, Mode, Metabolite_1) %>% 
              dplyr::rename(Mediator = "Components"),
            by = c("Mediator", "Mode")) %>% 
  fwrite(str_c(outpath, "/0_Appeal/2_Mediation",
              "/1_pairwise_mediation_s2_parity.csv"))



# 3. execute for fullDAG
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(pair_1),
                                  rep("fullDAG", nrow(pair_1)),
                                  ~ Pairwise_1(.x, .y))
tictoc::toc()
res.medi %>%
  dplyr::mutate(P_fdr_IDE = p.adjust(IDE.Pvalue, method = "BH")) %>% 
  left_join(confirmed_metabolites %>% 
              dplyr::select(Components, Mode, Metabolite_1) %>% 
              dplyr::rename(Mediator = "Components"),
            by = c("Mediator", "Mode")) %>% 
  fwrite(str_c(outpath, "/0_Appeal/2_Mediation",
              "/1_pairwise_mediation_s3_fullDAG.csv"))

# 4. execute for all
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(pair_1),
                                  rep("all", nrow(pair_1)),
                                  ~ Pairwise_1(.x, .y))
tictoc::toc()
res.medi %>%
  dplyr::mutate(P_fdr_IDE = p.adjust(IDE.Pvalue, method = "BH")) %>% 
  left_join(confirmed_metabolites %>% 
              dplyr::select(Components, Mode, Metabolite_1) %>% 
              dplyr::rename(Mediator = "Components"),
            by = c("Mediator", "Mode")) %>% 
  fwrite(str_c(outpath, "/0_Appeal/2_Mediation",
              "/1_pairwise_mediation_s4_all.csv"))

# 5. execute for miniDAG
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(pair_1),
                                  rep("miniDAG", nrow(pair_1)),
                                  ~ Pairwise_1(.x, .y))
tictoc::toc()
res.medi %>%
  dplyr::mutate(P_fdr_IDE = p.adjust(IDE.Pvalue, method = "BH")) %>% 
  left_join(confirmed_metabolites %>% 
              dplyr::select(Components, Mode, Metabolite_1) %>% 
              dplyr::rename(Mediator = "Components"),
            by = c("Mediator", "Mode")) %>% 
  fwrite(str_c(outpath, "/0_Appeal/2_Mediation",
              "/1_pairwise_mediation_s5_miniDAG.csv"))




# 4 Draw hotplot for sensitive analyses strategies-------------
# 4.1 read data ------
# main analysis results
fread(str_c(outpath, "/0_Appeal/2_Mediation",
            "/1_pairwise_mediation_results.csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> main
# s1: season 
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
            "/1_Pairwise_mediation_results_season_p1_individual_pollutant.csv")) %>% 
rbind(
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
            "/1_Pairwise_mediation_results_season_p2_mixture_pollutant.csv"))
) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s1
# s2: parity
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
            "/1_Pairwise_mediation_results_parity_p1_individual_pollutant.csv")) %>% 
rbind(
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
            "/1_Pairwise_mediation_results_parity_p2_mixture_pollutant.csv"))
) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s2
# s3: fullDAG
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
            "/1_Pairwise_mediation_results_fullDAG_p1_individual_pollutant.csv")) %>% 
rbind(
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
            "/1_Pairwise_mediation_results_fullDAG_p2_mixture_pollutant.csv"))
) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s3
# s4: all
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
            "/1_Pairwise_mediation_results_all_p1_individual_pollutant.csv")) %>% 
rbind(
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
            "/1_Pairwise_mediation_results_all_p2_mixture_pollutant.csv"))
) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s4
# s5: miniDAG
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
            "/1_Pairwise_mediation_results_miniDAG_p1_individual_pollutant.csv")) %>% 
rbind(
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation/SensitiveAnalysis",
            "/1_Pairwise_mediation_results_miniDAG_p2_mixture_pollutant.csv"))
) %>% 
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
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue)
s1 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s1", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue)
s2 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s2", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue)
s3 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s3", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue)
s4 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s4", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue)
s5 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s5", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue)

# 4.3 combine results ----
fig.sensi <- rbind(main, s1, s2, s3, s4, s5) %>% 
  dplyr::mutate(sig = ifelse(IDE.Pvalue < 0.05, 1, 0))
fig.sensi$Pair %>% unique() %>% as.matrix() %>% as.vector() -> pair.levels

library(patchwork)
library(RColorBrewer)

fig.sensi %<>% 
  dplyr::mutate(Group = factor(Group, levels = c("main", "s1", "s2", "s3", "s4", "s5")), 
                Pair = factor(Pair, levels = pair.levels), 
                Visit = factor(Visit, levels = c("v1", "v2")), 
                Exposure = factor(Exposure, levels = c("mixture", "CO", "NOx", "PM25")), 
                Metabolite = factor(Metabolite, levels = fig.sensi$Metabolite %>% unique()), 
                Outcome = factor(Outcome, levels = fig.sensi$Outcome %>% unique()))
                
#visit-1
fig.sensi %>% 
  dplyr::mutate(Metabolite = str_replace(Metabolite, "(D-|L-)", "")) %>%
  dplyr::filter(Visit == "v1") -> fig.sensi.v1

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
ggsave(str_c(outpath, "/Visualizations/0_SM_figs/Extended Data Fig8(visit-1)", ".tiff"), 
       height = 8, width = 7, dpi = 600)
  
#visit-2
fig.sensi %>% 
  dplyr::mutate(Metabolite = str_replace(Metabolite, "(D-|L-)", "")) %>%
  dplyr::filter(Visit == "v2") -> fig.sensi.v2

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
  scale_fill_manual(values = brewer.pal(11, "Set3")[4:10]) + 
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
ggsave(str_c(outpath, "/Visualizations/0_SM_figs/Extended Data Fig8(visit-2)", ".tiff"), 
       height = 10, width = 9, dpi = 600)



