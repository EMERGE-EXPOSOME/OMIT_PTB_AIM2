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
               "HIMA", 
               "PDM")
# devtools::install_github("https://github.com/oliverychen/PDM.git")
# set work directory----------
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs")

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
  bind_rows(confirmed_metabolites_p2 %>% 
              dplyr::mutate(Score_1 = as.character(Score_1), Score_3 = as.character(Score_3))) %>% 
  unique() -> confirmed_metabolites

# confirmed metabolite list to be used for  mediation
confirmed_metabolites %>% 
  dplyr::filter(is.na(Metabolite_1)) # 3 unassigned
# let unassigned metabolites to be blank, so that the unassigned metabolites will not be used
confirmed_metabolites %<>% 
  dplyr::mutate(Metabolite_1 = ifelse(is.na(Metabolite_1), "", Metabolite_1))


# 2.  HDMA ---- 
## 2.1 assign metabolites into corresponding scenarios (visits, exposures, outcomes, and detective modes) that being identified in MWAS ----
# Metabolites to Outcomes
fread(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
                    "/Candidate_mediators_MtoY_v1.csv")) %>% 
  dplyr::select(mz, time, Components, MWAS_grp, Phenotype, Visit, Mode) %>% 
rbind(
fread(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
                    "/Candidate_mediators_MtoY_v2.csv")) %>% 
  dplyr::select(mz, time, Components, MWAS_grp, Phenotype, Visit, Mode)  
) -> MtoY 
MtoY %>% 
  unique() %>% 
  left_join(confirmed_metabolites %>% 
              dplyr::select(mz, time, Components, Mode, Metabolite_1:Metabolite_6),
            by = c("mz", "time", "Components", "Mode")) %>% 
  dplyr::filter(!is.na(Metabolite_1)) -> MtoY_list # here we only include confirmed metabolites, some of which may unassigned metabolic names, we may do it later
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
#                         "/Confirmed_metabolites_XtoM_rawp0.05.csv"))
# MtoY_list %>%
#   fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation", 
#                         "/Confirmed_metabolites_MtoY_rawp0.05.csv"))

## 2.3 Conduct HDMA ----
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

# 3 Run High-dimensional mediation analysis using PDM ---- 
## 3.1 individual pollutant and cross-sectional setting ---- 
pairs  %>% 
  dplyr::filter(Exposure != "mixture" & Visit != "v12") -> pair_1

pair_1 %>% 
  dplyr::select(Visit, Exposure, Window, Phenotype, Mode, Components) %>%
  dplyr::arrange(Visit, Exposure, Window, Phenotype) %>% 
  dplyr::mutate(unique_meta = str_c(Mode, "_", Components)) %>% 
  group_by(Visit, Exposure, Window, Phenotype) %>%
  summarise(count = n(), .groups = "keep") %>% 
  dplyr::filter(count>1) -> PDM.combination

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

# i = 1
# cov = "season"
Tra_PDM = function(i, cov){

  # assign data
  if(PDM.combination$Visit[i] == "v1"){
    data.hilic = df_hilic.1[which(!is.na(df_hilic.1[[glue("{PDM.combination$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10)
    data.c18 = df_c18.1[which(!is.na(df_c18.1[[glue("{PDM.combination$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10)  
  } else if(PDM.combination$Visit[i] == "v2"){
    data.hilic = df_hilic.2[which(!is.na(df_hilic.2[[glue("{PDM.combination$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10)
    data.c18 = df_c18.2[which(!is.na(df_c18.2[[glue("{PDM.combination$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10)  
  }
  

  # construct M for PDM
  meta.list = pair_1 %>% 
    dplyr::filter(Exposure == PDM.combination$Exposure[i] & Window == PDM.combination$Window[i] & Visit == PDM.combination$Visit[i] & Phenotype == PDM.combination$Phenotype[i])
  
  purrr::map2_dfc(
    meta.list$Components, 
    meta.list$Mode, 
    ~{
      if(.y == "Positive"){
        tmp = data.hilic[[.x]]  %>% as_tibble()
        colnames(tmp) =  glue("{.x}_hilic")
      } else if(.y == "Negative"){
        tmp =data.c18[[.x]] %>% as_tibble()
        colnames(tmp) =  glue("{.x}_c18")
      }
      return(tmp)
    }
  ) -> M
  m = M %>% as.matrix() %>% apply(MARGIN = 2, FUN = function(X)(X - min(X))/diff(range(X)))
  print(glue("M matrix has been scaled to 0-1. Extracting PDM_1 for combination set {i} now begins!"))
  
  # calculate PDM_1 for first principal direction of mediation 
  pdm.fit = PDM::PDM_1(x = data.c18[[glue("{PDM.combination$Exposure[i]}_avg_{PDM.combination$Window[i]}")]], 
                       y = data.c18[[glue("{PDM.combination$Phenotype[i]}")]], 
                       m = m, 
                       imax = 1000, #max number of iterations
                       tol = 10^-(5), #inputs tolerence?
                       theta = rep(1,5), #starting value for the pathway coefficients
                       w1 = rep(1,ncol(m)), #starting value for the 1st PDM
                       interval = 10^6, #the intervals from where the smoothing parameter is searched
                       step = 10^4 #the step width for smoothing parameter search
            )
  if(!is.null(pdm.fit)){
    print(glue("Extracting PDM_1 for combination set {i} now finished! You may access the PDM_1 via pdm.fit$w1"))
  } else if(is.null(pdm.fit)){
    print(glue("Extracting PDM_1 failed for set {i} !!! Please check details for this set"))
  }

  #construct the 1st PDM for further mediation analyses
  data.hilic$pdm_1 <- m%*%as.matrix(pdm.fit$w1, ncol = 1)
  data.c18$pdm_1 <- m%*%as.matrix(pdm.fit$w1, ncol = 1)

  # PDM model
  switch(cov, 
  "season" = {
    coding.m = glue("pdm_1 ~ {PDM.combination$Exposure[i]}_avg_{PDM.combination$Window[i]} + gasamp_wk.10 + season + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding.y = glue("{PDM.combination$Phenotype[i]} ~ pdm_1  + {PDM.combination$Exposure[i]}_avg_{PDM.combination$Window[i]} + gasamp_wk.10 + season + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  },
  "parity" = {
    coding.m = glue("pdm_1 ~ {PDM.combination$Exposure[i]}_avg_{PDM.combination$Window[i]} + gasamp_wk.10 + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding.y = glue("{PDM.combination$Phenotype[i]} ~ pdm_1  + {PDM.combination$Exposure[i]}_avg_{PDM.combination$Window[i]} + gasamp_wk.10 + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  }, 
  "fullDAG" = {
    coding.m = glue("pdm_1 ~ {PDM.combination$Exposure[i]}_avg_{PDM.combination$Window[i]} + gasamp_wk.10 + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding.y = glue("{PDM.combination$Phenotype[i]} ~ pdm_1  + {PDM.combination$Exposure[i]}_avg_{PDM.combination$Window[i]} + gasamp_wk.10 + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    },
  "all" = {
    coding.m = glue("pdm_1 ~ {PDM.combination$Exposure[i]}_avg_{PDM.combination$Window[i]} + gasamp_wk.10 + season + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    coding.y = glue("{PDM.combination$Phenotype[i]} ~ pdm_1  + {PDM.combination$Exposure[i]}_avg_{PDM.combination$Window[i]} + gasamp_wk.10 + season + c_htn + gh + income_3cat + parity_3cat + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  },
  "miniDAG" = {
    coding.m = glue("pdm_1 ~ {PDM.combination$Exposure[i]}_avg_{PDM.combination$Window[i]} + age_enrollment + FirstPrenatalBMI + TAM_comb")
    coding.y = glue("{PDM.combination$Phenotype[i]} ~ pdm_1  + {PDM.combination$Exposure[i]}_avg_{PDM.combination$Window[i]} + age_enrollment + FirstPrenatalBMI + TAM_comb")
  } 
  )

  # execute PDM for y equation
  if(PDM.combination$Phenotype[i] == "birthga"){
    fit.y = glm(as.formula(coding.y), family = inverse.gaussian(link = "log"), data = data.c18)
  } else if(PDM.combination$Phenotype[i] != "birthga"){
    fit.y = glm(as.formula(coding.y), family = binomial(link = "logit"), data = data.c18)
  }
  # exxcute PDM for m equation
  fit.m = lm(as.formula(coding.m), data = data.c18)

  pdm.medi = mediation::mediate(fit.m, fit.y, 
                                treat = glue("{PDM.combination$Exposure[i]}_avg_{PDM.combination$Window[i]}"), # exposure
                                mediator = "pdm_1", # mediator, i.e., 1st PDM
                                sims = 5000)
  summary(pdm.medi)

  # extract IQR for air pollutants for scaling of exposures
  IQR = quantile(as.matrix(data.c18[[glue("{PDM.combination$Exposure[i]}_avg_{PDM.combination$Window[i]}")]]),0.75) - quantile(as.matrix(data.c18[[glue("{PDM.combination$Exposure[i]}_avg_{PDM.combination$Window[i]}")]]),0.25)

  PDM.result <- tibble::as_tibble(dplyr::bind_cols(
      Exposure = pair_1$Exposure[i],
      Window = pair_1$Window[i],
      Mediator = pair_1$Components[i],
      Mode = pair_1$Mode[i],
      Outcome = pair_1$Phenotype[i],
      Visit = pair_1$Visit[i],
      pdm.medi$tau.coef*IQR, pdm.medi$tau.ci[1]*IQR,   pdm.medi$tau.ci[2]*IQR,   pdm.medi$tau.p,  # Total effect
      pdm.medi$d.avg*IQR,    pdm.medi$d.avg.ci[1]*IQR, pdm.medi$d.avg.ci[2]*IQR, pdm.medi$d.avg.p,# Indirect effect
      pdm.medi$z.avg*IQR,    pdm.medi$z.avg.ci[1]*IQR, pdm.medi$z.avg.ci[2]*IQR, pdm.medi$z.avg.p,# Direct effect
      pdm.medi$n.avg*IQR,    pdm.medi$n.avg.ci[1]*IQR, pdm.medi$n.avg.ci[2]*IQR, pdm.medi$n.avg.p # PropMediation
    ))
  colnames(PDM.result) <- c("Exposure","Window", "Mediator", "Mode", "Outcome", "Visit",
                     "TE",  "TE.LCI",  "TE.UCI",  "TE.Pvalue",
                     "IDE", "IDE.LCI", "IDE.UCI", "IDE.Pvalue",
                     "DE",  "DE.LCI",  "DE.UCI",  "DE.Pvalue",
                     "PropMedi", "PropMedi.LCI", "PropMedi.UCI", "PropMedi.Pvalue")
  return(PDM.result)
}

# 1. execute for season
tictoc::tic()
res.pdm = purrr::map2_dfr(1:nrow(PDM.combination),
                          rep("season", nrow(PDM.combination)),
                          ~ Tra_PDM(.x, .y))
tictoc::toc()
res.pdm %>%
  fwrite(str_c(outpath, "/DataAnalysis_9_HDMA/SensitiveAnalysis",
              "/2_traditional_PDM_results_season.csv"))

# 2. execute for parity
tictoc::tic()
res.pdm = purrr::map2_dfr(1:nrow(PDM.combination),
                          rep("parity", nrow(PDM.combination)),
                          ~ Tra_PDM(.x, .y))
tictoc::toc()
res.pdm %>%
  fwrite(str_c(outpath, "/DataAnalysis_9_HDMA/SensitiveAnalysis",
              "/2_traditional_PDM_results_parity.csv"))

# 3. execute for fullDAG
tictoc::tic()
res.pdm = purrr::map2_dfr(1:nrow(PDM.combination),
                          rep("fullDAG", nrow(PDM.combination)),
                          ~ Tra_PDM(.x, .y))
tictoc::toc()
res.pdm %>%
  fwrite(str_c(outpath, "/DataAnalysis_9_HDMA/SensitiveAnalysis",
              "/2_traditional_PDM_results_fullDAG.csv"))

# 4. execute for all
tictoc::tic()
res.pdm = purrr::map2_dfr(1:nrow(PDM.combination),
                          rep("all", nrow(PDM.combination)),
                          ~ Tra_PDM(.x, .y))
tictoc::toc()
res.pdm %>%
  fwrite(str_c(outpath, "/DataAnalysis_9_HDMA/SensitiveAnalysis",
              "/2_traditional_PDM_results_all.csv"))

# 5. execute for miniDAG
tictoc::tic()
res.pdm = purrr::map2_dfr(1:nrow(PDM.combination),
                          rep("miniDAG", nrow(PDM.combination)),
                          ~ Tra_PDM(.x, .y))
tictoc::toc()
res.pdm %>%
  fwrite(str_c(outpath, "/DataAnalysis_9_HDMA/SensitiveAnalysis",
              "/2_traditional_PDM_results_miniDAG.csv"))



