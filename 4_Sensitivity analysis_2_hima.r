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
)  -> MtoY 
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

# 3 Run High-dimensional mediation analysis using HIMA ---- 
## 3.1 individual pollutant and cross-sectional setting ---- 
pairs  %>% 
  dplyr::filter(Exposure != "mixture" & Visit != "v12") -> pair_1

pair_1 %>% 
  dplyr::select(Visit, Exposure, Window, Phenotype, Mode, Components) %>%
  dplyr::arrange(Visit, Exposure, Window, Phenotype) %>% 
  dplyr::mutate(unique_meta = str_c(Mode, "_", Components)) %>% 
  group_by(Visit, Exposure, Window, Phenotype) %>%
  summarise(count = n(), .groups = "keep") %>% 
  dplyr::filter(count>1) -> hima.combination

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

## 3.3 Run HIMA analysis ----
# i = 5
# cov = "season"
Tra_hima = function(i, cov){

  # assign data
  if(hima.combination$Visit[i] == "v1"){
    data.hilic = df_hilic.1[which(!is.na(df_hilic.1[[glue("{hima.combination$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10)
    data.c18 = df_c18.1[which(!is.na(df_c18.1[[glue("{hima.combination$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10)  
  } else if(hima.combination$Visit[i] == "v2"){
    data.hilic = df_hilic.2[which(!is.na(df_hilic.2[[glue("{hima.combination$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10)
    data.c18 = df_c18.2[which(!is.na(df_c18.2[[glue("{hima.combination$Phenotype[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10)  
  }
  
  # construct M for HIMA
  meta.list = pair_1 %>% 
    dplyr::filter(Exposure == hima.combination$Exposure[i] & Window == hima.combination$Window[i] & Visit == hima.combination$Visit[i] & Phenotype == hima.combination$Phenotype[i])
  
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

  # # HIMA equation
  # coding = glue("{hima.combination$Phenotype[i]} ~ {hima.combination$Exposure[i]}_avg_{hima.combination$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")

  # covariates
  switch(cov, 
  "main" = {
    C = data.c18[, c("gasamp_wk.10", "infant_sex", "age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level")] %>% 
                dplyr::mutate(across(everything(), as.numeric))
  }, 
  "season" = {
    C = data.c18[, c("gasamp_wk.10", "season", "infant_sex", "age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level")] %>% 
                dplyr::mutate(across(everything(), as.numeric))
  },
  "parity" = {
    C = data.c18[, c("gasamp_wk.10", "parity_3cat", "infant_sex", "age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level")] %>% 
                dplyr::mutate(across(everything(), as.numeric))
  }, 
  "fullDAG" = {
    C = data.c18[, c("gasamp_wk.10", "c_htn", "gh", "income_3cat", "parity_3cat", "infant_sex", "age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level")] %>% 
                dplyr::mutate(across(everything(), as.numeric))
    },
  "all" = {
    C = data.c18[, c("gasamp_wk.10", "season", "c_htn", "gh", "income_3cat", "parity_3cat", "infant_sex", "age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level")] %>% 
                dplyr::mutate(across(everything(), as.numeric))
  },
  "miniDAG" = {
    C = data.c18[, c("gasamp_wk.10", "age_enrollment", "FirstPrenatalBMI", "TAM_comb")] %>% 
                dplyr::mutate(across(everything(), as.numeric))
  }
  )

  # execute HIMA
  if(hima.combination$Phenotype[i] == "birthga"){
    hima.fit = hima_classic(
      X = data.c18[[glue("{hima.combination$Exposure[i]}_avg_{hima.combination$Window[i]}")]], 
      M = M, 
      Y = data.c18[[glue("{hima.combination$Phenotype[i]}")]],
      COV.XM = C, 
      COV.MY = C,
      Y.type = "continuous",
      M.type = "gaussian",
      penalty = "MCP", 
      scale = TRUE
    )
  } else if(hima.combination$Phenotype[i] != "birthga"){
    hima.fit = hima_classic(
      X = data.c18[[glue("{hima.combination$Exposure[i]}_avg_{hima.combination$Window[i]}")]], 
      M = M, 
      Y = data.c18[[glue("{hima.combination$Phenotype[i]}")]],
      COV.XM = C, 
      COV.MY = C,
      Y.type = "binary",
      M.type = "gaussian",
      penalty = "MCP", 
      scale = TRUE
    )
  }
  if(!is.null(hima.fit)){
    row.names(hima.fit) %>% as_tibble() %>% 
      set_names("metabolites") %>% 
      bind_cols(hima.fit %>% as_tibble()) %>% 
      merge(hima.combination[i, ]) %>% 
      dplyr::select(-any_of("Index")) %>% 
      dplyr::select(Visit, Exposure, Window, Phenotype, count,  metabolites, everything()) %>% 
      dplyr::rename(r.imp = "rimp", p.Bonferroni = "pmax") -> hima.result
      return(hima.result)
  }
}

# 1. execute for season
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(hima.combination),
                           rep("season", nrow(hima.combination)),
                           ~ Tra_hima(.x, .y))
tictoc::toc()
res.medi %>%
  fwrite(str_c(outpath, "/DataAnalysis_9_HDMA/SensitiveAnalysis",
              "/2_trational_HIMA_results_season_p1_individual_pollutant.csv"))

# 2. execute for parity
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(hima.combination),
                           rep("parity", nrow(hima.combination)),
                           ~ Tra_hima(.x, .y))
tictoc::toc()
res.medi %>%
  fwrite(str_c(outpath, "/DataAnalysis_9_HDMA/SensitiveAnalysis",
              "/2_trational_HIMA_results_parity_p1_individual_pollutant.csv"))

# 3. execute for fullDAG
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(hima.combination),
                           rep("fullDAG", nrow(hima.combination)),
                           ~ Tra_hima(.x, .y))
tictoc::toc()
res.medi %>%
  fwrite(str_c(outpath, "/DataAnalysis_9_HDMA/SensitiveAnalysis",
              "/2_trational_HIMA_results_fullDAG_p1_individual_pollutant.csv"))

# 4. execute for all
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(hima.combination),
                           rep("all", nrow(hima.combination)),
                           ~ Tra_hima(.x, .y))
tictoc::toc()
res.medi %>%
  fwrite(str_c(outpath, "/DataAnalysis_9_HDMA/SensitiveAnalysis",
              "/2_trational_HIMA_results_all_p1_individual_pollutant.csv"))

# 5. execute for miniDAG
tictoc::tic()
res.medi = purrr::map2_dfr(1:nrow(hima.combination),
                           rep("miniDAG", nrow(hima.combination)),
                           ~ Tra_hima(.x, .y))
tictoc::toc()
res.medi %>%
  fwrite(str_c(outpath, "/DataAnalysis_9_HDMA/SensitiveAnalysis",              
              "/2_trational_HIMA_results_miniDAG_p1_individual_pollutant.csv"))
