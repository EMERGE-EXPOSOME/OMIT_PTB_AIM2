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

if(!dir.exists(glue("{outpath}/0_Appeal/2_Mediation"))){
  dir.create(glue("{outpath}/0_Appeal/2_Mediation"))
}

# 1. read and clean confirmed metabolites list-----------------------------
## 1.1 read confirmed metabolites list
readxl::read_xlsx(str_c(outpath,"/@_mzMine", 
                        "/Part_1_Metabolite_Signatures_for_mzMine_Jan21.2026.xlsx"), sheet = "final version") %>% # metabolites in individual TRAP
  dplyr::select(mz, time, Components, Mode, Metabolite_1:Metabolite_6, all_of(c("Score #1-Youran", "Score #3-Donghai"))) %>% 
  dplyr::rename(Score_1 = "Score #1-Youran",
                Score_3 = "Score #3-Donghai") %>% 
  dplyr::filter(Score_1 == 3 | Score_3 == 3)  -> confirmed_metabolites_p1
readxl::read_xlsx(str_c(outpath,"/@_mzMine", 
                        "/Part_2_Metabolite_Signatures_for_mzMine_update_mixture_Jan21.2026.xlsx"), sheet = "final version") %>% # extra metabolites in TRAP mixture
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
confirmed_metabolites %>% as_tibble()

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
MtoY_list %>% dplyr::filter(Visit != "v12") %>% .$Metabolite_1 %>% unique() %>% length() # 12 unique metabolites identified in visit-1 and visit-2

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
XtoM_list %>% dplyr::filter(Visit != "v12") %>% .$Metabolite_1 %>% unique() %>% length() # 12 unique metabolites identified in visit-1 and visit-2


## 2.2 export confirmed metabolites for further processing ----
XtoM_list %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation", 
                        "/0_Confirmed_metabolites_XtoM_rawp0.05.csv"))
MtoY_list %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation", 
                        "/0_Confirmed_metabolites_MtoY_rawp0.05.csv"))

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

# export for network visualization using MetaboAnalyst and Cytoscape
pairs %>% 
  dplyr::filter(Visit != "v12") %>% # we didn't consider the longitudinal setting further 
  dplyr::select(Components, Mode) %>% 
  left_join(confirmed_metabolites %>% 
              dplyr::select(mz, time, Components, Mode, Metabolite_1:Metabolite_6),
            by = c("Components", "Mode")) %>% 
  unique() %>% 
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation", 
                "/2_Metabolites_for_Network_visualization.csv"))

pairs %>% 
  dplyr::filter(Visit == "v2")  %>% 
  dplyr::select(Components, Mode) %>% 
  unique() # 4 in visit-1 and 8 in visit-2

confirmed_metabolites

# 3 Run pairwise mediation analysis ---- 
## 3.1 individual pollutant and cross-sectional setting ---- 
pairs  %>% 
  dplyr::filter(Exposure != "mixture" & Visit != "v12") -> pair_1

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
  coding1 = glue("{pair_1$Components[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  fit1 = lm(as.formula(coding1), data = data)
  coding2 = glue("{pair_1$Phenotype[i]} ~ {pair_1$Components[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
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
  fwrite(str_c(outpath, "/0_Appeal/2_Mediation",
              "/1_pairwise_mediation_results.csv"))

res.medi.1 = fread(str_c(outpath, "/0_Appeal/2_Mediation",
              "/1_pairwise_mediation_results.csv"))

res.medi.1 %>% 
  dplyr::mutate(P_fdr_IDE = p.adjust(IDE.Pvalue, method = "BH")) %>% 
  left_join(confirmed_metabolites %>% 
              dplyr::select(Components, Mode, Metabolite_1) %>% 
              dplyr::rename(Mediator = "Components"),
            by = c("Mediator", "Mode")) %>% 
  fwrite(str_c(outpath, "/0_Appeal/2_Mediation",
               "/2_pairwise_mediation_results_with_metabolites.csv"))


res.medi.1 %>% 
  dplyr::mutate(P_fdr_IDE = p.adjust(IDE.Pvalue, method = "BH")) %>% 
  left_join(confirmed_metabolites %>% 
              dplyr::select(Components, Mode, Metabolite_1) %>% 
              dplyr::rename(Mediator = "Components"),
            by = c("Mediator", "Mode")) -> tmp

tmp %>% 
  dplyr::filter(Visit == "v1") %>%  # 39
  dplyr::filter(IDE.Pvalue < 0.05) # 12
tmp %>% 
  dplyr::filter(Visit == "v2") %>%  # 39
  dplyr::filter(IDE.Pvalue < 0.05) # 12
