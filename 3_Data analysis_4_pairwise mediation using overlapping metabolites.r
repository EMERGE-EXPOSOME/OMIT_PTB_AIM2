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
                        "/Part_1_Metabolite_Signatures_for_mzMine_new.xlsx"), sheet = "final version") %>% # metabolites in individual TRAP
  dplyr::select(mz, time, Components, Mode, Metabolite_1:Metabolite_6, all_of(c("Score #1-Youran", "Score #3-Donghai"))) %>% 
  dplyr::rename(Score_1 = "Score #1-Youran",
                Score_3 = "Score #3-Donghai") %>% 
  dplyr::filter(Score_1 == 3 | Score_3 == 3)  -> confirmed_metabolites_p1
readxl::read_xlsx(str_c(outpath,"/@_mzMine", 
                        "/Part_2_Metabolite_Signatures_for_mzMine_update_mixture.xlsx"), sheet = "final version") %>% # extra metabolites in TRAP mixture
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
MtoY_list %>% dplyr::filter(Visit != "v12") %>% .$Metabolite_1 %>% unique() %>% length() # 10 unique metabolites identified in visit-1 and visit-2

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
XtoM_list %>% dplyr::filter(Visit != "v12") %>% .$Metabolite_1 %>% unique() %>% length() # 10 unique metabolites identified in visit-1 and visit-2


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
  dplyr::filter(Visit == "v1")  %>% 
  dplyr::select(Components, Mode) %>% 
  unique() # 3 in visit-1 and 7 in visit-2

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
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation",
              "/1_Pairwise_mediation_results_p1_individual_pollutant_and_cross_sectional_setting.csv"))

## 3.2 mixture pollutants and cross-sectional setting ----
### since there is no built-in function for mediation analysis where environmental mixture as exposures ###
### here we conducted bootstrap procedure to estimate ###
pairs  %>% 
  dplyr::filter(Exposure == "mixture" & Visit != "v12") -> pair_2

pair_2

Pairwise_2 = function(i){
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

  Ex_abc = function(data, j){

    df = data[j, ] # allow bootstrap samples

    coding = glue("{pair_2$Components[i]} ~ PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    fit1 <- qgcomp.glm.noboot(
      as.formula(coding),
      expnms = c(glue("PM25_avg_{pair_2$Window[i]}"), glue("CO_avg_{pair_2$Window[i]}"), glue("NOx_avg_{pair_2$Window[i]}")),
      data = df,
      family = gaussian(),  # linear model
      q = 4  # Quartiles for exposure quantiles
    )
    b = fit1$psi # coefficient: X to M

    coding2 = glue("{pair_2$Phenotype[i]} ~ {pair_2$Components[i]} + PM25_avg_{pair_2$Window[i]} + CO_avg_{pair_2$Window[i]} + NOx_avg_{pair_2$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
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

# execute
tictoc::tic()
res.medi.2 = purrr::map_dfr(1:nrow(pair_2), ~ Pairwise_2(.x))
tictoc::toc() # 1.5 h 
# export
res.medi.2 %>%
  fwrite(str_c(outpath, "/DataAnalysis_8_PairwiseMediation",
              "/1_Pairwise_mediation_results_p2_mixture_pollutant_and_cross_sectional_setting_normal_test_for_CI.csv"))

res.medi.2  %>% View()


