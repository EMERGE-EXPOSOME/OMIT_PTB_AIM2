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
outpath <- str_c(work.dir, "/3_Outputs/1_Internal_validation")

# 1. read and clean confirmed metabolites list-----------------------------
## 1.1 read confirmed metabolites list --- 
fread(str_c(outpath, '/1_Met2017_metabolites_to_be_modelled.csv')) -> meta
meta %>% View()

meta %>% 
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

## 1.4 merging  ----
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
save.image(str_c(outpath, "/DataAnalysis_for_mediation_analyis_2017y.rdata"))

load(str_c(outpath, "/DataAnalysis_for_mediation_analyis_2017y.rdata"))

# export SM table 6 for this interval validation population ----
tt = c("age_enrollment", "FirstPrenatalBMI", "TAM_comb", "AlcoholUse_MRorSR", # covariates in DAG
       "infant_sex", "gasamp1_wk.10", "gasamp2_wk.10", # modifiers
       "income_3cat", "insurrance", "Education_3.level", "parity_3cat", # other covariates
       "c_htn", "gh", "gdm", # other complications
       "GA_deli") 
cat = c("TAM_comb", "AlcoholUse_MRorSR", # covariates in DAG
       "infant_sex", # modifiers
       "income_3cat", "insurrance", "Education_3.level", "parity_3cat", # other covariates
       "c_htn", "gh", "gdm") # other complications

# create TableOne: AllPTBcsAllTerm
tab1 <-  print(CreateTableOne(vars = tt, 
                              data = df.v1, 
                              factorVars = NULL,
                              includeNA = FALSE),
               showAllLevels = TRUE)
rownames(tab1)  %>% as_tibble()  %>%
  cbind(tab1 %>% as_tibble()) %>%
  as_tibble() %>% 
writexl::write_xlsx(stringr::str_c(outpath,
                                  "/TableOne_visit_1.xlsx"))

tab1 <-  print(CreateTableOne(vars = tt, 
                              data = df.v2, 
                              factorVars = NULL,
                              includeNA = FALSE),
               showAllLevels = TRUE)
rownames(tab1)  %>% as_tibble()  %>%
  cbind(tab1 %>% as_tibble()) %>%
  as_tibble() %>% 
writexl::write_xlsx(stringr::str_c(outpath,
                                  "/TableOne_visit_2.xlsx"))


# 2. Meet-in-the-middle analysis ---- 
meta.index = read_xlsx(str_c(outpath, '/0_Met2020_metabolites_to_be_validated.xlsx'))
meta.index
# import scenarios
pair1 = fread(str_c(work.dir, "/3_Outputs/DataAnalysis_8_PairwiseMediation", 
            "/1_Pairwise_mediation_results_p1_individual_pollutant_and_cross_sectional_setting.csv"))
pair2 = fread(str_c(work.dir, "/3_Outputs/DataAnalysis_8_PairwiseMediation", 
            "/1_Pairwise_mediation_results_p2_mixture_pollutant_and_cross_sectional_setting_normal_test_for_CI.csv"))

pair1 %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome) %>% 
rbind(
pair2 %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome)
) -> pairs

fread(str_c(work.dir, "/3_Outputs/DataAnalysis_8_PairwiseMediation", 
            "/0_Metabolite_Signatures_for_mzMine_Both_individual_and_mixture_pollutants.csv")) %>% 
  dplyr::select(Components, Mode, Metabolite_1) %>% 
  dplyr::rename(Mediator = Components) %>%
  dplyr::mutate(Metabolite_name = str_replace_all(Metabolite_1, "D-|L-", "")) %>% 
  dplyr::select(-Metabolite_1) -> tmp

pairs %>% 
  dplyr::select(Exposure, Window, Mediator, Mode, Outcome, Visit) %>% 
  left_join(tmp, by = c("Mediator", "Mode")) -> pairs_2

# re-assign mediator name "V**"
pairs_2 %>% 
  dplyr::select(-Mediator) %>% 
  left_join(meta.index %>% 
              dplyr::select(Metabolite_name) %>% 
              dplyr::mutate(Mediator = str_c("V", 1:10))
  ,by = "Metabolite_name") -> final.pair


# 2.1 MWAS for TRAP (individual pollutant) ----
final.pair %>%
  dplyr::filter(Exposure != "mixture") -> final.pair_1

Ex.coef.cros = function(i = 1){

  # assign data
  switch(final.pair_1$Visit[i], 
    "v1" = { # 1st visit
      data = df.v1
      gasamp = "gasamp1_wk.10"
    }, 
    "v2" = { # 2nd visit
      data = df.v2
      gasamp = "gasamp2_wk.10"
    })
  
  # assign exposure, metabolite, and outcome names
  gasamp 
  expo = str_c(final.pair_1$Exposure[i], "_avg_", final.pair_1$Window[i])
  meta = final.pair_1$Mediator[i]
  outcome = final.pair_1$Outcome[i]
  
  as.matrix(data[, expo])
  #continuous exposures, IQR change
  IQR = quantile(as.matrix(data[, expo]),0.75) - quantile(as.matrix(data[, expo]),0.25)

  # model
  tmp = NULL
  eqt = paste(meta, " ~ ", expo, " + ", gasamp, " + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    # + parity_3cat + c_htn +  gh # additional covariates
    # + income_3cat # significant covariates with both air pollution and PTB
  fit <- lm(as.formula(eqt), data = data)
  tmp <- summary(fit)$coefficients
  if(is.null(tmp) | !(expo %in% row.names(tmp))){
    # in some cases, model may not fit (due to low variance of specific metabolites)
    # so we need to assign tmp1 as follow:
    tmp1 <- cbind(aCoef = NA,
                 LCI_a = NA,
                 UCI_a = NA, 
                 t_a = NA,
                 Pvalue_a = NA)
    print(str_c("Warning!! metabolite [", meta, "] could not fit adjusted models for ", expo, " due to low variates !"))
  }else{      
    tmp1 <- cbind(aCoef = coef(fit)[[2]]*IQR,
                  LCI_a = confint.default(fit)[2,1]*IQR,
                  UCI_a = confint.default(fit)[2,2]*IQR, 
                  t_a = tmp[2,3],
                  Pvalue_a = tmp[2,4])
  }
  # tidy
    tmp1 %>% 
        tibble::as_tibble() %>% 
      dplyr::mutate(Exposure = final.pair_1$Exposure[i], 
                    Window = final.pair_1$Window[i], 
                    Visit = final.pair_1$Visit[i], 
                    Mediator = final.pair_1$Mediator[i], 
                    Metabolite_name = final.pair_1$Metabolite_name[i]) %>% 
      dplyr::select(Exposure:Metabolite_name, everything()) -> tmp2
  
  return(tmp2)

}
# execute
res.MITM.p1 = purrr::map_dfr(1:nrow(final.pair_1), Ex.coef.cros)
res.MITM.p1 %>% unique() %>% View()


# 2.2 MWAS for TRAP (mixture pollutant) ---- 
final.pair %>%
  dplyr::filter(Exposure == "mixture") -> final.pair_2

Ex.qg.v1or2 = function(i = 1){
  
  # assign data
  switch(final.pair_2$Visit[i], 
    "v1"={
      data = df.v1
      gasamp = "gasamp1_wk.10"
    }, 
    "v2"={
      data = df.v2
      gasamp = "gasamp2_wk.10"
    })
  
  # assign equation
  switch(final.pair_2$Visit[i], 
    "v1"={
      coding = glue("{final.pair_2$Mediator[i]} ~ PM25_avg_{final.pair_2$Window[i]} + CO_avg_{final.pair_2$Window[i]} + NOx_avg_{final.pair_2$Window[i]} + gasamp1_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    }, 
    "v2"={
      coding = glue("{final.pair_2$Mediator[i]} ~ PM25_avg_{final.pair_2$Window[i]} + CO_avg_{final.pair_2$Window[i]} + NOx_avg_{final.pair_2$Window[i]} + gasamp2_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
    })
    # qgcomp 
    qgfit <- qgcomp.glm.noboot(
      as.formula(coding),
      expnms = c(glue("PM25_avg_{final.pair_2$Window[i]}"), glue("CO_avg_{final.pair_2$Window[i]}"), glue("NOx_avg_{final.pair_2$Window[i]}")),
      data = data,
      family = gaussian(),  # linear model
      q = 4  # Quartiles for exposure quantiles
    )
    # summary(qgfit)
    #extract coefficients
    weights = qgfit$fit$coefficients[2:4]
    c(qgfit$psi, qgfit$ci, sum(weights[which(weights>=0)]), sum(weights[which(weights<=0)]), qgfit$tstat[2], qgfit$pval[2]) %>% 
          t() %>% 
          as_tibble() %>% 
          purrr::set_names("MixEffect", "LowerCI", "UpperCI", 
                           "Positive.Size", "Negative.Size", "tstat", "P.value") %>% 
          dplyr::mutate(Exposure = "mixture", 
                        Windows = final.pair_2$Window[i],
                        Visit = final.pair_2$Visit[i], 
                        Mediator = final.pair_2$Mediator[i], 
                        Metabolite_name = final.pair_2$Metabolite_name[i]) %>% 
          dplyr::select(Exposure:Metabolite_name, everything()) -> qg.coef
    # extract weights
    if(qg.coef$Positive.Size[[1]]!=0){
      pos.weights = weights[which(weights>=0)]/sum(weights[which(weights>=0)])
      pos.weights %>%
          as_tibble() %>% cbind(names(pos.weights)) %>% 
          dplyr::mutate(Direction = "Positive") %>% 
          purrr::set_names("Weight", "Component", "Direction") -> qg.pos
    }else{qg.pos=NULL}
    if(qg.coef$Negative.Size[[1]]!=0){
      neg.weights = weights[which(weights<=0)]/sum(weights[which(weights<=0)])
      neg.weights %>%
          as_tibble() %>% cbind(names(neg.weights)) %>% 
          dplyr::mutate(Direction = "Negative") %>% 
          purrr::set_names("Weight", "Component", "Direction") -> qg.neg
    }else{qg.neg=NULL}
    # rbind
    rbind(qg.pos, qg.neg)  %>% 
      dplyr::mutate(Exposure = "mixture", 
                    Windows = final.pair_2$Window[i],
                    Visit = final.pair_2$Visit[i], 
                    Mediator = final.pair_2$Mediator[i], 
                    Metabolite_name = final.pair_2$Metabolite_name[i]) %>% 
        dplyr::select(Exposure:Metabolite_name, everything()) -> qg.weight
    
    return(list(qg.coef, qg.weight))

}
# execute for coefficients
res.MITM.p2 =purrr::map_dfr(1:nrow(final.pair_2), ~ Ex.qg.v1or2(.x)[[1]])
res.MITM.p2 %>% unique() %>% View()

# execute for weights
purrr::map_dfr(1:10, ~ Ex.qg.v1or2(.x)[[2]]) %>% unique() %>% View()

# 2.3 export MITM results ----
library(openxlsx)
dfs = list("Individual_pollutant" = res.MITM.p1 %>% unique(), 
           "Mixture_pollutant" = res.MITM.p2 %>% unique())
dfs %>% 
  openxlsx::write.xlsx(file = str_c(outpath, "/1_MITM_results_Exposure MWAS_in2017.xlsx"))


# 2.4 MWAS for PTB (executed in SAS)----
# export datasets for PTB MWAS in SAS 
df.v1 %>% 
  fwrite(str_c(outpath, "/SAS_part/Data_for_SAS_v1.csv"))
df.v2 %>% 
  fwrite(str_c(outpath, "/SAS_part/Data_for_SAS_v2.csv"))
final.pair %>% 
  dplyr::select(-Exposure, -Window) %>% 
  arrange(Visit, Outcome) %>% 
  unique() %>% 
  fwrite(str_c(outpath, "/SAS_part/Pairs_for_SAS.csv"))


# 3. pairwise mediation analysis ---- 
# import metabolite to be validated
meta.index = read_xlsx(str_c(outpath, '/0_Met2020_metabolites_to_be_validated.xlsx'))
meta.index %<>% 
  dplyr::filter(Flag != "MITM") # we remove MITM since we here want to validate the mediation effect

# import scenarios
pair1 = fread(str_c(work.dir, "/3_Outputs/DataAnalysis_8_PairwiseMediation", 
            "/1_Pairwise_mediation_results_p1_individual_pollutant_and_cross_sectional_setting.csv"))

pair1 %>% 
  dplyr::filter(IDE.Pvalue < 0.05)

fread(str_c(work.dir, "/3_Outputs/DataAnalysis_8_PairwiseMediation", 
            "/0_Metabolite_Signatures_for_mzMine_Both_individual_and_mixture_pollutants.csv")) %>% 
  dplyr::select(Components, Mode, Metabolite_1) %>% 
  dplyr::rename(Mediator = Components) %>%
  dplyr::mutate(Metabolite_name = str_replace_all(Metabolite_1, "D-|L-", "")) %>% 
  dplyr::select(-Metabolite_1) -> tmp

pair1 %>% 
  dplyr::filter(IDE.Pvalue < 0.05) %>% 
  dplyr::select(Exposure, Window, Mediator, Mode, Outcome, Visit, contains("IDE")) %>% 
  left_join(tmp, by = c("Mediator", "Mode")) -> pair2

# re-assign mediator name "V**"
pair2 %>% 
  dplyr::select(-Mediator) %>% 
  left_join(meta.index %>% 
              dplyr::select(Metabolite_name) %>% 
              dplyr::mutate(Mediator = str_c("V", 1:9))
  ,by = "Metabolite_name") -> final.pair


## 2.3 Conduct Pairwise mediation analyses ----
load(str_c(work.dir, "/3_Outputs/DataAnalysis_3_AirPollution_Metabolome", 
                          "/!Data_for_DataAnalysis_4.rdata"))
ls()
df_hilic.1$subjectid %>% unique() -> id.v1
df_hilic.2$subjectid %>% unique() -> id.v2

# load
load(str_c(outpath, "/DataAnalysis_for_mediation_analyis.rdata"))
ls()

final.pair

df.v1 %>% 
  dplyr::filter(!(subjectid %in% id.v1)) -> df.pure.v1
df.v2 %>% 
  dplyr::filter(!(subjectid %in% id.v2)) -> df.pure.v2

# 3 Run pairwise mediation analysis ---- 
## individual pollutant and cross-sectional setting ---- 
# we will not conduct mediation analysis for mixture since we got insignificant results in main analysis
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
  coding1 = glue("{pair_1$Mediator[i]} ~ {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
  fit1 = lm(as.formula(coding1), data = data)
  coding2 = glue("{pair_1$Outcome[i]} ~ {pair_1$Mediator[i]} + {pair_1$Exposure[i]}_avg_{pair_1$Window[i]} + gasamp_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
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
tictoc::toc() # ~16 min
# export
res.medi.1 %>% 
  fwrite(str_c(outpath,
              "/1_Pairwise_mediation_results_all_participants_in2017.csv"))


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