rm(list=(ls()))
# 1- Prepare steps -------------------------------------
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
               "HIMA", 
               "hdmax2")

# set work directory----------
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs/0_Appeal/3_Internal_validation")


# In this final HDMA analysis (hima), we will use the annotated metabolites (Level-2) that significantly associated with either TRAP or PTB
# 1. read annotated metabolites -----------
# 1.1 XtoM--------------------
anno.XtoM = fread(str_c(work.dir, "/3_Outputs/DataAnalysis_6_Metabolite_annotation_XtoM", 
            "/Annotated_metabolites_XtoM_thresholds_mz10ppm_rawp0.05.csv")) %>% 
              dplyr::filter(Visit != "v12")
anno.XtoM %>% 
  group_by(MWAS_grp, Visit, Mode, Components) %>% 
  dplyr::mutate(tmp = 1:n()) %>% 
  ungroup() %>% 
  dplyr::select(mz, time, Components, Mode, Visit, MWAS_grp, tmp, Metabolite_name) %>%
  pivot_wider(names_prefix = c("Metabolite_"),
              names_from = "tmp",
              values_from = "Metabolite_name") %>%
  dplyr::mutate(across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "D-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "L-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "(R,R)-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "(S)-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "DL-", ""))) -> anno.XtoM
# recode Component labels 
anno.XtoM %<>% 
  dplyr::mutate(Components = case_when(Mode == "Negative" ~ str_replace(Components, "V", "c"), 
                                       Mode == "Positive" ~ str_replace(Components, "V", "h")))

# 1.2 MtoY-----------------
anno.MtoY = fread(str_c(work.dir, "/3_Outputs/DataAnalysis_7_Metabolite_annotation_MtoY", 
            "/Annotated_metabolites_MtoY_thresholds_mz10ppm_rawp0.05.csv")) %>% 
              dplyr::filter(Visit != "v12")
anno.MtoY %>% 
  group_by(MWAS_grp, Visit, Mode, Components) %>% 
  dplyr::mutate(tmp = 1:n()) %>% 
  ungroup() %>% 
  dplyr::select(mz, time, Components, Mode, Visit, MWAS_grp, tmp, Metabolite_name) %>%
  pivot_wider(names_prefix = c("Metabolite_"),
              names_from = "tmp",
              values_from = "Metabolite_name") %>%
  dplyr::mutate(across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "D-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "L-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "(R,R)-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "(S)-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "DL-", ""))) -> anno.MtoY
# recode Component labels 
anno.MtoY %<>% 
  dplyr::mutate(Components = case_when(Mode == "Negative" ~ str_replace(Components, "V", "c"), 
                                       Mode == "Positive" ~ str_replace(Components, "V", "h")))

# 1.3 combine XtoM and MtoY to extract total list of annotated metabolites to be extracted from separate datasets-----------------
anno.XtoM %>% 
  dplyr::select(mz, time, Components, Visit, Metabolite_1) %>% 
  unique() -> p1
anno.MtoY %>% 
  dplyr::select(mz, time, Components, Visit, Metabolite_1) %>% 
  unique() -> p2
# combine
rbind(p1, p2) %>% unique() -> lst # list of annotated metabolites in discovery phase


# 1.4  read confirmed metabolites list in validation dataset ----------------------------- 
fread(str_c(outpath, '/1_Met2017_metabolites_to_be_modelled_HDMA.csv')) -> meta
# meta %>% View()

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

# 1.5 read demographic table --- -------------------------
df = readRDS(str_c(work.dir, "/3_Outputs/1-ATL AA_Cleaned data_Demographics.rds"))
colnames(df)

# 1.6 import air pollution data -------------------
# import and merge
read_csv(str_c(inpath, "/Air Pollution/0_Cleaned_data/ATL_AA_CO_average_level_N732_Oct09_2025.csv")) %>% 
  full_join(
read_csv(str_c(inpath, "/Air Pollution/0_Cleaned_data/ATL_AA_NOx_average_level_N732_Oct09_2025.csv")), 
  by = "subjectid") %>% 
  full_join(
read_csv(str_c(inpath, "/Air Pollution/0_Cleaned_data/ATL_AA_PM25_average_level_N732_Oct09_2025.csv")), 
  by = "subjectid") -> ap.data

# 1.7merging staff ------------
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


# 2 import metabolite to be validated ---------------
meta.index = read_xlsx(str_c(work.dir, '/3_Outputs/1_Internal_validation/0_Met2020_metabolites_to_be_validated_HDMA.xlsx')) %>% 
  dplyr::mutate(New.M = str_c("V", row_number()))

## 3 HDMAX2 -----------------
lst # as library for metabolite names
# metabolites in XtoM and MtoY
anno.XtoM %>% 
  dplyr::select(MWAS_grp, Components) %>% 
  unique() %>% 
  dplyr::mutate(Visit = str_extract(MWAS_grp, "(v1|v2)"), 
                Exposure = str_extract(MWAS_grp, "\\w+(?=_(1m|3m|6m|1y|cpt)_)"),
                Window = str_extract(MWAS_grp, "(1m|3m|6m|1y|cpt)")) -> XtoM_meta.list
anno.MtoY %>% 
  dplyr::select(MWAS_grp, Components) %>% 
  unique() %>% 
  dplyr::mutate(Visit = str_extract(MWAS_grp, "(v1|v2)"), 
                Outcome = str_extract(MWAS_grp, "\\w+(?=_(v1|v2))")) -> MtoY_meta.list
# pairs
XtoM_meta.list  %>% 
  dplyr::select(Visit, Exposure, Window) %>% 
  unique() %>% 
  full_join(
MtoY_meta.list  %>% 
  dplyr::select(Visit, Outcome) %>% 
  unique(),
  by = "Visit", 
  relationship = "many-to-many")  -> pairs

# 3 Run High-dimensional mediation analysis using HDMAX2 ---- 
## 3.1 individual pollutant and cross-sectional setting ---- 

# set df.v1 and df.v2 as dataframe
df.v1 %<>% 
    dplyr::mutate(across(all_of(c("AllPTBvsAllTerm", "AllPTBvsFullTerm", "SpPTBvsHealthyTerm", "SpPTBvsHealthyFullTerm",
                                  "infant_sex", "age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level")), as.numeric))
df.v2 %<>% 
    dplyr::mutate(across(all_of(c("AllPTBvsAllTerm", "AllPTBvsFullTerm", "SpPTBvsHealthyTerm", "SpPTBvsHealthyFullTerm",
                                  "infant_sex", "age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level")), as.numeric))

df.v1 %<>% 
  as.data.frame()
df.v2 %<>% 
  as.data.frame()


# 3 Run High-dimensional mediation analysis using HDMAX2 ---- 
## 3.1 individual pollutant and cross-sectional setting ---- 
pairs %>% 
  dplyr::filter(Exposure != "mixture") %>% 
  dplyr::mutate(key = str_c(Visit, Exposure, Window, Outcome, sep = "_")) -> pair_1

# function to find uniform K (number of latent PC in HDMAX2)
F_pc_K = function(i){
  # assign data
  if(pair_1$Visit[i] == "v1"){
    df = df.v1[which(!is.na(df.v1[[glue("{pair_1$Outcome[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10) 
  } else if(pair_1$Visit[i] == "v2"){
    df = df.v2[which(!is.na(df.v2[[glue("{pair_1$Outcome[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10) 
  }

  # construct M for HDMAX2
  XtoM_meta.list %>% 
    dplyr::filter(Exposure == pair_1$Exposure[i] & Window == pair_1$Window[i] & Visit == pair_1$Visit[i]) %>% 
    .$Components -> m1
  MtoY_meta.list %>% 
    dplyr::filter(Outcome == pair_1$Outcome[i] & Visit == pair_1$Visit[i]) %>% 
    .$Components -> m2

  # extract new m index
  meta.index %>% 
    dplyr::filter(Components %in% union(m1, m2)) %>% 
    .$New.M -> new.m

  M = df[, intersect(names(df), new.m)]

  # Calculate cummulative explained variance for each component
  pc = prcomp(M)

  variance = (pc$sdev^2/sum(pc$sdev^2))[1:40]

  tmp = tibble(grp = pair_1$key[i],
               PC = 1:40,
               var = variance)
  return(tmp)
}

# execute 
plt = purrr::map_dfr(1:nrow(pair_1), ~ F_pc_K(.x))
groups <- split(plt, plt$grp)

# export as source data
plt %>% 
  write.csv(glue("{work.dir}/0-Manuscript/0_Submission/2_Nat_Comm/SourceData_ext.data21.replication.csv"))

# plot
png(glue("{outpath}/2_Mediation/3_HDMAX2_K_from_PCA_2017y.png"),
    width = 6000, height = 6000, res = 300)

plot(range(plt$PC), range(plt$var, na.rm = T),
     type = "n",
     xlab = "x", ylab = "y")

lapply(seq_along(groups), function(i) {
  with(groups[[i]],
       lines(PC, var,
             type = "b",
             col = "grey",
             pch = 19,
             lwd = 2))
})
dev.off()

### according to PCA plot, we determine to choose a uniform K=10 for HDMAX2 ###
i=34
K=10
F_HDMAX2 = function(i, K){

  # assign data
  if(pair_1$Visit[i] == "v1"){
    df = df.v1[which(!is.na(df.v1[[glue("{pair_1$Outcome[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10) 
  } else if(pair_1$Visit[i] == "v2"){
    df = df.v2[which(!is.na(df.v2[[glue("{pair_1$Outcome[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10) 
  }

  # construct M for HDMAX2
  XtoM_meta.list %>% 
    dplyr::filter(Exposure == pair_1$Exposure[i] & Window == pair_1$Window[i] & Visit == pair_1$Visit[i]) %>% 
    .$Components -> m1
  MtoY_meta.list %>% 
    dplyr::filter(Outcome == pair_1$Outcome[i] & Visit == pair_1$Visit[i]) %>% 
    .$Components -> m2

  # extract new m index
  meta.index %>% 
    dplyr::filter(Components %in% union(m1, m2)) %>% 
    .$New.M -> new.m
  
  # construct M
  M = df[, intersect(new.m, colnames(df)), drop = FALSE] %>% as.matrix()
  
  # execute HDMAX2--step1
  step1 = hdmax2::run_AS(exposure = df[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]], 
                         outcome = df[[glue("{pair_1$Outcome[i]}")]], 
                         M = M, 
                         K = K, 
                         covar = df[, c("infant_sex", "age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level")] %>% 
                                  dplyr::mutate(across(everything(), as.numeric))
                        )
  # max2 p-values for mediators in step1 of HDMAX2
  p.adjust(step1$max2_pvalues, method = "BH") %>% 
    as.data.frame() %>% 
    cbind(step1$max2_pvalues %>% as.data.frame()) %>% 
    set_names(c("p_fdr", "p_raw")) -> pval.s1
  pval.s1 %>% 
    dplyr::filter(p_fdr<0.2) %>% 
    row.names() -> m

  # if less than 10 mediators were identified, we use the top 10 mediators instead
  if(length(m)<10){
    pval.s1 %>% 
      arrange(p_fdr, p_raw) %>% 
      slice(1:10) %>% 
      row.names() -> medi
  } else{
    medi = m
  }

  # step2: estimate effects 
  tryCatch(
    { # genralized linear mixed models
    step2 = hdmax2::estimate_effect(object = step1, m = M[, medi])
    }, error=function(e){})
  
  if(exists("step2")){
    step2$effects$univariate$ACME %>% 
      dplyr::filter(pval<0.05) -> hdmax2.res
    if(nrow(hdmax2.res) != 0){
      hdmax2.res %>% as_tibble() %>% 
        merge(pair_1[i, ]) %>% 
        dplyr::select(-any_of("key")) %>% 
        dplyr::mutate(n = length(medi)) %>% 
        dplyr::select(Visit, Exposure, Window, Outcome, n, feat, everything()) %>% 
        dplyr::rename(metabolites = feat) -> res
      return(res)
    } # end if hdmax2.res
  } # end if exists step2
}


# execute with K=10 (main results)----
tictoc::tic()
res.hdmax2.k10 = purrr::map2_dfr(1:nrow(pair_1),rep(10, nrow(pair_1)),  ~ F_HDMAX2(.x, .y))
tictoc::toc() # ~ 3 hours
# export
res.hdmax2.k10 %>% 
  left_join(
    meta.index %>% 
      dplyr::select(New.M, Metabolite_1) %>% 
      dplyr::rename(metabolites = "New.M") %>% unique(), 
    by = "metabolites")  %>% 
  fwrite(str_c(outpath, "/2_Mediation",
              "/3_HDMAX2_with_K10.csv"))





# execute with K=5 (sensitivity analysis results)----------
tictoc::tic()
res.hdmax2.k5 = purrr::map2_dfr(1:nrow(pair_1), rep(5, nrow(pair_1)),  ~ F_HDMAX2(.x, .y))
tictoc::toc() # ~ 3 hours
# export
res.hdmax2.k5 %>% 
  left_join(
    meta.index %>% 
      dplyr::select(New.M, Metabolite_1) %>% 
      dplyr::rename(metabolites = "New.M") %>% unique(), 
    by = "metabolites")  %>% 
  fwrite(str_c(outpath, "/2_Mediation",
              "/3_HDMAX2_with_K5.csv"))


# execute with K=15 (sensitivity analysis results)--------------
tictoc::tic()
res.hdmax2.k15 = purrr::map2_dfr(1:nrow(pair_1), rep(15, nrow(pair_1)),  ~ F_HDMAX2(.x, .y))
tictoc::toc() # ~ 3 hours
# export
res.hdmax2.k15 %>% 
  left_join(
    meta.index %>% 
      dplyr::select(New.M, Metabolite_1) %>% 
      dplyr::rename(metabolites = "New.M") %>% unique(), 
    by = "metabolites")  %>% 
  fwrite(str_c(outpath, "/2_Mediation",
              "/3_HDMAX2_with_K15.csv"))
