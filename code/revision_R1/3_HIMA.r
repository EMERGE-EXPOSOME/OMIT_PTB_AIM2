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

# In this final HDMA analysis (hima), we will use the annotated metabolites (Level-2) that significantly associated with either TRAP or PTB
# 1. read annotated metabolites -----------
# 1.1 XtoM
anno.XtoM = fread(str_c(outpath, "/DataAnalysis_6_Metabolite_annotation_XtoM", 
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

# 1.2 MtoY
anno.MtoY = fread(str_c(outpath, "/DataAnalysis_7_Metabolite_annotation_MtoY", 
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

# 1.3 combine XtoM and MtoY to extract total list of annotated metabolites to be extracted from separate datasets
anno.XtoM %>% 
  dplyr::select(mz, time, Components, Visit, Metabolite_1) %>% 
  unique() -> p1
anno.MtoY %>% 
  dplyr::select(mz, time, Components, Visit, Metabolite_1) %>% 
  unique() -> p2
# combine
rbind(p1, p2) %>% unique() -> lst

lst %>% 
  writexl::write_xlsx(glue("{outpath}/1_Internal_validation/0_Met2020_metabolites_to_be_validated_HDMA.xlsx"))

## 2 extract metabolite in datasets ----
load(str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome", 
                          "/!Data_for_DataAnalysis_4.rdata"))
ls()

# extract metabolites from c18 and hilic datasets of visit-1 and visit-2
df1 = df_c18.1[, 1:128] # main dataset for visit1
df2 = df_c18.2[, 1:128] # main dataset for visit2

# extract metabolites of visit-1
# c18
lst %>% 
  dplyr::filter(Visit == "v1" & str_detect(Components, "c")) %>% 
  dplyr::mutate(Components = str_replace(Components, "c", "V")) %>%
  .$Components -> tmp.lst
tmp.lst2 = str_replace(tmp.lst, "V", "c")
df_c18.1 %>% 
  dplyr::select(all_of(tmp.lst)) %>% 
  set_names(tmp.lst2) -> c18.1
# hilic
lst %>% 
  dplyr::filter(Visit == "v1" & str_detect(Components, "h")) %>% 
  dplyr::mutate(Components = str_replace(Components, "h", "V")) %>%
  .$Components -> tmp.lst
tmp.lst2 = str_replace(tmp.lst, "V", "h")
df_hilic.1 %>% 
  dplyr::select(all_of(tmp.lst)) %>% 
  set_names(tmp.lst2) -> hilic.1
# combine
df1 %<>% 
  cbind(c18.1, hilic.1)

# extract metabolites of visit-2
# c18
lst %>% 
  dplyr::filter(Visit == "v2" & str_detect(Components, "c")) %>% 
  dplyr::mutate(Components = str_replace(Components, "c", "V")) %>%
  .$Components -> tmp.lst
tmp.lst2 = str_replace(tmp.lst, "V", "c")
df_c18.2 %>% 
  dplyr::select(all_of(tmp.lst)) %>% 
  set_names(tmp.lst2) -> c18.2
# hilic
lst %>% 
  dplyr::filter(Visit == "v2" & str_detect(Components, "h")) %>% 
  dplyr::mutate(Components = str_replace(Components, "h", "V")) %>%
  .$Components -> tmp.lst
tmp.lst2 = str_replace(tmp.lst, "V", "h")
df_hilic.2 %>% 
  dplyr::select(all_of(tmp.lst)) %>% 
  set_names(tmp.lst2) -> hilic.2
# combine
df2 %<>% 
  cbind(c18.2, hilic.2)



## 3 HDMA (hima) ----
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

# 3 Run High-dimensional mediation analysis using HIMA ---- 
## 3.1 individual pollutant and cross-sectional setting ---- 
pairs  %>% 
  dplyr::filter(Exposure != "mixture") -> pair_1

# i=4
# colnames(df)
F_hima = function(i){

  # assign data
  if(pair_1$Visit[i] == "v1"){
    df = df1[which(!is.na(df1[[glue("{pair_1$Outcome[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp1_wk.10) 
  } else if(pair_1$Visit[i] == "v2"){
    df = df2[which(!is.na(df2[[glue("{pair_1$Outcome[i]}")]])),] %>% 
      dplyr::rename(gasamp_wk.10 = gasamp2_wk.10) 
  }

  # construct M for HIMA
  XtoM_meta.list %>% 
    dplyr::filter(Exposure == pair_1$Exposure[i] & Window == pair_1$Window[i] & Visit == pair_1$Visit[i]) %>% 
    .$Components -> m1
  MtoY_meta.list %>% 
    dplyr::filter(Outcome == pair_1$Outcome[i] & Visit == pair_1$Visit[i]) %>% 
    .$Components -> m2
  M = df[, union(m1, m2)]
  
  # execute HIMA
  if(pair_1$Outcome[i] == "birthga"){
    hima.fit = hima_classic(
      X = df[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]], 
      M = M, 
      Y = df[[glue("{pair_1$Outcome[i]}")]],
      COV.XM = df[, c("infant_sex", "age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level")] %>% 
                dplyr::mutate(across(everything(), as.numeric)), 
      COV.MY = df[, c("infant_sex", "age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level")] %>% 
                dplyr::mutate(across(everything(), as.numeric)),
      Y.type = "continuous",
      M.type = "gaussian",
      penalty = "MCP", 
      scale = TRUE
    )

  } else if(pair_1$Outcome[i] != "birthga"){
    hima.fit = hima_classic(
      X = df[[glue("{pair_1$Exposure[i]}_avg_{pair_1$Window[i]}")]], 
      M = M, 
      Y = df[[glue("{pair_1$Outcome[i]}")]],
      COV.XM = df[, c("infant_sex", "age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level")] %>% 
                dplyr::mutate(across(everything(), as.numeric)), 
      COV.MY = df[, c("infant_sex", "age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level")] %>% 
                dplyr::mutate(across(everything(), as.numeric)),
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
      merge(pair_1[i, ]) %>% 
      dplyr::select(-any_of("Index")) %>% 
      dplyr::mutate(n = ncol(M)) %>% 
      dplyr::select(Visit, Exposure, Window, Outcome, n, metabolites, everything()) %>% 
      dplyr::rename(r.imp = "rimp", p.Bonferroni = "pmax") -> hima.result
      return(hima.result)
  }
}

# execute 
Final.hima = purrr::map_dfr(1:nrow(pair_1), ~ F_hima(.x))

Final.hima %>% 
  left_join(
    lst %>% 
      dplyr::select(Components, Metabolite_1) %>% 
      dplyr::rename(metabolites = Components) %>% unique(), 
    by = "metabolites")  %>% 
  fwrite(str_c(outpath, "/0_Appeal/2_Mediation",
              "/2_HIMA.csv"))

