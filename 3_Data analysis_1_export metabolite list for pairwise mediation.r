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
               "statmod"
               )

# set work directory----------
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs")

# find overlap metabolites as mediators for mediation analysis----
# Create output folder for meet-in-the-middle approach
if(!file.exists(str_c(outpath,"/DataAnalysis_8_PairwiseMediation"))){
  dir.create(str_c(outpath,"/DataAnalysis_8_PairwiseMediation"))
}

# visit-1
fread(str_c(outpath,"/DataAnalysis_6_Metabolite_annotation_XtoM", 
              "/Annotated_metabolites_XtoM_thresholds_mz10ppm_rawp0.05.csv")) %>% 
  dplyr::filter(Visit == "v1") %>% 
  dplyr::select(mz, time, Components, Mode) %>% unique() -> m.XtoM
fread(str_c(outpath,"/DataAnalysis_7_Metabolite_annotation_MtoY", 
              "/Annotated_metabolites_MtoY_thresholds_mz10ppm_rawp0.05.csv")) %>% 
  dplyr::filter(Visit == "v1") %>%           
  dplyr::select(mz, time, Components, Mode) %>% unique() -> m.MtoY
m.XtoM %>% 
  dplyr::mutate(XtoM = 1) %>% 
  full_join(m.MtoY %>% dplyr::mutate(MtoY = 1), by = c("mz", "time", "Components", "Mode")) %>%
  dplyr::filter(XtoM == 1 & MtoY == 1) -> intersect.v1 
fread(str_c(outpath,"/DataAnalysis_6_Metabolite_annotation_XtoM", 
              "/Annotated_metabolites_XtoM_thresholds_mz10ppm_rawp0.05.csv"))  %>% 
  dplyr::filter(Visit == "v1") %>% 
  left_join(intersect.v1, by = c("mz", "time", "Components", "Mode")) %>% 
  dplyr::filter(!is.na(XtoM) & !is.na(MtoY)) %>%
  fwrite(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
          "/Candidate_mediators_XtoM_v1.csv"))
fread(str_c(outpath,"/DataAnalysis_7_Metabolite_annotation_MtoY", 
              "/Annotated_metabolites_MtoY_thresholds_mz10ppm_rawp0.05.csv"))  %>% 
  dplyr::filter(Visit == "v1") %>% 
  left_join(intersect.v1, by = c("mz", "time", "Components", "Mode")) %>% 
  dplyr::filter(!is.na(XtoM) & !is.na(MtoY)) %>% 
  fwrite(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
          "/Candidate_mediators_MtoY_v1.csv"))

# visit-2
fread(str_c(outpath,"/DataAnalysis_6_Metabolite_annotation_XtoM", 
              "/Annotated_metabolites_XtoM_thresholds_mz10ppm_rawp0.05.csv")) %>% 
  dplyr::filter(Visit == "v2") %>% 
  dplyr::select(mz, time, Components, Mode) %>% unique() -> m.XtoM
fread(str_c(outpath,"/DataAnalysis_7_Metabolite_annotation_MtoY", 
              "/Annotated_metabolites_MtoY_thresholds_mz10ppm_rawp0.05.csv")) %>% 
  dplyr::filter(Visit == "v2") %>%           
  dplyr::select(mz, time, Components, Mode) %>% unique() -> m.MtoY
m.XtoM %>% 
  dplyr::mutate(XtoM = 1) %>% 
  full_join(m.MtoY %>% dplyr::mutate(MtoY = 1), by = c("mz", "time", "Components", "Mode")) %>% 
  dplyr::filter(XtoM == 1 & MtoY == 1) -> intersect.v2 
fread(str_c(outpath,"/DataAnalysis_6_Metabolite_annotation_XtoM", 
              "/Annotated_metabolites_XtoM_thresholds_mz10ppm_rawp0.05.csv"))  %>% 
  dplyr::filter(Visit == "v2") %>% 
  left_join(intersect.v2, by = c("mz", "time", "Components", "Mode")) %>% 
  dplyr::filter(!is.na(XtoM) & !is.na(MtoY)) %>% 
  fwrite(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
          "/Candidate_mediators_XtoM_v2.csv"))
fread(str_c(outpath,"/DataAnalysis_7_Metabolite_annotation_MtoY", 
              "/Annotated_metabolites_MtoY_thresholds_mz10ppm_rawp0.05.csv"))  %>% 
  dplyr::filter(Visit == "v2") %>% 
  left_join(intersect.v2, by = c("mz", "time", "Components", "Mode")) %>% 
  dplyr::filter(!is.na(XtoM) & !is.na(MtoY))  %>% 
  fwrite(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
          "/Candidate_mediators_MtoY_v2.csv"))

## export files for mzMine ----
# MtoY
fread(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
          "/Candidate_mediators_MtoY_v1.csv")) -> visit1
fread(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
          "/Candidate_mediators_MtoY_v2.csv")) -> visit2
visit1 %>% 
    dplyr::select(mz, time, Components, mz_confirm, rt_confirm, 
                  HMDB_monoisotopic_mass, Metabolite_name, Mode) %>% 
  rbind(visit2 %>% 
    dplyr::select(mz, time, Components, mz_confirm, rt_confirm, 
                  HMDB_monoisotopic_mass, Metabolite_name, Mode)) %>%  
  unique() -> tmp1
tmp1 %<>% 
  group_by(mz, time, Components, Mode) %>%
  dplyr::select(mz, time, Components, Mode, Metabolite_name) %>% 
  dplyr::mutate(nmeta = row_number()) %>% 
  ungroup() %>% 
  pivot_wider(names_from = nmeta, values_from = Metabolite_name, names_prefix = "Metabolite_")

# XtoM
fread(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
          "/Candidate_mediators_XtoM_v1.csv")) -> visit1
fread(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
          "/Candidate_mediators_XtoM_v2.csv")) -> visit2
visit1 %>% 
    dplyr::select(mz, time, Components, mz_confirm, rt_confirm, 
                  HMDB_monoisotopic_mass, Metabolite_name, Mode) %>% 
  rbind(visit2 %>% 
    dplyr::select(mz, time, Components, mz_confirm, rt_confirm, 
                  HMDB_monoisotopic_mass, Metabolite_name, Mode)) %>%  
  unique() -> tmp2 
tmp2 %<>% 
  group_by(mz, time, Components, Mode) %>%
  dplyr::select(mz, time, Components, Mode, Metabolite_name) %>% 
  dplyr::mutate(nmeta = row_number()) %>% 
  ungroup() %>% 
  pivot_wider(names_from = nmeta, values_from = Metabolite_name, names_prefix = "Metabolite_")

#merge
rbind(tmp1, tmp2) %>% unique() -> tmp3

# save file
tmp3 %>% 
  dplyr::select(mz, time,  Components, Mode, everything()) %>% 
  dplyr::arrange(Mode, mz, time,  Components) %>% 
  fwrite(str_c(outpath,"/DataAnalysis_8_PairwiseMediation", 
          "/0_Metabolite_Signatures_for_mzMine_Both_individual_and_mixture_pollutants.csv"))
tmp3$mz %>% unique %>% length()

