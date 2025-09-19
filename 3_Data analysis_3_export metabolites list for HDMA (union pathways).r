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
# create directory
if(!file.exists(str_c(outpath,"/DataAnalysis_9_HDMA"))){
  dir.create(str_c(outpath,"/DataAnalysis_9_HDMA"))
}

# 1. find overlapping pathways between XtoM and MtoY for individual pollutants----
## 1.1 individual exposure, pathways, and outcome ----
# read data ----
res_XtoM = readRDS(str_c(outpath, "/DataAnalysis_4_Pathway_analysis_XtoM/",
                        "Pathway_and_signatures_results_XtoM.rds"))
res_MtoY = readRDS(str_c(outpath, "/DataAnalysis_5_Pathway_analysis_MtoY/",
                        "Pathway_and_signatures_results_MtoY.rds"))
# have a glance at the data
res_XtoM$pathways[[1]]

### 1.1.1 find overlap pathways in different visits ---- 
# visit 1-XtoM: [1:15]
purrr::map_dfr(1:15, ~ {
  res_XtoM$pathways[[.x]] %>% 
    row.names() %>% 
    as_tibble() %>% 
    dplyr::mutate(exposure = res_XtoM$pathways %>% list.names()  %>% .[.x])
}) %>% 
  unique() -> pathways_XtoM_v1
pathways_XtoM_v1 %>% .$value %>% unique() -> xm.v1
# visit 1-MtoY: 
purrr::map_dfr(res_MtoY$pathways %>% list.names() %>% str_detect(pattern = "v1$") %>% which(), ~ {
  res_MtoY$pathways[[.x]] %>% 
    row.names() %>% 
    as_tibble() %>% 
    dplyr::mutate(outcome = res_MtoY$pathways %>% list.names()  %>% .[.x])
}) %>% 
  unique() -> pathways_MtoY_v1
pathways_MtoY_v1 %>% .$value %>% unique() -> my.v1
#find intersection
intersect(xm.v1, my.v1)
union(xm.v1, my.v1)

# visit 2-XtoM: [16:30]
purrr::map_dfr(16:30, ~ {
  res_XtoM$pathways[[.x]] %>% 
    row.names() %>% 
    as_tibble() %>% 
    dplyr::mutate(exposure = res_XtoM$pathways %>% list.names()  %>% .[.x])
}) %>% 
  unique() -> pathways_XtoM_v2
pathways_XtoM_v2 %>% .$value %>% unique() -> xm.v2
# visit 2-MtoY: 
purrr::map_dfr(res_MtoY$pathways %>% list.names() %>% str_detect(pattern = "v2$") %>% which(), ~ {
  res_MtoY$pathways[[.x]] %>% 
    row.names() %>% 
    as_tibble() %>% 
    dplyr::mutate(outcome = res_MtoY$pathways %>% list.names()  %>% .[.x])
}) %>% 
  unique() -> pathways_MtoY_v2
pathways_MtoY_v2 %>% .$value %>% unique() -> my.v2
#find intersection
intersect(xm.v2, my.v2)
union(xm.v2, my.v2)


### 1.1.2 match metabolomic signatures that matched into pathways ---- 
pos_adduct <- c("M+2ACN+H", "M+ACN+H", "M+ACN+Na", "M+H", "M+K", "M+Na")
neg_adduct <- c("M-2H", "M-H2O-H", "M-H", "M+Na-2H", "M+Cl")

# visit 1: 
# XtoM
purrr::map_dfr(1:15, ~{
  res_XtoM$features[[.x]] %>% 
    dplyr::filter(pathways  %in% union(xm.v1, my.v1)) -> tmp
  tmp %>% 
    dplyr::select(pathways, mz, time, p.value, t.value, HMDB_ID, ion.type) %>% 
    dplyr::mutate(mode = case_when(ion.type %in% pos_adduct ~ "positive",
                                   ion.type %in% neg_adduct ~ "negative"), 
                  linked.group = "exposure", 
                  group = res_XtoM$features %>% list.names() %>% .[.x])
}) %>% unique() -> tmp1
# MtoY
purrr::map_dfr(res_MtoY$pathways %>% list.names() %>% str_detect(pattern = "v1$") %>% which(), ~{
  res_MtoY$features[[.x]] %>% 
    dplyr::filter(pathways  %in% union(xm.v1, my.v1)) -> tmp
  tmp %>% 
    dplyr::select(pathways, mz, time, p.value, t.value, HMDB_ID, ion.type) %>% 
    dplyr::mutate(mode = case_when(ion.type %in% pos_adduct ~ "positive",
                                   ion.type %in% neg_adduct ~ "negative"), 
                  linked.group = "outcome", 
                  group = res_MtoY$features %>% list.names() %>% .[.x])
}) %>% unique() -> tmp2
rbind(tmp1, tmp2) %>% unique() -> pathways_and_metabolites_v1.p1

# visit 2:
# XtoM
purrr::map_dfr(16:30, ~{
  if(nrow(res_XtoM$features[[.x]]) != 0){
    res_XtoM$features[[.x]] %>% 
      dplyr::filter(pathways  %in% union(xm.v2, my.v2)) -> tmp
    tmp %>% 
      dplyr::select(pathways, mz, time, p.value, t.value, HMDB_ID, ion.type) %>% 
      dplyr::mutate(mode = case_when(ion.type %in% pos_adduct ~ "positive",
                                     ion.type %in% neg_adduct ~ "negative"), 
                    linked.group = "exposure", 
                    group = res_XtoM$features %>% list.names() %>% .[.x])
  }
}) %>% unique() -> tmp1
# MtoY
purrr::map_dfr(res_MtoY$pathways %>% list.names() %>% str_detect(pattern = "v2$") %>% which(), ~{
   if(nrow(res_MtoY$features[[.x]]) != 0){
      res_MtoY$features[[.x]] %>% 
        dplyr::filter(pathways  %in% union(xm.v2, my.v2)) -> tmp
      tmp %>% 
        dplyr::select(pathways, mz, time, p.value, t.value, HMDB_ID, ion.type) %>% 
        dplyr::mutate(mode = case_when(ion.type %in% pos_adduct ~ "positive",
                                       ion.type %in% neg_adduct ~ "negative"), 
                      linked.group = "outcome", 
                      group = res_MtoY$features %>% list.names() %>% .[.x])
   }
}) %>% unique() -> tmp2
rbind(tmp1, tmp2) %>% unique() -> pathways_and_metabolites_v2.p1


## 1.2 mixture exposure, pathways, and outcome ----
# read data ----
res_mix = readRDS(str_c(outpath, "/DataAnalysis_4_Pathway_analysis_XtoM/Mixture_analysis_qgcomp/",
                        "Pathway_and_signatures_results_XtoM_mixture.rds"))

### 1.2.1 find overlap pathways in different visits ---- 
# visit 1-XtoM:
purrr::map_dfr(res_mix$pathways %>% list.names() %>% str_detect(pattern = "v1$") %>% which(), ~ {
  res_mix$pathways[[.x]] %>% 
    row.names() %>% 
    as_tibble() %>% 
    dplyr::mutate(exposure = res_mix$pathways %>% list.names()  %>% .[.x])
}) %>% 
  unique() -> pathways_XtoM_v1
pathways_XtoM_v1 %>% .$value %>% unique() -> xm.v1

# visit 1-MtoY: ------------------------
purrr::map_dfr(res_MtoY$pathways %>% list.names() %>% str_detect(pattern = "v1$") %>% which(), ~ {
  res_MtoY$pathways[[.x]] %>% 
    row.names() %>% 
    as_tibble() %>% 
    dplyr::mutate(outcome = res_MtoY$pathways %>% list.names()  %>% .[.x])
}) %>% 
  unique() -> pathways_MtoY_v1
pathways_MtoY_v1 %>% .$value %>% unique() -> my.v1

#find intersection
intersect(xm.v1, my.v1)
union(xm.v1, my.v1)

# visit 2-XtoM:
purrr::map_dfr(res_mix$pathways %>% list.names() %>% str_detect(pattern = "v2$") %>% which(), ~ {
  res_mix$pathways[[.x]] %>% 
    row.names() %>% 
    as_tibble() %>% 
    dplyr::mutate(exposure = res_mix$pathways %>% list.names()  %>% .[.x])
}) %>% 
  unique() -> pathways_XtoM_v2
pathways_XtoM_v2 %>% .$value %>% unique() -> xm.v2
# visit 2-MtoY:
purrr::map_dfr(res_MtoY$pathways %>% list.names() %>% str_detect(pattern = "v2$") %>% which(), ~ {
  res_MtoY$pathways[[.x]] %>% 
    row.names() %>% 
    as_tibble() %>% 
    dplyr::mutate(outcome = res_MtoY$pathways %>% list.names()  %>% .[.x])
}) %>% 
  unique() -> pathways_MtoY_v2
pathways_MtoY_v2 %>% .$value %>% unique() -> my.v2
#find intersection
intersect(xm.v2, my.v2)
union(xm.v2, my.v2)


### 1.2.2 match metabolomic signatures that matched into pathways ---- 
pos_adduct <- c("M+2ACN+H", "M+ACN+H", "M+ACN+Na", "M+H", "M+K", "M+Na")
neg_adduct <- c("M-2H", "M-H2O-H", "M-H", "M+Na-2H", "M+Cl")

# visit 1: 
# XtoM
purrr::map_dfr(res_mix$pathways %>% list.names() %>% str_detect(pattern = "v1$") %>% which(), ~{
  res_mix$features[[.x]] %>% 
    dplyr::filter(pathways  %in% union(xm.v1, my.v1)) -> tmp
  tmp %>% 
    dplyr::select(pathways, mz, time, p.value, t.value, HMDB_ID, ion.type) %>% 
    dplyr::mutate(mode = case_when(ion.type %in% pos_adduct ~ "positive",
                                   ion.type %in% neg_adduct ~ "negative"), 
                  linked.group = "exposure", 
                  group = res_mix$features %>% list.names() %>% .[.x])
}) %>% unique() -> tmp1
# MtoY
purrr::map_dfr(res_MtoY$pathways %>% list.names() %>% str_detect(pattern = "v1$") %>% which(), ~{
  res_MtoY$features[[.x]] %>% 
    dplyr::filter(pathways  %in% union(xm.v1, my.v1)) -> tmp
  tmp %>% 
    dplyr::select(pathways, mz, time, p.value, t.value, HMDB_ID, ion.type) %>% 
    dplyr::mutate(mode = case_when(ion.type %in% pos_adduct ~ "positive",
                                   ion.type %in% neg_adduct ~ "negative"), 
                  linked.group = "outcome", 
                  group = res_MtoY$features %>% list.names() %>% .[.x])
}) %>% unique() -> tmp2
rbind(tmp1, tmp2) %>% unique() -> pathways_and_metabolites_v1.p2

# visit 2:
# XtoM
purrr::map_dfr(res_mix$pathways %>% list.names() %>% str_detect(pattern = "v2$") %>% which(), ~{
  if(nrow(res_mix$features[[.x]]) != 0){
    res_mix$features[[.x]] %>% 
      dplyr::filter(pathways  %in% union(xm.v2, my.v2)) -> tmp
    tmp %>% 
      dplyr::select(pathways, mz, time, p.value, t.value, HMDB_ID, ion.type) %>% 
      dplyr::mutate(mode = case_when(ion.type %in% pos_adduct ~ "positive",
                                     ion.type %in% neg_adduct ~ "negative"), 
                    linked.group = "exposure", 
                    group = res_mix$features %>% list.names() %>% .[.x])
  }
}) %>% unique() -> tmp1
# MtoY
purrr::map_dfr(res_MtoY$pathways %>% list.names() %>% str_detect(pattern = "v2$") %>% which(), ~{
   if(nrow(res_MtoY$features[[.x]]) != 0){
      res_MtoY$features[[.x]] %>% 
        dplyr::filter(pathways  %in% union(xm.v2, my.v2)) -> tmp
      tmp %>% 
        dplyr::select(pathways, mz, time, p.value, t.value, HMDB_ID, ion.type) %>% 
        dplyr::mutate(mode = case_when(ion.type %in% pos_adduct ~ "positive",
                                       ion.type %in% neg_adduct ~ "negative"), 
                      linked.group = "outcome", 
                      group = res_MtoY$features %>% list.names() %>% .[.x])
   }
}) %>% unique() -> tmp2
rbind(tmp1, tmp2) %>% unique() -> pathways_and_metabolites_v2.p2

# 1.3 combine individual and mixture exposure ----
# visit 1:
map_dfc(pathways_and_metabolites_v1.p1, ~ unlist(.x)) -> pathways_and_metabolites_v1.p1
map_dfc(pathways_and_metabolites_v1.p2, ~ unlist(.x)) -> pathways_and_metabolites_v1.p2
pathways_and_metabolites_v1.p1 %>% 
  rbind(pathways_and_metabolites_v1.p2) %>% unique() -> pathways_and_metabolites_v1
# visit 2: 
map_dfc(pathways_and_metabolites_v2.p1, ~ unlist(.x)) -> pathways_and_metabolites_v2.p1
map_dfc(pathways_and_metabolites_v2.p2, ~ unlist(.x)) -> pathways_and_metabolites_v2.p2
pathways_and_metabolites_v2.p1 %>% 
  rbind(pathways_and_metabolites_v2.p2) %>% unique() -> pathways_and_metabolites_v2

# 1.4 metabolomic signature annotation ---------------------
fread(str_c(outpath, "/Met2020_mean.triplicate_log2.transformed_C18.csv"))  %>% 
    .[, 2:11] -> c18_info
c18_info %<>%
  dplyr::mutate(mid = str_c("V",row_number()))
fread(str_c(outpath, "/Met2020_mean.triplicate_log2.transformed_hilic.csv"))  %>% 
    .[, 2:11] -> hilic_info
hilic_info %<>%
  dplyr::mutate(mid = str_c("V",row_number()))

fread(str_c(inpath, "/c18 total_confirmed.csv")) -> c18_cfm #neg
fread(str_c(inpath, "/Hilic total_confirmed.csv")) -> hilic_cfm #pos

# visit 1:
# negative mode (c18)
pathways_and_metabolites_v1 %>% 
  dplyr::filter(mode == "negative") %>% 
  dplyr::left_join(c18_info, by = c("mz", "time")) %>% 
  dplyr::select(mz, time, p.value, t.value, mid, mode, linked.group, group, pathways) %>% 
  unique() -> neg
ovlp.neg = xMSanalyzer::find.Overlapping.mzs(
            neg[ ,1:2], 
            map_dfc(c18_cfm[, 5:6] , ~as.numeric(.x)),
            mz.thresh = 10, 
            # time.thresh = 60, we usually don't use this, since rt would be influenced by various external conditions
            alignment.tool = 'apLCMS')
if(nrow(ovlp.neg) == 0) {
  print(str_c("NO authentic metabolites that matched with union pathways have been annotated for negative mode in visit 1 !"))
  neg.ant = data.table()
} else {
  neg[ovlp.neg$index.A,] %>% 
    cbind(
    c18_cfm[ovlp.neg$index.B, c(5, 6, 3, 4, 2)] %>% 
      set_names(c("mz_confirm", "rt_confirm", "HMDB_monoisotopic_mass", "Adduct", "Metabolite_name"))
    ) -> neg.ant
}
# positive mode (hilic)
pathways_and_metabolites_v1 %>% 
  dplyr::filter(mode == "positive") %>% 
  dplyr::left_join(hilic_info, by = c("mz", "time")) %>% 
  dplyr::select(mz, time, p.value, t.value, mid, mode, linked.group, group, pathways) %>% 
  unique() -> pos
ovlp.pos = xMSanalyzer::find.Overlapping.mzs(
            pos[ ,1:2], 
            map_dfc(hilic_cfm[, 5:6] , ~as.numeric(.x)),
            mz.thresh = 10, 
            # time.thresh = 60, we usually don't use this, since rt would be influenced by various external conditions
            alignment.tool = 'apLCMS')
if(nrow(ovlp.pos) == 0) {
  print(str_c("NO authentic metabolites that matched with union pathways have been annotated for positive mode in visit 1 !"))
  pos.ant = data.table()
} else {
  pos[ovlp.pos$index.A,] %>% 
    cbind(
    hilic_cfm[ovlp.pos$index.B, c(5, 6, 3, 4, 2)] %>% 
      set_names(c("mz_confirm", "rt_confirm", "HMDB_monoisotopic_mass", "Adduct", "Metabolite_name"))
    ) -> pos.ant
}
# combine negative and positive results together
rbind(neg.ant, pos.ant) -> ant.v1 
ant.v1$pathways %>% unique() %>% sort()
# export
ant.v1 %>% 
  dplyr::mutate(pathways = str_replace_all(pathways, "glycosphingolipid biosynthesis - globoseries", "glycosphingolipid biosynthesis"), 
                pathways = str_replace_all(pathways, "phosphatidylcholine biosynthesis pc", "phosphatidylcholine biosynthesis"), 
                pathways = str_replace_all(pathways, "cardiolipin biosynthesis cl", "cardiolipin biosynthesis")) %>%   
  fwrite(str_c(outpath,"/DataAnalysis_9_HDMA/",
               "Annotated_metabolites_wthin_union_pathways_v1.csv"))

# visit 2:
# negative mode (c18)----
pathways_and_metabolites_v2 %>% 
  dplyr::filter(mode == "negative") %>% 
  dplyr::left_join(c18_info, by = c("mz", "time")) %>% 
  dplyr::select(mz, time, p.value, t.value, mid, mode, linked.group, group, pathways) %>% 
  unique() -> neg
ovlp.neg = xMSanalyzer::find.Overlapping.mzs(
            neg[ ,1:2], 
            map_dfc(c18_cfm[, 5:6] , ~as.numeric(.x)),
            mz.thresh = 10, 
            # time.thresh = 60, we usually don't use this, since rt would be influenced by various external conditions
            alignment.tool = 'apLCMS')
if(nrow(ovlp.neg) == 0) {
  print(str_c("NO authentic metabolites that matched with union pathways have been annotated for negative mode in visit 2 !"))
  neg.ant = data.table()
} else {
  neg[ovlp.neg$index.A,] %>% 
    cbind(
    c18_cfm[ovlp.neg$index.B, c(5, 6, 3, 4, 2)] %>% 
      set_names(c("mz_confirm", "rt_confirm", "HMDB_monoisotopic_mass", "Adduct", "Metabolite_name"))
    ) -> neg.ant
}
# positive mode (hilic)----
pathways_and_metabolites_v2 %>% 
  dplyr::filter(mode == "positive") %>% 
  dplyr::left_join(hilic_info, by = c("mz", "time")) %>% 
  dplyr::select(mz, time, p.value, t.value, mid, mode, linked.group, group, pathways) %>% 
  unique() -> pos
ovlp.pos = xMSanalyzer::find.Overlapping.mzs(
            pos[ ,1:2], 
            map_dfc(hilic_cfm[, 5:6] , ~as.numeric(.x)),
            mz.thresh = 10, 
            # time.thresh = 60, we usually don't use this, since rt would be influenced by various external conditions
            alignment.tool = 'apLCMS')
if(nrow(ovlp.pos) == 0) {
  print(str_c("NO authentic metabolites that matched with union pathways have been annotated for positive mode in visit 2 !"))
  pos.ant = data.table()
} else {
  pos[ovlp.pos$index.A,] %>% 
    cbind(
    hilic_cfm[ovlp.pos$index.B, c(5, 6, 3, 4, 2)] %>% 
      set_names(c("mz_confirm", "rt_confirm", "HMDB_monoisotopic_mass", "Adduct", "Metabolite_name"))
    ) -> pos.ant
}
# combine negative and positive results together
rbind(neg.ant, pos.ant) -> ant.v2
ant.v2$pathways %>% unique() %>% sort()
# export
ant.v2 %>% 
  dplyr::mutate(pathways = str_replace_all(pathways, "ascorbate (vitamin c) and aldarate metabolism", "ascorbate and aldarate metabolism"), 
                pathways = str_replace_all(pathways, "citrate cycle (tca cycle)", "citric acid cycle"),
                pathways = str_replace_all(pathways, "tca cycle", "citric acid cycle"),
                pathways = str_replace_all(pathways, "urea cycle/amino group metabolism", "urea cycle"),
                pathways = str_replace_all(pathways, "cardiolipin biosynthesis cl", "cardiolipin biosynthesis"), 
                pathways = str_replace_all(pathways, "phosphatidylcholine biosynthesis pc", "phosphatidylcholine biosynthesis")) %>%   
  fwrite(str_c(outpath,"/DataAnalysis_9_HDMA/",
               "Annotated_metabolites_wthin_union_pathways_v2.csv"))
pathways_and_metabolites_v2 %>% 
  dplyr::mutate(pathways_new = str_replace_all(pathways, "ascorbate (vitamin c) and aldarate metabolism", "ascorbate and aldarate metabolism"), 
                pathways_new = str_replace_all(pathways, "citrate cycle (tca cycle)", "citric acid cycle"),
                pathways_new = str_replace_all(pathways, "tca cycle", "citric acid cycle"),
                pathways_new = str_replace_all(pathways, "urea cycle/amino group metabolism", "urea cycle"),
                pathways_new = str_replace_all(pathways, "cardiolipin biosynthesis cl", "cardiolipin biosynthesis"), 
                pathways_new = str_replace_all(pathways, "phosphatidylcholine biosynthesis pc", "phosphatidylcholine biosynthesis"))

# check numbers: metabolites before annotation
pathways_and_metabolites_v1 %>% 
  dplyr::select(mz, time, mode) %>% unique() %>% nrow() # 408
pathways_and_metabolites_v2 %>% 
  dplyr::select(mz, time, mode) %>% unique() %>% nrow() # 408


# check numbers: metabolites after annotation
ant.v1 %>% 
  dplyr::select(mz, time, mid, mode) %>% unique() %>% nrow() # 66
ant.v2 %>% 
  dplyr::select(mz, time, mid, mode) %>% unique() %>% nrow() # 76

ant.v1 %>% 
  dplyr::select(mz, time, mid, mode) %>% unique() %>% rbind(
ant.v2 %>% 
  dplyr::select(mz, time, mid, mode) %>% unique()) %>% unique() %>% nrow()

# 1.5 export for confirmation step using mzMine ------
ant.v1 %>% 
  dplyr::select(mz, time, mid, mode) %>% unique() %>% rbind(
ant.v2 %>% 
  dplyr::select(mz, time, mid, mode) %>% unique()) %>% unique()  %>% 
  arrange(mode, mz, time) %>% 
  fwrite(str_c(outpath,"/DataAnalysis_9_HDMA/",
               "0_Metabolites_to_be_confirmed_with_mzMine_union.csv"))

# check numbers: pathways
ant.v1 %>% 
  dplyr::select(mz, time, mid, mode) %>% unique() %>%
  left_join(pathways_and_metabolites_v1 %>% 
            dplyr::select(mz, time, mode, pathways) %>% unique(), 
            by = c("mz", "time", "mode")) %>% 
  .$pathways %>% unique() %>% length() # 88
ant.v2 %>% 
  dplyr::select(mz, time, mid, mode) %>% unique() %>%
  left_join(pathways_and_metabolites_v2 %>% 
            dplyr::select(mz, time, mode, pathways) %>% unique(), 
            by = c("mz", "time", "mode")) %>% 
  .$pathways %>% unique() %>% length() # 81

# 1.6 export file for further HDMA (to be merged with metabolites that confirmed with mzMine) --------
pathways_and_metabolites_v1 %>% 
  fwrite(str_c(outpath,"/DataAnalysis_9_HDMA/",
               "Full_Union_pathways_and_metabolites(not annotated)_v1.csv"))
pathways_and_metabolites_v2 %>% 
  fwrite(str_c(outpath,"/DataAnalysis_9_HDMA/",
               "Full_Union_pathways_and_metabolites(not annotated)_v2.csv"))

pathways_and_metabolites_v1$pathways %>% unique()

# extract metabolites that are not confirmed with mzMine yet
df.2 =  fread(str_c(outpath,"/DataAnalysis_9_HDMA",
               "/0_Metabolites_to_be_confirmed_with_mzMine_union.csv"))
df = readxl::read_xlsx(str_c(outpath,"/@_mzMine", 
          "/Part_1_Metabolite_Signatures_for_mzMine_new.xlsx")) 
df.3 =  fread(str_c(outpath,"/DataAnalysis_8_PairwiseMediation/",
               "/Metabolite_Signatures_for_mzMine_update_mixture.csv"))

df %>% dplyr::select(mz, time, Components, Mode) %>% 
  rbind(df.3 %>% dplyr::select(mz, time, Components, Mode)) %>% 
  dplyr::mutate(flag = 1)  %>% 
  unique() -> df # a total of 87 candidate annotated metabolites in traditional MITM workflow


df.2 %>% 
  set_names(c("mz", "time", "Components", "Mode")) %>%
  dplyr::mutate(Mode = case_when(Mode == "positive" ~ "Positive",
                                 Mode == "negative" ~ "Negative")) %>%
  unique() %>% # a total of 145 candidate annotated metabolites in pathwaty_oriented workflow
  left_join(df, 
    by = c("mz", "time", "Components", "Mode")) %>% 
  dplyr::filter(is.na(flag)) %>% # 98 candidates (68%, 98/145) that not identified in traditional MITM workflow !
  fwrite(str_c(outpath,"/DataAnalysis_9_HDMA", 
          "/0_Metabolites_to_be_confirmed_with_mzMine_union_unique_subset_for_HDMA.csv"))
