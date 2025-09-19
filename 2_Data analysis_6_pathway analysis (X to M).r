rm(list=(ls()))
# 1- Prepare steps -------------------------------------
# load package ---------
pacman::p_load("readxl",
               "writexl",
               "purrr",
               "furrr",
               "lubridate", 
               "dplyr", 
               "magrittr",
               "stringr", 
               "rlist", 
               "tidyverse", 
               "tableone", 
               "gghalves", 
               "ddpcr",
               "glue", 
               "qgcomp", 
               "data.table", 
               "lme4", 
               "lmerTest", 
               "statmod", 
               "R6", 
			         "tictoc", 
               "metapone", 
               "kableExtra", 
               "RColorBrewer", 
               "ggtext")

# set work directory----------
getwd()
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs")

packageVersion("metapone")
# 2-metapone for individual air pollution and metabolome----

# prepare pa and hmdbCompMZ datasets for metapone----
pa<-readRDS(str_c(getwd(), 
                  "/4_TMP_metapone_and_pathway_analysis", 
                  "/pa_human.rds"))
pa %>% as_tibble()
# View(pa)
data("hmdbCompMZ")
pa<-pa %>% filter(flag==1) # level-1 list

# set parameters----
pos_adduct <- c("M+2ACN+H", "M+ACN+H", "M+ACN+Na", "M+H", "M+K", "M+Na")
neg_adduct <- c("M-2H", "M-H2O-H", "M-H", "M+Na-2H", "M+Cl")
p_thres <- 0.05  # raw p value into metapone, and we will use adjusted p values in metapone results for display?
n_permu <- 1000

# Initial res to store metapone results----
res_mtp <- R6::R6Class(
  "res",
  lock_class = FALSE,
  lock_objects = FALSE
)

# get list files to be performed using metapone----
res1 = readRDS(str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome", 
                       "/MWAS_AirPollution_Metabolome_visit1.rds"))
res1 %>% ls()
res2 = readRDS(str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome", 
                       "/MWAS_AirPollution_Metabolome_visit2.rds"))
res2 %>% ls()
res12 = readRDS(str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome", 
                       "/MWAS_AirPollution_Metabolome_visit1plus2.rds"))

# glance
res12 %>% ls()

res1[[1]][["c18"]]
res2[[1]][["c18"]]
res12[[1]][["c18"]]

# import untargeted metabolomic mz and retention time information----
fread(str_c(outpath, "/Met2020_mean.triplicate_log2.transformed_C18.csv"))  %>% 
    .[, 2:11] -> c18_info
fread(str_c(outpath, "/Met2020_mean.triplicate_log2.transformed_hilic.csv"))  %>% 
    .[, 2:11] -> hilic_info

# FUNCTION to execute metapone for listed files----
F_metapone = function(
  visit = "1", 
  grp_name = "PM25_avg_1y"){
  
  # assign data
  switch(visit, 
    "1"={
      res = res1
    }, 
    "2"={
      res = res2
    })
  # import data----
  # c18
  res[[grp_name]][["c18"]] %>% 
    dplyr::filter(!is.na(Components)) %>% 
    dplyr::mutate(mid = as.numeric(str_extract(Components, "(?<=V)\\d+")))  -> test
  c18_info %>% 
    dplyr::mutate(mid = row_number()) %>% 
    full_join(test, by = "mid") %>% 
    dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH")) %>% 
    dplyr::select(mz, time, Pvalue_a, t_a, P_fdr) -> neg
  # hilic
  res[[grp_name]][["hilic"]]  %>% 
    dplyr::filter(!is.na(Components)) %>% 
    dplyr::mutate(mid = as.numeric(str_extract(Components, "(?<=V)\\d+"))) -> test
  hilic_info %>% 
    dplyr::mutate(mid = row_number()) %>% 
    full_join(test, by = "mid") %>% 
    dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH")) %>% 
    dplyr::select(mz, time, Pvalue_a, t_a, P_fdr) -> pos

  # data used for metapone
  neg %>% 
    dplyr::select(mz, time, Pvalue_a, t_a) %>% 
    set_names(c("mz", "time", "p.value", "t.value")) %>% 
    as.matrix() -> neg
  pos %>% 
    dplyr::select(mz, time, Pvalue_a, t_a) %>% 
    set_names(c("mz", "time", "p.value", "t.value")) %>% 
    as.matrix() -> pos
  dat = list(pos, neg)
  type = list("pos", "neg")
  # metapone execution
  metapone(dat, type, pa, hmdbCompMZ = hmdbCompMZ,
           pos.adductlist = pos_adduct, neg.adductlist = neg_adduct,
           p.threshold = p_thres, n.permu = n_permu,
           fractional.count.power=0.5, max.match.count=10, use.fgsea = FALSE) -> metapone.fit
  # metapone.fit[[str_c(grp_name, "_v", as.character(visit))]]
  print(str_c("metapone analysis has been done in [", grp_name, "] set of ", visit, " visit !"))
  
  # pathway tables: extract raw-p-value (p_value) <0.05 and significant metabolites (n_significant_metabolites) >1
  ptable(metapone.fit) %>% 
    dplyr::filter(p_value < 0.05 & n_significant_metabolites > 1) %>% 
    arrange(p_value) -> pathways
  # export to xlsx
  pathways %>% 
    dplyr::mutate(Pathways = row.names(pathways)) %>% 
    writexl::write_xlsx(str_c(outpath, "/DataAnalysis_4_Pathway_analysis_XtoM", 
                          "/metapone_pathways_", str_c(grp_name, "_v", as.character(visit)), ".xlsx"))
  # feature tables: extract features that in each pathways
  ftable(metapone.fit)[row.names(ptable(metapone.fit) %>% dplyr::filter(p_value < 0.05 & n_significant_metabolites > 1))] -> features
  map2_dfr(
    features, 
    features %>% list.names(),
    ~ {
      as.data.frame(.x) %>% 
      dplyr::mutate(pathways = as.character(.y)) %>% 
      dplyr::select(pathways, everything())
    }
    ) -> features
  gc()
  return(list(names = str_c(grp_name, "_v", as.character(visit)),
              pathways, 
              features))
}

# execute visit1
plan(multisession, workers = 5)
res.list = furrr::future_map2(rep("1", each = length(res1 %>% ls())), 
                              res1 %>% ls(), 
                              F_metapone)
map(res.list, ~ {
  .x[[2]] -> res_mtp$pathways[[.x[[1]]]]
  .x[[3]] -> res_mtp$features[[.x[[1]]]]
})
plan(sequential) # ~xxx hours



# execute visit2
tictoc::tic()
plan(multisession, workers = 8)
res.list2 = furrr::future_map2(rep("2", each = length(res2 %>% ls())), 
                              res2 %>% ls(), 
                              F_metapone)
map(res.list2, ~ {
  .x[[2]] -> res_mtp$pathways[[.x[[1]]]]
  .x[[3]] -> res_mtp$features[[.x[[1]]]]
})
plan(sequential) # xxx hours
tictoc::toc()

# save res_mtp
saveRDS(res_mtp, file = str_c(outpath, "/DataAnalysis_4_Pathway_analysis_XtoM", 
               "/Pathway_and_signatures_results_XtoM.rds"))

readRDS(res_mtp, file = str_c(outpath, "/DataAnalysis_4_Pathway_analysis_XtoM", 
               "/Pathway_and_signatures_results_XtoM.rds"))

# 3- Export counts of pvalues for each set of XtoM----------------
# visit 1----
# c18
res1
map2(res1, res1 %>% list.names(), 
     ~.x$c18 %>% 
      dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH"), 
                    Exposure = .y) %>% 
      dplyr::select(Exposure, P_fdr, Pvalue_a, everything())) %>% 
rbindlist()  -> c18.v1
# hilic
map2(res1, res1 %>% list.names(), 
     ~.x$hilic %>% 
      dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH"), 
                    Exposure = .y) %>% 
      dplyr::select(Exposure, P_fdr, Pvalue_a, everything())) %>% 
rbindlist()  -> hilic.v1
# extract p value counts
map_dfr(res1 %>% ls(), 
  ~tibble(
    Exposure = .x,  # should be performed by various phenotypes here!!
    Group = "c18", 
    Visit = "1st",
    P_raw_0.05 =  sum(c18.v1 %>% dplyr::filter(Exposure == .x) %>% .$Pvalue_a<0.05, na.rm = T),
    P_raw_0.01 =  sum(c18.v1 %>% dplyr::filter(Exposure == .x) %>% .$Pvalue_a<0.01, na.rm = T),
    P_raw_0.001 = sum(c18.v1 %>% dplyr::filter(Exposure == .x) %>% .$Pvalue_a<0.001, na.rm = T), # unadjusted p
    P_fdr_0.2 =   sum(c18.v1 %>% dplyr::filter(Exposure == .x) %>% .$P_fdr<0.2, na.rm = T),
    P_fdr_0.05 =  sum(c18.v1 %>% dplyr::filter(Exposure == .x) %>% .$P_fdr<0.05, na.rm = T),
    P_fdr_0.01 =  sum(c18.v1 %>% dplyr::filter(Exposure == .x) %>% .$P_fdr<0.01, na.rm = T) # fdr-adjusted p
  ) %>% 
  rbind(
  tibble(
    Exposure= .x, 
    Group = "hilic", 
    Visit = "1st",
    P_raw_0.05 =  sum(hilic.v1 %>% dplyr::filter(Exposure == .x) %>% .$Pvalue_a<0.05, na.rm = T),
    P_raw_0.01 =  sum(hilic.v1 %>% dplyr::filter(Exposure == .x) %>% .$Pvalue_a<0.01, na.rm = T),
    P_raw_0.001 = sum(hilic.v1 %>% dplyr::filter(Exposure == .x) %>% .$Pvalue_a<0.001, na.rm = T), # unadjusted p
    P_fdr_0.2 =   sum(hilic.v1 %>% dplyr::filter(Exposure == .x) %>% .$P_fdr<0.2, na.rm = T),
    P_fdr_0.05 =  sum(hilic.v1 %>% dplyr::filter(Exposure == .x) %>% .$P_fdr<0.05, na.rm = T),
    P_fdr_0.01 =  sum(hilic.v1 %>% dplyr::filter(Exposure == .x) %>% .$P_fdr<0.01, na.rm = T) # fdr-adjusted p
  ))) %>% 
fwrite(str_c(outpath, "/DataAnalysis_4_Pathway_analysis_XtoM", 
               "/Pvalue_counts_XtoM_v1.csv"))

# visit 2----
# c18
map2(res2, res2 %>% list.names(), 
     ~.x$c18 %>% 
      dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH"), 
                    Exposure = .y) %>% 
      dplyr::select(Exposure, P_fdr, Pvalue_a, everything())) %>% 
rbindlist()  -> c18.v2
# hilic
map2(res2, res2 %>% list.names(), 
     ~.x$hilic %>% 
      dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH"), 
                    Exposure = .y) %>% 
      dplyr::select(Exposure, P_fdr, Pvalue_a, everything())) %>% 
rbindlist()  -> hilic.v2
# extract p value counts
map_dfr(res2 %>% ls(), 
  ~tibble(
    Exposure = .x,  # should be performed by various phenotypes here!!
    Group = "c18", 
    Visit = "2nd",
    P_raw_0.05 =  sum(c18.v2 %>% dplyr::filter(Exposure == .x) %>% .$Pvalue_a<0.05, na.rm = T),
    P_raw_0.01 =  sum(c18.v2 %>% dplyr::filter(Exposure == .x) %>% .$Pvalue_a<0.01, na.rm = T),
    P_raw_0.001 = sum(c18.v2 %>% dplyr::filter(Exposure == .x) %>% .$Pvalue_a<0.001, na.rm = T), # unadjusted p
    P_fdr_0.2 =   sum(c18.v2 %>% dplyr::filter(Exposure == .x) %>% .$P_fdr<0.2, na.rm = T),
    P_fdr_0.05 =  sum(c18.v2 %>% dplyr::filter(Exposure == .x) %>% .$P_fdr<0.05, na.rm = T),
    P_fdr_0.01 =  sum(c18.v2 %>% dplyr::filter(Exposure == .x) %>% .$P_fdr<0.01, na.rm = T) # fdr-adjusted p
  ) %>% 
  rbind(
  tibble(
    Exposure= .x, 
    Group = "hilic", 
    Visit = "2nd",
    P_raw_0.05 =  sum(hilic.v2 %>% dplyr::filter(Exposure == .x) %>% .$Pvalue_a<0.05, na.rm = T),
    P_raw_0.01 =  sum(hilic.v2 %>% dplyr::filter(Exposure == .x) %>% .$Pvalue_a<0.01, na.rm = T),
    P_raw_0.001 = sum(hilic.v2 %>% dplyr::filter(Exposure == .x) %>% .$Pvalue_a<0.001, na.rm = T), # unadjusted p
    P_fdr_0.2 =   sum(hilic.v2 %>% dplyr::filter(Exposure == .x) %>% .$P_fdr<0.2, na.rm = T),
    P_fdr_0.05 =  sum(hilic.v2 %>% dplyr::filter(Exposure == .x) %>% .$P_fdr<0.05, na.rm = T),
    P_fdr_0.01 =  sum(hilic.v2 %>% dplyr::filter(Exposure == .x) %>% .$P_fdr<0.01, na.rm = T) # fdr-adjusted p
  ))) %>% 
fwrite(str_c(outpath, "/DataAnalysis_4_Pathway_analysis_XtoM", 
               "/Pvalue_counts_XtoM_v2.csv"))



