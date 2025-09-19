rm(list=(ls()))
# 1- Prepare steps -------------------------------------
# load package ---------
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

if(!dir.exists(str_c(outpath, "/DataAnalysis_4_Pathway_analysis_XtoM/Mixture_analysis_qgcomp"))) dir.create(str_c(outpath, "/DataAnalysis_4_Pathway_analysis_XtoM/Mixture_analysis_qgcomp"))

# 2-metapone for individual air pollution and metabolome----

# prepare pa and hmdbCompMZ datasets for metapone----
pa<-readRDS(str_c(getwd(), 
                  "/4_TMP_metapone_and_pathway_analysis", 
                  "/pa_human.rds"))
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

# import untargeted metabolomic mz and retention time information----
fread(str_c(outpath, "/Met2020_mean.triplicate_log2.transformed_C18.csv"))  %>% 
    .[, 2:11] -> c18_info
fread(str_c(outpath, "/Met2020_mean.triplicate_log2.transformed_hilic.csv"))  %>% 
    .[, 2:11] -> hilic_info

# get list files to be performed using metapone----
res = readRDS(str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome/Mixture_analysis_qgcomp", 
                       "/MWAS_AirPollution_mixture_Crosssectional_results.rds"))

# extract longitudinal results, which was executed at cluster
file_names = list.files(path = str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome/Mixture_analysis_qgcomp"), pattern= "\\w+_mixture_Longitudinal_\\w+.rds$")
purrr::map(file_names,
  ~ {
    readRDS(str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome/Mixture_analysis_qgcomp/", 
                      .x))[[1]] -> tmp1 # [[1]] for coefficients
    readRDS(str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome/Mixture_analysis_qgcomp/", 
                      .x))[[2]] -> tmp2 # [[2]] for weights for each component in mixture
    mode = str_extract(.x, "c18|hilic")
    time_window = str_extract(.x, "(1m|3m|6m|1y|cpt)")
    res[["v12"]][[mode]][["coef"]][[time_window]] = tmp1
    res[["v12"]][[mode]][["weight"]][[time_window]] = tmp2
    return(res)
    }
)
# save results
saveRDS(res, file = str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome/Mixture_analysis_qgcomp", 
                       "/MWAS_AirPollution_mixture_All(cros_and_long)_results.rds"))

res = readRDS(file = str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome/Mixture_analysis_qgcomp", 
                       "/MWAS_AirPollution_mixture_All(cros_and_long)_results.rds"))


# glance
res$v1$c18$coef %>% ls()
res$v1$hilic$coef %>% ls()
res$v2$c18$coef %>% ls()
res$v2$hilic$coef %>% ls()

res$v1$c18$coef[["1m"]]
res$v2$c18$coef[["1m"]]


res$v1$hilic$weight[["1m"]] %>% 
  dplyr::filter(Outcome == "V2174")
res$v1$hilic$coef[["1m"]] %>% 
  dplyr::filter(Outcome == "V2174") %>% .$P.value

# FUNCTION to execute metapone for listed files----
F_metapone = function(visit = "v1", # v1, v2
                      window = "1y"){ # 1m, 3m, 6m, 1y, cpt
  
  # import data----
  # c18
  res[[visit]][["c18"]][["coef"]][[window]] %>% 
    dplyr::filter(!is.na(Outcome)) %>% 
    dplyr::mutate(mid = as.numeric(str_extract(Outcome, "(?<=V)\\d+")))  -> test
  c18_info %>% 
    dplyr::mutate(mid = row_number()) %>% 
    full_join(test, by = "mid") %>% 
    dplyr::mutate(P_fdr = p.adjust(P.value, method="BH")) %>% 
    dplyr::select(mz, time, P.value, tstat, P_fdr) -> neg
  # hilic
  res[[visit]][["hilic"]][["coef"]][[window]] %>% 
    dplyr::filter(!is.na(Outcome)) %>% 
    dplyr::mutate(mid = as.numeric(str_extract(Outcome, "(?<=V)\\d+")))  -> test
  hilic_info %>% 
    dplyr::mutate(mid = row_number()) %>% 
    full_join(test, by = "mid") %>% 
    dplyr::mutate(P_fdr = p.adjust(P.value, method="BH")) %>% 
    dplyr::select(mz, time, P.value, tstat, P_fdr) -> pos

  # data used for metapone
  neg %>% 
    dplyr::select(mz, time, P.value, tstat) %>% 
    set_names(c("mz", "time", "p.value", "t.value")) %>% 
    as.matrix() -> neg
  pos %>% 
    dplyr::select(mz, time, P.value, tstat) %>% 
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
  print(str_c("metapone analysis has been done in time window of[", window, "] set of [ ", visit, " ] visit !"))
  
  # pathway tables: extract raw-p-value (p_value) <0.05 and significant metabolites (n_significant_metabolites) >1
  ptable(metapone.fit) %>% 
    dplyr::filter(p_value < 0.05 & n_significant_metabolites > 1) %>% 
    arrange(p_value) -> pathways
  # export to xlsx
  pathways %>% 
    dplyr::mutate(Pathways = row.names(pathways)) %>% 
    writexl::write_xlsx(str_c(outpath, "/DataAnalysis_4_Pathway_analysis_XtoM/Mixture_analysis_qgcomp", 
                          "/metapone_pathways_mixture_", window, "_", as.character(visit), ".xlsx"))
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
  return(list(names = str_c("mixture_", window, "_", visit),
              pathways, 
              features))
} # ending function of F_metapone

# # test
# res.list = map2(c("1","2"), 
#                 c("CO_avg_1m", "CO_avg_1m"), 
#                 F_metapone)
# # extract list information into global res_mtp R6 object
# ddpcr::quiet(
#   map(res.list, ~ {
#   .x[[2]] -> res_mtp$pathways[[.x[[1]]]]
#   .x[[3]] -> res_mtp$features[[.x[[1]]]]
# })
# )

availableCores()
windows = c("1m", "3m", "6m", "1y", "cpt")

# execute visit1
tictoc::tic()
plan(multisession, workers = 5)
res.list = furrr::future_map2(rep("v1", times = length(windows)), 
                              windows, 
                              F_metapone)
map(res.list, ~ {
  .x[[2]] -> res_mtp$pathways[[.x[[1]]]]
  .x[[3]] -> res_mtp$features[[.x[[1]]]]
})
plan(sequential) # ~3 hours
tictoc::toc()

# execute visit2
tictoc::tic()
plan(multisession, workers = 5)
res.list = furrr::future_map2(rep("v2", times = length(windows)), 
                              windows, 
                              F_metapone)
map(res.list, ~ {
  .x[[2]] -> res_mtp$pathways[[.x[[1]]]]
  .x[[3]] -> res_mtp$features[[.x[[1]]]]
})
plan(sequential) # ~xxx hours
tictoc::toc()

# save res_mtp
saveRDS(res_mtp, file = str_c(outpath, "/DataAnalysis_4_Pathway_analysis_XtoM/Mixture_analysis_qgcomp", 
               "/Pathway_and_signatures_results_XtoM_mixture.rds"))



# 3- Export counts of pvalues for each set of XtoM----------------
# glance
res$v1$c18$coef %>% ls()
res$v1$hilic$coef %>% ls()
res$v2$c18$coef %>% ls()
res$v2$hilic$coef %>% ls()

res$v1$c18$coef[["1m"]]
res$v2$c18$coef[["1m"]]

# visit 1----
# c18
res$v1$c18$coef %>% list.names()
purrr::map2(res$v1$c18$coef, res$v1$c18$coef %>% list.names(), 
     ~.x %>% 
      dplyr::mutate(P_fdr = p.adjust(P.value, method="BH"), 
                    Exposure = str_c("mixture_", .y)) %>% 
      dplyr::select(Exposure, P_fdr, P.value, everything())) %>% 
rbindlist()  -> c18.v1
# hilic
purrr::map2(res$v1$hilic$coef, res$v1$hilic$coef %>% list.names(), 
     ~.x %>% 
      dplyr::mutate(P_fdr = p.adjust(P.value, method="BH"), 
                    Exposure = str_c("mixture_", .y)) %>% 
      dplyr::select(Exposure, P_fdr, P.value, everything())) %>% 
rbindlist()  -> hilic.v1

# extract p value counts
map_dfr(res$v1$c18$coef %>% list.names(), 
  ~tibble(
    Exposure = str_c("mixture_", .x), 
    Group = "c18", 
    Visit = "1st",
    P_raw_0.05 =  sum(c18.v1 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P.value<0.05, na.rm = T),
    P_raw_0.01 =  sum(c18.v1 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P.value<0.01, na.rm = T),
    P_raw_0.001 = sum(c18.v1 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P.value<0.001, na.rm = T), # unadjusted p
    P_fdr_0.2 =   sum(c18.v1 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P_fdr<0.2, na.rm = T),
    P_fdr_0.05 =  sum(c18.v1 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P_fdr<0.05, na.rm = T),
    P_fdr_0.01 =  sum(c18.v1 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P_fdr<0.01, na.rm = T) # fdr-adjusted p
  ) %>% 
  rbind(
  tibble(
    Exposure= str_c("mixture_", .x), 
    Group = "hilic", 
    Visit = "1st",
    P_raw_0.05 =  sum(hilic.v1 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P.value<0.05, na.rm = T),
    P_raw_0.01 =  sum(hilic.v1 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P.value<0.01, na.rm = T),
    P_raw_0.001 = sum(hilic.v1 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P.value<0.001, na.rm = T), # unadjusted p
    P_fdr_0.2 =   sum(hilic.v1 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P_fdr<0.2, na.rm = T),
    P_fdr_0.05 =  sum(hilic.v1 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P_fdr<0.05, na.rm = T),
    P_fdr_0.01 =  sum(hilic.v1 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P_fdr<0.01, na.rm = T) # fdr-adjusted p
  ))) %>% 
fwrite(str_c(outpath, "/DataAnalysis_4_Pathway_analysis_XtoM/Mixture_analysis_qgcomp", 
               "/Pvalue_counts_XtoM_v1.csv"))

# visit 2----
# c18
res$v2$c18$coef %>% list.names()
purrr::map2(res$v2$c18$coef, res$v2$c18$coef %>% list.names(), 
     ~.x %>% 
      dplyr::mutate(P_fdr = p.adjust(P.value, method="BH"), 
                    Exposure = str_c("mixture_", .y)) %>% 
      dplyr::select(Exposure, P_fdr, P.value, everything())) %>% 
rbindlist()  -> c18.v2
# hilic
purrr::map2(res$v2$hilic$coef, res$v2$hilic$coef %>% list.names(), 
     ~.x %>% 
      dplyr::mutate(P_fdr = p.adjust(P.value, method="BH"), 
                    Exposure = str_c("mixture_", .y)) %>% 
      dplyr::select(Exposure, P_fdr, P.value, everything())) %>% 
rbindlist()  -> hilic.v2

# extract p value counts
map_dfr(res$v2$c18$coef %>% list.names(), 
  ~tibble(
    Exposure = str_c("mixture_", .x), 
    Group = "c18", 
    Visit = "2nd",
    P_raw_0.05 =  sum(c18.v2 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P.value<0.05, na.rm = T),
    P_raw_0.01 =  sum(c18.v2 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P.value<0.01, na.rm = T),
    P_raw_0.001 = sum(c18.v2 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P.value<0.001, na.rm = T), # unadjusted p
    P_fdr_0.2 =   sum(c18.v2 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P_fdr<0.2, na.rm = T),
    P_fdr_0.05 =  sum(c18.v2 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P_fdr<0.05, na.rm = T),
    P_fdr_0.01 =  sum(c18.v2 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P_fdr<0.01, na.rm = T) # fdr-adjusted p
  ) %>% 
  rbind(
  tibble(
    Exposure= str_c("mixture_", .x), 
    Group = "hilic", 
    Visit = "2nd",
    P_raw_0.05 =  sum(hilic.v2 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P.value<0.05, na.rm = T),
    P_raw_0.01 =  sum(hilic.v2 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P.value<0.01, na.rm = T),
    P_raw_0.001 = sum(hilic.v2 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P.value<0.001, na.rm = T), # unadjusted p
    P_fdr_0.2 =   sum(hilic.v2 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P_fdr<0.2, na.rm = T),
    P_fdr_0.05 =  sum(hilic.v2 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P_fdr<0.05, na.rm = T),
    P_fdr_0.01 =  sum(hilic.v2 %>% dplyr::filter(Exposure == str_c("mixture_", .x)) %>% .$P_fdr<0.01, na.rm = T) # fdr-adjusted p
  ))) %>% 
fwrite(str_c(outpath, "/DataAnalysis_4_Pathway_analysis_XtoM/Mixture_analysis_qgcomp", 
               "/Pvalue_counts_XtoM_v2.csv"))

