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
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs")


# 2-metapone for metabolome and outcomes (including birthga and 4 PTB phenotypes)----
# prepare pa and hmdbCompMZ datasets for metapone----
pa<-readRDS(str_c(work.dir, "/4_TMP_metapone_and_pathway_analysis/pa_human.rds"))
data("hmdbCompMZ")
pa<-pa %>% filter(flag==1)

# set parameters----
pos_adduct <- c("M+2ACN+H", "M+ACN+H", "M+ACN+Na", "M+H", "M+K", "M+Na")
neg_adduct <- c("M-2H", "M-H2O-H", "M-H", "M+Na-2H", "M+Cl")
p_thres <- 0.05  ### p-value 0.05
n_permu <- 1000

# Initial res to store metapone results----
res_mtp <- R6::R6Class(
  "res_mtp",
  lock_class = FALSE,
  lock_objects = FALSE
)

# get list files to be performed using metapone----
list.files(path = str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/SASdata"), pattern="MWAS_\\w+.xlsx$")
list.filenames_pos <- list.files(path = str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/SASdata"), pattern="MWAS_\\w+_hilic.xlsx$")
list.filenames_neg <- list.files(path = str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/SASdata"), pattern='MWAS_\\w+_c18.xlsx$')

# import untargeted metabolomic mz and retention time information----
fread(str_c(outpath, "/Met2020_mean.triplicate_log2.transformed_C18.csv"))  %>% 
    .[, 2:11] -> c18_info
fread(str_c(outpath, "/Met2020_mean.triplicate_log2.transformed_hilic.csv"))  %>% 
    .[, 2:11] -> hilic_info

# FUNCTION to execute metapone for listed files----
F_metapone = function(c_file, h_file){
  tictoc::tic()
  # import data----
  # c18
  readxl::read_xlsx(str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/SASdata/", 
                          c_file)) %>% 
    dplyr::filter(!is.na(Components)) %>% 
    dplyr::mutate(mid = as.numeric(str_extract(Components, "(?<=V)\\d+")))  -> test
  c18_info %>% 
    dplyr::mutate(mid = row_number()) %>% 
    full_join(test, by = "mid") %>% 
    dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH")) %>% 
    dplyr::select(mz, time, Pvalue_a, tvalue_a, P_fdr) -> neg
  
  # hilic
  readxl::read_xlsx(str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/SASdata/", 
                          h_file)) %>% 
    dplyr::filter(!is.na(Components)) %>% 
    dplyr::mutate(mid = as.numeric(str_extract(Components, "(?<=V)\\d+"))) -> test
  hilic_info %>% 
    dplyr::mutate(mid = row_number()) %>% 
    full_join(test, by = "mid") %>% 
    dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH")) %>% 
    dplyr::select(mz, time, Pvalue_a, tvalue_a, P_fdr) -> pos
  
  # data used for metapone
  neg %>% 
    dplyr::select(mz, time, Pvalue_a, tvalue_a) %>% 
    set_names(c("mz", "time", "p.value", "t.value")) %>% 
    as.matrix() -> neg
  pos %>% 
    dplyr::select(mz, time, Pvalue_a, tvalue_a) %>% 
    set_names(c("mz", "time", "p.value", "t.value")) %>% 
    as.matrix() -> pos
  dat = list(pos, neg)
  type = list("pos", "neg")
  # metapone execution
  metapone(dat, type, pa, hmdbCompMZ = hmdbCompMZ,
           pos.adductlist = pos_adduct, neg.adductlist = neg_adduct,
           p.threshold = p_thres, n.permu = n_permu,
           fractional.count.power=0.5, max.match.count=10, use.fgsea = FALSE) -> metapone.fit
  print(str_c("metapone analysis has been done in [", str_sub(c_file, 6, -10), "] set!"))
  tictoc::toc()

  # extract pathways with raw-p-value (p_value) <0.05 and significant metabolites (n_significant_metabolites) >1
  ptable(metapone.fit) %>% 
    dplyr::filter(p_value < 0.05 & n_significant_metabolites > 1) %>% 
    arrange(p_value) -> pathways
  # export to xlsx
  pathways  %>% 
    dplyr::mutate(Pathways = row.names(pathways)) %>% 
    writexl::write_xlsx(str_c(outpath, "/DataAnalysis_5_Pathway_analysis_MtoY", 
                          "/metapone_pathways_", str_sub(c_file, 6, -10), ".xlsx"))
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
  return(list(names = str_sub(c_file, 6, -10),
              pathways, 
              features))
}


# check available cores for parallel analysis
availableCores()
# execute
plan(multisession, workers = 5) # since we have 15 elements to execute, so 8*2 might be best choice
tictoc::tic()
res.list = furrr::future_map2(list.filenames_neg,
                              list.filenames_pos,
                              F_metapone)
tictoc::toc() # 6.17 hours
plan(sequential) 
# extract list information into global res_mtp R6 object
map(res.list, ~ {
  .x[[2]] -> res_mtp$pathways[[.x[[1]]]]
  .x[[3]] -> res_mtp$features[[.x[[1]]]]
})

# save res_mtp
saveRDS(res_mtp, file = str_c(outpath, "/DataAnalysis_5_Pathway_analysis_MtoY", 
               "/Pathway_and_signatures_results_MtoY.rds"))


# 2- Export counts of pvalues for each set of MtoY----------------
# visit 1----
list_c18 = list.files(path = str_c(outpath, "/DataAnalysis_2_Metabolome_PTB"), pattern="MWAS_\\w+_v1_c18.xlsx$")
list_hilic = list.files(path = str_c(outpath, "/DataAnalysis_2_Metabolome_PTB"), pattern="MWAS_\\w+_v1_hilic.xlsx$")

# c18
purrr::map(list_c18,
     ~ readxl::read_xlsx(str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/", .x)) %>% 
       dplyr::filter(!is.na(Components)) %>% 
       dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH"), 
                     Phenotype = str_extract(.x, "(?<=MWAS_)\\w+(?=_v1_c18.xlsx$)")) %>% 
       dplyr::select(Phenotype, P_fdr, Pvalue_a, everything())) %>% 
rbindlist() -> c18.v1
# hilic
purrr::map(list_hilic,
     ~ readxl::read_xlsx(str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/", .x)) %>% 
       dplyr::filter(!is.na(Components)) %>% 
       dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH"), 
                     Phenotype = str_extract(.x, "(?<=MWAS_)\\w+(?=_v1_hilic.xlsx$)")) %>% 
       dplyr::select(Phenotype, P_fdr, Pvalue_a, everything())) %>% 
rbindlist() -> hilic.v1
# extract p value counts
map_dfr(list_c18 %>% str_extract("(?<=MWAS_)\\w+(?=_v1_c18.xlsx$)"), 
  ~tibble(
    Phenotype = .x,  # should be performed by various phenotypes here!!
    Group = "c18", 
    Visit = "1st",
    P_raw_0.05 =  sum(c18.v1 %>% dplyr::filter(Phenotype == .x) %>% .$Pvalue_a<0.05, na.rm = T),
    P_raw_0.01 =  sum(c18.v1 %>% dplyr::filter(Phenotype == .x) %>% .$Pvalue_a<0.01, na.rm = T),
    P_raw_0.001 = sum(c18.v1 %>% dplyr::filter(Phenotype == .x) %>% .$Pvalue_a<0.001, na.rm = T), # unadjusted p
    P_fdr_0.2 =   sum(c18.v1 %>% dplyr::filter(Phenotype == .x) %>% .$P_fdr<0.2, na.rm = T),
    P_fdr_0.05 =  sum(c18.v1 %>% dplyr::filter(Phenotype == .x) %>% .$P_fdr<0.05, na.rm = T),
    P_fdr_0.01 =  sum(c18.v1 %>% dplyr::filter(Phenotype == .x) %>% .$P_fdr<0.01, na.rm = T) # fdr-adjusted p
  ) %>% 
  rbind(
  tibble(
    Phenotype= .x, 
    Group = "hilic", 
    Visit = "1st",
    P_raw_0.05 =  sum(hilic.v1 %>% dplyr::filter(Phenotype == .x) %>% .$Pvalue_a<0.05, na.rm = T),
    P_raw_0.01 =  sum(hilic.v1 %>% dplyr::filter(Phenotype == .x) %>% .$Pvalue_a<0.01, na.rm = T),
    P_raw_0.001 = sum(hilic.v1 %>% dplyr::filter(Phenotype == .x) %>% .$Pvalue_a<0.001, na.rm = T), # unadjusted p
    P_fdr_0.2 =   sum(hilic.v1 %>% dplyr::filter(Phenotype == .x) %>% .$P_fdr<0.2, na.rm = T),
    P_fdr_0.05 =  sum(hilic.v1 %>% dplyr::filter(Phenotype == .x) %>% .$P_fdr<0.05, na.rm = T),
    P_fdr_0.01 =  sum(hilic.v1 %>% dplyr::filter(Phenotype == .x) %>% .$P_fdr<0.01, na.rm = T) # fdr-adjusted p
  ))) -> pvalues.v1
pvalues.v1  %>% 
  fwrite(str_c(outpath, "/DataAnalysis_5_Pathway_analysis_MtoY", 
               "/Pvalue_counts_MtoY_v1.csv"))

# visit 2----
list_c18 = list.files(path = str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/"), pattern="MWAS_\\w+_v2_c18.xlsx$")
list_hilic = list.files(path = str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/"), pattern="MWAS_\\w+_v2_hilic.xlsx$")

# c18
purrr::map(list_c18,
     ~ readxl::read_xlsx(str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/", .x)) %>% 
       dplyr::filter(!is.na(Components)) %>% 
       dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH"), 
                     Phenotype = str_extract(.x, "(?<=MWAS_)\\w+(?=_v2_c18.xlsx$)")) %>% 
       dplyr::select(Phenotype, P_fdr, Pvalue_a, everything())) %>% 
rbindlist() -> c18.v2
# hilic
purrr::map(list_hilic,
     ~ readxl::read_xlsx(str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/", .x)) %>% 
       dplyr::filter(!is.na(Components)) %>% 
       dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH"), 
                     Phenotype = str_extract(.x, "(?<=MWAS_)\\w+(?=_v2_hilic.xlsx$)")) %>% 
       dplyr::select(Phenotype, P_fdr, Pvalue_a, everything())) %>% 
rbindlist() -> hilic.v2
# extract p value counts
map_dfr(list_c18 %>% str_extract("(?<=MWAS_)\\w+(?=_v2_c18.xlsx$)"), 
  ~tibble(
    Phenotype = .x,  # should be performed by various phenotypes here!!
    Group = "c18", 
    Visit = "2nd",
    P_raw_0.05 =  sum(c18.v2 %>% dplyr::filter(Phenotype == .x) %>% .$Pvalue_a<0.05, na.rm = T),
    P_raw_0.01 =  sum(c18.v2 %>% dplyr::filter(Phenotype == .x) %>% .$Pvalue_a<0.01, na.rm = T),
    P_raw_0.001 = sum(c18.v2 %>% dplyr::filter(Phenotype == .x) %>% .$Pvalue_a<0.001, na.rm = T), # unadjusted p
    P_fdr_0.2 =   sum(c18.v2 %>% dplyr::filter(Phenotype == .x) %>% .$P_fdr<0.2, na.rm = T),
    P_fdr_0.05 =  sum(c18.v2 %>% dplyr::filter(Phenotype == .x) %>% .$P_fdr<0.05, na.rm = T),
    P_fdr_0.01 =  sum(c18.v2 %>% dplyr::filter(Phenotype == .x) %>% .$P_fdr<0.01, na.rm = T) # fdr-adjusted p
  ) %>% 
  rbind(
  tibble(
    Phenotype= .x, 
    Group = "hilic", 
    Visit = "2nd",
    P_raw_0.05 =  sum(hilic.v2 %>% dplyr::filter(Phenotype == .x) %>% .$Pvalue_a<0.05, na.rm = T),
    P_raw_0.01 =  sum(hilic.v2 %>% dplyr::filter(Phenotype == .x) %>% .$Pvalue_a<0.01, na.rm = T),
    P_raw_0.001 = sum(hilic.v2 %>% dplyr::filter(Phenotype == .x) %>% .$Pvalue_a<0.001, na.rm = T), # unadjusted p
    P_fdr_0.2 =   sum(hilic.v2 %>% dplyr::filter(Phenotype == .x) %>% .$P_fdr<0.2, na.rm = T),
    P_fdr_0.05 =  sum(hilic.v2 %>% dplyr::filter(Phenotype == .x) %>% .$P_fdr<0.05, na.rm = T),
    P_fdr_0.01 =  sum(hilic.v2 %>% dplyr::filter(Phenotype == .x) %>% .$P_fdr<0.01, na.rm = T) # fdr-adjusted p
  ))) -> pvalues.v2
pvalues.v2 %>% fwrite(str_c(outpath, "/DataAnalysis_5_Pathway_analysis_MtoY", 
               "/Pvalue_counts_MtoY_v2.csv"))
