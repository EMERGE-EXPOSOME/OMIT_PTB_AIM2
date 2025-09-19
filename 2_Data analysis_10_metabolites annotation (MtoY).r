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
# # install xMSanalyzer, and apLCMS, which we will use for metabolites annotation
# # OF NOTE: before installing them, you may need to mannually install ROCS package locally, as well as other dependencies
# # including but are not limited to: xcms, ProtGenerics, sva, mixOmics, WGCNA, GO.db
# # when you finish this, run the remote::install code below finishing installation
# remotes::install_github("kuppal2/xMSanalyzer")
# remotes::install_github("tianwei-yu/apLCMS")

# set work directory----------
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs")

# 2- get file name lists to be performed using xMSanalyzer -------
list.filenames_pos <- list.files(path = str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/"), pattern="MWAS_\\w+_hilic.xlsx$")
list.filenames_neg <- list.files(path = str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/"), pattern='MWAS_\\w+_c18.xlsx$')

# 3- import untargeted metabolomic mz and retention time information-------
fread(str_c(outpath, "/Met2020_mean.triplicate_log2.transformed_C18.csv"))  %>% 
    .[, 2:11] -> c18_info
fread(str_c(outpath, "/Met2020_mean.triplicate_log2.transformed_hilic.csv"))  %>% 
    .[, 2:11] -> hilic_info

# 4-import authentic metabolites information of level 1
fread(str_c(inpath, "/c18 total_confirmed.csv")) -> c18_cfm #neg
fread(str_c(inpath, "/Hilic total_confirmed.csv")) -> hilic_cfm #pos

# import p value counts
pvalues.v1 = fread(str_c(outpath, "/DataAnalysis_5_Pathway_analysis_MtoY", 
               "/Pvalue_counts_MtoY_v1.csv"))
pvalues.v2 = fread(str_c(outpath, "/DataAnalysis_5_Pathway_analysis_MtoY", 
               "/Pvalue_counts_MtoY_v2.csv"))              

# c_file = list.filenames_neg[2]
# h_file = list.filenames_pos[2]
# p.type = "raw"
# p.threshold = 0.05
# rm(c_file, h_file, p.type, p.threshold)

# FUNCTION to execute metabolites annotation for listed files----
# for MtoY, we use [raw pvalue<0.001] as threshold, since very limited number of metabolites with adjust.p<0.05 were obtained
F_annotation = function(c_file, h_file, p.type, p.threshold){
  tictoc::tic()
  # import data----
  # c18 ----
  readxl::read_xlsx(str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/", 
                          c_file)) %>% 
    dplyr::filter(!is.na(Components)) %>% 
    dplyr::mutate(mid = as.numeric(str_extract(Components, "(?<=V)\\d+")))  -> test1

  switch(p.type, 
    "raw" = {
      c18_info %>% 
        dplyr::mutate(mid = row_number()) %>% 
        full_join(test1, by = "mid") %>% 
        dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH")) %>% 
        dplyr::select(mz, time, Components, Pvalue_a, P_fdr, any_of(c("tvalue_a", "t_a"))) %>% 
        # for MtoY, we use raw pvalue<0.001 as threshold, since very limited number of metabolites with adjust.p<0.05 were obtained
        dplyr::filter(Pvalue_a < p.threshold) -> neg
    }, 
    "fdr" = {
      c18_info %>% 
        dplyr::mutate(mid = row_number()) %>% 
        full_join(test1, by = "mid") %>% 
        dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH")) %>% 
        dplyr::select(mz, time, Components, Pvalue_a, P_fdr, any_of(c("tvalue_a", "t_a"))) %>% 
        # for MtoY, we use raw pvalue<0.001 as threshold, since very limited number of metabolites with adjust.p<0.05 were obtained
        dplyr::filter(P_fdr < p.threshold) -> neg
     }
  )# end switch

  # hilic ----
  readxl::read_xlsx(str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/", 
                          h_file)) %>% 
    dplyr::filter(!is.na(Components)) %>% 
    dplyr::mutate(mid = as.numeric(str_extract(Components, "(?<=V)\\d+"))) -> test2

  switch(p.type, 
    "raw" = {
      hilic_info %>% 
        dplyr::mutate(mid = row_number()) %>% 
        full_join(test2, by = "mid") %>% 
        dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH")) %>% 
        dplyr::select(mz, time, Components, Pvalue_a, P_fdr, any_of(c("tvalue_a", "t_a"))) %>% 
        # for MtoY, we use raw pvalue<0.001 as threshold, since very limited number of metabolites with adjust.p<0.05 were obtained
        dplyr::filter(Pvalue_a < p.threshold) -> pos
    }, 
    "fdr" = {
      hilic_info %>% 
        dplyr::mutate(mid = row_number()) %>% 
        full_join(test2, by = "mid") %>% 
        dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH")) %>% 
        dplyr::select(mz, time, Components, Pvalue_a, P_fdr, any_of(c("tvalue_a", "t_a"))) %>% 
        # for MtoY, we use raw pvalue<0.001 as threshold, since very limited number of metabolites with adjust.p<0.05 were obtained
        dplyr::filter(P_fdr < p.threshold) -> pos
    }
  )# end switch

  # negative mode (c18)----
  ovlp.neg = xMSanalyzer::find.Overlapping.mzs(
              neg[ ,1:2], 
              map_dfc(c18_cfm[, 5:6] , ~as.numeric(.x)),
              mz.thresh = 10, 
              # time.thresh = 60, we usually don't use this, since rt would be influenced by various external conditions
              alignment.tool = 'apLCMS')
  if(nrow(ovlp.neg) == 0) {
    print(str_c("NO authentic metabolites have been annotated for negative mode in ", c_file))
    neg.ant = data.table()
  } else {
    neg[ovlp.neg$index.A,] %>% 
      cbind(
      c18_cfm[ovlp.neg$index.B, c(5, 6, 3, 4, 2)] %>% 
        set_names(c("mz_confirm", "rt_confirm", "HMDB_monoisotopic_mass", "Adduct", "Metabolite_name"))
      ) %>% 
      dplyr::mutate(MWAS_grp = str_sub(c_file, 6, -10), 
                    Phenotype = str_extract(MWAS_grp, "\\w+(?=_v\\d+)"), 
                    Visit = str_extract(c_file, "v\\d+"), 
                    Mode = "Negative") -> neg.ant
  }
  # positive mode (hilic)----
  ovlp.pos = xMSanalyzer::find.Overlapping.mzs(
              pos[ ,1:2], 
              map_dfc(hilic_cfm[, 5:6] , ~as.numeric(.x)),
              mz.thresh = 10, 
              # time.thresh = 60, we usually don't use this, since rt would be influenced by various external conditions
              alignment.tool = 'apLCMS')
  if(nrow(ovlp.pos) == 0) {
    print(str_c("NO authentic metabolites have been annotated for positive mode in ", c_file))
    pos.ant = data.table()
  } else {
    pos[ovlp.pos$index.A,] %>% 
      cbind(
        hilic_cfm[ovlp.pos$index.B, c(5, 6, 3, 4, 2)] %>% 
          set_names(c("mz_confirm", "rt_confirm", "HMDB_monoisotopic_mass", "Adduct", "Metabolite_name"))
      ) %>% 
      dplyr::mutate(MWAS_grp = str_sub(c_file, 6, -10), 
                    Phenotype = str_extract(MWAS_grp, "\\w+(?=_v\\d+)"), 
                    Visit = str_extract(c_file, "v\\d+"), 
                    Mode = "Positive") -> pos.ant
  }
  # combine negative and positive results together
  rbind(neg.ant, pos.ant) -> ant
  
  return(ant)
}

# 5. execute -----------
# Create output folder for the upcoming MWAS results of traffic-related air pollution and metabolomic signatures
if(!file.exists(str_c(outpath,"/DataAnalysis_7_Metabolite_annotation_MtoY"))){
  dir.create(str_c(outpath,"/DataAnalysis_7_Metabolite_annotation_MtoY"))
}
## 5.1 raw p < 0.05 -----------
res.ant_raw0.05 = purrr::pmap(list(list.filenames_neg, 
                           list.filenames_pos, 
                           rep("raw", times = length(list.filenames_neg)), 
                           rep(0.05,  times = length(list.filenames_neg))), 
                      F_annotation) %>% rbindlist
res.ant_raw0.05 %>% 
  fwrite(str_c(outpath,"/DataAnalysis_7_Metabolite_annotation_MtoY", 
              "/Annotated_metabolites_MtoY_thresholds_mz10ppm_rawp0.05.csv"))
res.ant_raw0.05$Metabolite_name %>% unique() %>% length()

## 5.2 fdr p < 0.2 -----------
res.ant_fdr0.2 = purrr::pmap(list(list.filenames_neg, 
                           list.filenames_pos, 
                           rep("fdr", times = length(list.filenames_neg)), 
                           rep(0.2,  times = length(list.filenames_neg))), 
                      F_annotation) %>% rbindlist
res.ant_fdr0.2 %>% 
  fwrite(str_c(outpath,"/DataAnalysis_7_Metabolite_annotation_MtoY", 
              "/Annotated_metabolites_MtoY_thresholds_mz10ppm_fdr0.2.csv"))
res.ant_fdr0.2$Metabolite_name %>% unique() %>% length()

# 6- Draw plots for annotated chemicals using diffrent p-thresholds----
f_1 = function(data, p.class){
  tibble(Visit = c("v1", "v2"), N = c(0,0), P_threshold = rep(p.class, 2)) %>% 
      full_join(tibble(Phenotype = c("birthga", "AllPTBvsAllTerm", "AllPTBvsFullTerm", "SpPTBvsHealthyTerm", "SpPTBvsHealthyFullTerm"), N = rep(0,5)), by = "N", relationship = "many-to-many") %>% 
  dplyr::select(Phenotype, Visit, N, P_threshold) -> tmp
    if(nrow(data)!=0){
      data %>% 
        group_by(Phenotype, Visit) %>% 
        summarise(N = unique(Metabolite_name) %>% length())  %>% 
        dplyr::mutate(P_threshold = p.class) -> tmp2
      tmp %>% 
        rows_update(tmp2, by = c("Phenotype", "Visit"))
    }else if (nrow(data)==0) {
      tmp
    }
}

purrr::map2(list(res.ant_raw0.05,
                res.ant_fdr0.2), 
            list("raw0.05", "fdr0.2"),
            f_1) %>% rbindlist() -> plotdata
plotdata %<>% 
  dplyr::mutate(Visit = factor(Visit, levels = c("v1", "v2")), 
                P_threshold = factor(P_threshold, levels = c("raw0.05", "fdr0.2")), 
                Phenotype = factor(Phenotype, levels = c("birthga", "AllPTBvsAllTerm", "AllPTBvsFullTerm", "SpPTBvsHealthyTerm", "SpPTBvsHealthyFullTerm"))) %>% 
  arrange(Visit, P_threshold, Phenotype)


# plot
plotdata %>% 
 # dplyr::filter(Visit == "v1") %>% 
  ggplot(aes(P_threshold, Phenotype)) +
  geom_tile(aes(fill = N)) + 
  scale_fill_gradient(low = "white", high = "blue") + 
  facet_grid(Visit~.)

ggsave(str_c(outpath, "/DataAnalysis_7_Metabolite_annotation_MtoY/Annotated_metabolites_counts", ".png"), height = 10, width = 10, dpi = 600)


# 7-Save space ----
save.image(str_c(outpath, "/DataAnalysis_7_Metabolite_annotation_MtoY", 
                "/!Data_analysis_7_results.rdata"))


