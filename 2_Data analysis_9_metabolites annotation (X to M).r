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

# 1- set work directory----------
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs")

# 2- import untargeted metabolomic mz and retention time information----
fread(str_c(outpath, "/Met2020_mean.triplicate_log2.transformed_C18.csv"))  %>% 
    .[, 2:11] -> c18_info
fread(str_c(outpath, "/Met2020_mean.triplicate_log2.transformed_hilic.csv"))  %>% 
    .[, 2:11] -> hilic_info

# import authentic metabolites information of level 1
fread(str_c(inpath, "/c18 total_confirmed.csv")) -> c18_cfm #neg
fread(str_c(inpath, "/Hilic total_confirmed.csv")) -> hilic_cfm #pos

# 3- get list files to be performed using metapone----
## 3.1 individual pollutants
res1 = readRDS(str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome", 
                       "/MWAS_AirPollution_Metabolome_visit1.rds"))
res1 %>% ls()
res2 = readRDS(str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome", 
                       "/MWAS_AirPollution_Metabolome_visit2.rds"))
res2 %>% ls()


## 3.2 mixture pollutants
res.mixture = readRDS(str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome/Mixture_analysis_qgcomp", 
                       "/MWAS_AirPollution_mixture_All(cros_and_long)_results.rds"))
res.mixture[["v1"]][["hilic"]][["coef"]][["1m"]]


# FUNCTION to execute annotation for listed files----
F_annotation = function(
  visit = "v1", # v1, v2
  exposure = "PM25", # "PM25", "CO", "NOx", "mixture"
  window = "1m", # 1m, 3m, 6m, 1y, cpt
  p.type = "raw", 
  p.threshold = 0.05
  ){
  
  tictoc::tic()

  # assign individual pollutant data
  switch(visit, 
    "v1"={
      res = res1
    }, 
    "v2"={
      res = res2
    })
  
  # extract data
  if(exposure == "mixture"){
    # c18 ----
    res.mixture[[visit]][["c18"]][["coef"]][[window]] %>% 
      dplyr::filter(!is.na(Outcome)) %>% 
      dplyr::mutate(mid = as.numeric(str_extract(Outcome, "(?<=V)\\d+")))  -> test1
    # hilic ----
    res.mixture[[visit]][["hilic"]][["coef"]][[window]] %>% 
      dplyr::filter(!is.na(Outcome)) %>% 
      dplyr::mutate(mid = as.numeric(str_extract(Outcome, "(?<=V)\\d+")))  -> test2
  } else if(exposure %in% c("PM25", "CO", "NOx")){
    # import data----
    # c18 ----
    res[[str_c(exposure, "_avg_", window)]][["c18"]] %>% 
      dplyr::filter(!is.na(Components)) %>% 
      dplyr::mutate(mid = as.numeric(str_extract(Components, "(?<=V)\\d+")))  -> test1 
    # hilic ----
    res[[str_c(exposure, "_avg_", window)]][["hilic"]]  %>% 
      dplyr::filter(!is.na(Components)) %>% 
      dplyr::mutate(mid = as.numeric(str_extract(Components, "(?<=V)\\d+"))) -> test2
  }

  # assign p value, negative mode (c18)----
  switch(p.type, 
    "raw" = {
      c18_info %>% 
        dplyr::mutate(mid = row_number()) %>% 
        full_join(test1, by = "mid") %>% 
        dplyr::select(mz, time, any_of(c("Components", "Outcome")), any_of(c("Pvalue_a", "P.value")), any_of(c("t_a", "tstat"))) %>% 
        set_names(c("mz", "time", "Components", "Pvalue_a", "t_a")) %>%
        dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH")) %>% 
        dplyr::filter(Pvalue_a < p.threshold) -> neg
    }, 
    "fdr" = {
      c18_info %>% 
        dplyr::mutate(mid = row_number()) %>% 
        full_join(test1, by = "mid") %>% 
        dplyr::select(mz, time, any_of(c("Components", "Outcome")), any_of(c("Pvalue_a", "P.value")), any_of(c("t_a", "tstat"))) %>% 
        set_names(c("mz", "time", "Components", "Pvalue_a", "t_a")) %>%
        dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH")) %>% 
        dplyr::filter(P_fdr < p.threshold) -> neg
     }
  )# end switch
  # assign p value, positive mode (hilic)----
  switch(p.type, 
    "raw" = {
      hilic_info %>% 
        dplyr::mutate(mid = row_number()) %>% 
        full_join(test2, by = "mid") %>% 
        dplyr::select(mz, time, any_of(c("Components", "Outcome")), any_of(c("Pvalue_a", "P.value")), any_of(c("t_a", "tstat"))) %>% 
        set_names(c("mz", "time", "Components", "Pvalue_a", "t_a")) %>%
        dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH"))  %>% 
        dplyr::filter(Pvalue_a < p.threshold) -> pos
    }, 
    "fdr" = {
      hilic_info %>% 
        dplyr::mutate(mid = row_number()) %>% 
        full_join(test2, by = "mid") %>% 
        dplyr::select(mz, time, any_of(c("Components", "Outcome")), any_of(c("Pvalue_a", "P.value")), any_of(c("t_a", "tstat"))) %>% 
        set_names(c("mz", "time", "Components", "Pvalue_a", "t_a")) %>%
        dplyr::mutate(P_fdr = p.adjust(Pvalue_a, method="BH"))  %>% 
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
    print(str_c("NO authentic metabolites have been annotated for positive mode in ", exposure, "_", window, "_", visit))
    neg.ant = data.table()
  } else {
    neg[ovlp.neg$index.A,] %>% 
      cbind(
      c18_cfm[ovlp.neg$index.B, c(5, 6, 3, 4, 2)] %>% 
        set_names(c("mz_confirm", "rt_confirm", "HMDB_monoisotopic_mass", "Adduct", "Metabolite_name"))
      ) %>% 
      dplyr::mutate(MWAS_grp = str_c(exposure, "_", window, "_", visit), 
                    Exposure = exposure,
                    Window = window,
                    Visit = visit, 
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
    print(str_c("NO authentic metabolites have been annotated for positive mode in ", exposure, "_", window, "_", visit))
    pos.ant = data.table()
  } else {
    pos[ovlp.pos$index.A,] %>% 
      cbind(
      hilic_cfm[ovlp.pos$index.B, c(5, 6, 3, 4, 2)] %>% 
        set_names(c("mz_confirm", "rt_confirm", "HMDB_monoisotopic_mass", "Adduct", "Metabolite_name"))
      ) %>% 
      dplyr::mutate(MWAS_grp = str_c(exposure, "_", window, "_", visit), 
                    Exposure = exposure,
                    Window = window,
                    Visit = visit, 
                    Mode = "Positive") -> pos.ant
  } 
  # combine negative and positive results together
  rbind(neg.ant, pos.ant) -> ant

  return(ant)
}


# 4 Execute function----
# Create output folder
if(!file.exists(str_c(outpath,"/DataAnalysis_6_Metabolite_annotation_XtoM"))){
  dir.create(str_c(outpath,"/DataAnalysis_6_Metabolite_annotation_XtoM"))
}

visits = c("v1", "v2")
exposures = c("PM25", "CO", "NOx", "mixture")
windows = c("1m", "3m", "6m", "1y", "cpt")

## 4.1 execute: raw p <0.05----
res.ant_raw0.05 = purrr::pmap(list(
                      rep(visits, each = length(exposures)*length(windows)), 
                      rep(exposures, times = length(visits)*length(windows)),
                      rep(rep(windows, each = length(exposures)), times = length(visits)),
                      rep("raw", times = length(exposures)*length(windows)*length(visits)), 
                      rep(0.05, times = length(exposures)*length(windows)*length(visits))),
                      F_annotation)  %>% rbindlist
res.ant_raw0.05 %>% 
  fwrite(str_c(outpath,"/DataAnalysis_6_Metabolite_annotation_XtoM", 
              "/Annotated_metabolites_XtoM_thresholds_mz10ppm_rawp0.05.csv"))
res.ant_raw0.05$Metabolite_name %>% unique() %>% length()

## 4.2 execute: fdr p <0.2----
res.ant_fdr0.2 = purrr::pmap(list(
                      rep(visits, each = length(exposures)*length(windows)), 
                      rep(exposures, times = length(visits)*length(windows)),
                      rep(rep(windows, each = length(exposures)), times = length(visits)),
                      rep("fdr", times = length(exposures)*length(windows)*length(visits)), 
                      rep(0.2, times = length(exposures)*length(windows)*length(visits))),
                      F_annotation)  %>% rbindlist
res.ant_fdr0.2 %>% 
  fwrite(str_c(outpath,"/DataAnalysis_6_Metabolite_annotation_XtoM", 
              "/Annotated_metabolites_XtoM_thresholds_mz10ppm_fdr0.2.csv"))
res.ant_fdr0.2$Metabolite_name %>% unique() %>% length()


# 5- Draw plots for annotated chemicals using diffrent p-thresholds----
f_1 = function(data, p.class){
  tibble(Visit = c("v1", "v2"), N = c(0,0,0), P_threshold = rep(p.class, 2)) %>% 
    full_join(tibble(Exposure = c("PM25", "CO", "NOx", "mixture"), N = rep(0,4)), by = "N", relationship = "many-to-many") %>% 
    full_join(tibble(Window = c("1y", "6m", "3m", "1m", "cpt"), N = rep(0,5)), by = "N", relationship = "many-to-many") %>% 
    dplyr::select(Exposure, Window, Visit, N, P_threshold) -> tmp
  if(nrow(data)!=0){
    data %>% 
      group_by(Exposure, Window, Visit) %>% 
      summarise(N = unique(Metabolite_name) %>% length())  %>% 
      dplyr::mutate(P_threshold = p.class) -> tmp2
    tmp %>% 
      rows_update(tmp2, by = c("Exposure", "Visit", "Window"))
  }else if (nrow(data)==0) {
    tmp
  }
}
# execute
purrr::map2(list(res.ant_raw0.05, res.ant_fdr0.2), 
            list("raw0.05", "fdr0.2"),
            f_1) %>% rbindlist() -> plotdata
plotdata %<>% 
  dplyr::mutate(Visit = factor(Visit, levels = c("v1", "v2")), 
                P_threshold = factor(P_threshold, levels = c("raw0.05", "fdr0.2")), 
                Exposure = factor(Exposure, levels = c("CO", "NOx", "PM25", "mixture")), 
                Window = factor(Window, levels = c("1y", "6m", "3m", "1m", "cpt"))) %>% 
  arrange(Visit, P_threshold, Exposure, Window)

## 5.1-plot for PM25----
plotdata %>% 
  dplyr::filter(Exposure == "PM25") %>% 
  ggplot(aes(P_threshold, Window)) +
  geom_tile(aes(fill = N)) + 
  scale_fill_gradient(low = "white", high = "blue") + 
  facet_grid(Visit~.) + 
  ggtitle("Annotated number of metabolites in different p thresholds that associated with PM2.5")

ggsave(str_c(outpath, "/DataAnalysis_6_Metabolite_annotation_XtoM/Annotated_metabolites_counts_PM25", ".png"), height = 10, width = 10, dpi = 600)

## 5.2-plot for CO----
plotdata %>% 
  dplyr::filter(Exposure == "CO") %>% 
  ggplot(aes(P_threshold, Window)) +
  geom_tile(aes(fill = N)) + 
  scale_fill_gradient(low = "white", high = "blue") + 
  facet_grid(Visit~.) + 
  ggtitle("Annotated number of metabolites in different p thresholds that associated with CO")

ggsave(str_c(outpath, "/DataAnalysis_6_Metabolite_annotation_XtoM/Annotated_metabolites_counts_CO", ".png"), height = 10, width = 10, dpi = 600)

## 5.3-plot for NOx----
plotdata %>% 
  dplyr::filter(Exposure == "NOx") %>% 
  ggplot(aes(P_threshold, Window)) +
  geom_tile(aes(fill = N)) + 
  scale_fill_gradient(low = "white", high = "blue") + 
  facet_grid(Visit~.) + 
  ggtitle("Annotated number of metabolites in different p thresholds that associated with NOx")

ggsave(str_c(outpath, "/DataAnalysis_6_Metabolite_annotation_XtoM/Annotated_metabolites_counts_NOx", ".png"), height = 10, width = 10, dpi = 600)

## 5.4-plot for mixture----
plotdata %>% 
  dplyr::filter(Exposure == "mixture") %>% 
  ggplot(aes(P_threshold, Window)) +
  geom_tile(aes(fill = N)) + 
  scale_fill_gradient(low = "white", high = "blue") + 
  facet_grid(Visit~.) + 
  ggtitle("Annotated number of metabolites in different p thresholds that associated with TRAP mixture")

ggsave(str_c(outpath, "/DataAnalysis_6_Metabolite_annotation_XtoM/Annotated_metabolites_counts_mixture", ".png"), height = 10, width = 10, dpi = 600)


save.image(str_c(outpath, "/DataAnalysis_6_Metabolite_annotation_XtoM", 
                "/!Data_analysis_6_results.rdata"))
