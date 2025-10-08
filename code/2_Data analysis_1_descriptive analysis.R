rm(list=(ls()))
# 1- Prepare steps =====================================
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
               "qgcomp")

# Set work directory-----------------------
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs")
# Create output folder for results in TRAP-PTB
if(!file.exists(str_c(outpath,"/DataAnalysis_1_TRAP_PTB"))){
  dir.create(str_c(outpath,"/DataAnalysis_1_TRAP_PTB"))
}
if(!file.exists(str_c(outpath,"/Tables"))){
  dir.create(str_c(outpath,"/Tables"))
}

# 2-Import datasets ------------------
# demographic data
df = readRDS(str_c(outpath, "/1-ATL AA_Cleaned data_Demographics.rds"))

# air pollution data
# import and merge
read_csv(str_c(inpath, "/Air Pollution/0_Cleaned_data/ATL_AA_CO_average_level_N732.csv")) %>% 
  full_join(
read_csv(str_c(inpath, "/Air Pollution/0_Cleaned_data/ATL_AA_NOx_average_level_N732.csv")), 
  by = "subjectid") %>% 
  full_join(
read_csv(str_c(inpath, "/Air Pollution/0_Cleaned_data/ATL_AA_PM25_average_level_N732.csv")), 
  by = "subjectid") -> ap.data
# merge
df %>% 
  dplyr::filter(!is.na(GA_deli)) %>% # select participants with live births
  left_join(ap.data, by = "subjectid") -> df # merged air pollution data containing participants with first visit
colnames(df)

# check TRAP distribution among whole population
df %>% 
  dplyr::select(contains(c("CO_avg", "PM25_avg", "NOx_avg")))  %>% 
  dplyr::select(contains(c("1y.visit", "6m.visit", "3m.visit", "1m.visit", "cpt.visit"))) %>% 
  pivot_longer(cols = everything(), names_to = "Ap_components", values_to = "value") %>% 
  ggplot(aes(x = value, group = Ap_components)) + 
  geom_histogram(fill = "grey", position = "identity") + 
  facet_wrap(~Ap_components, scales = "free", ncol = 5) + 
  labs(
    title = "Distributions of TRAP in various exposure time frames (N=608)",
    x = "TRAP non-scaled concentrations",
    y = "Freq"
  )
# export figure
ggsave(str_c(outpath, "/DataAnalysis_1_TRAP_PTB", 
       "/TRAP distribution_N608.png"), 
       dpi = 600)

# 3 Descriptive analysis ------------------
## 3.1 TableOne: for demographics -----------------
# of note: in 2.3.1, here we did not exclude participants without TRAP data
tt = c("age_enrollment", "FirstPrenatalBMI", "TobaccoUse_MRorSR", "MarijuanaUse_MRorSR", "AlcoholUse_MRorSR", # covariates in DAG
       "infant_sex", "gasamp1_wk.10", "gasamp2_wk.10", # modifiers
       "income_3cat", "insurrance", "Education_3.level", "parity_3cat", # other covariates
       "gh", "gdm", # other complications
       "GA_deli") 
cat = c("TobaccoUse_MRorSR", "MarijuanaUse_MRorSR", "AlcoholUse_MRorSR", # covariates in DAG
       "infant_sex", # modifiers
       "income_3cat", "insurrance", "Education_3.level", "parity_3cat", # other covariates
       "gh", "gdm") # other complications

# create TableOne: AllPTBcsAllTerm
tab1 <-  print(CreateTableOne(vars = tt, strata = "AllPTBvsAllTerm",# here we use All term birth as control group, to show whole participants in our study
                              data = df, factorVars = cat,
                              includeNA = FALSE),
               exact = c("gdm"),
               # nonnormal = c(),
               showAllLevels = TRUE)
rownames(tab1)  %>% as_tibble()  %>%
  cbind(tab1 %>% as_tibble()) %>%
  as_tibble() %>%
  set_names(c("Variables", "Levels","AllTerm", "Preterm", "Pvalue", "Test type")) %>%
writexl::write_xlsx(stringr::str_c(outpath,"/DataAnalysis_1_TRAP_PTB", 
                                  "/TableOne_1_DescriptiveResults_AllPTBvsAllTerm.xlsx"))

# subset data containing both air pollution data and live birth information
df %>% 
  dplyr::filter(!is.na(PM25_avg_1m.visit1)) %>% 
  dplyr::select(subjectid:SpPTBvsHealthyTerm, matches("(1y|6m|3m|1m|cpt).visit1")) -> tmp_v1 # N=547 participants have both [air pollution data] and [live birth delivery] information
colnames(tmp_v1) = str_replace(colnames(tmp_v1), "\\.visit1$", "")

df %>% 
  dplyr::filter(!is.na(PM25_avg_1m.visit2)) %>% 
  dplyr::select(subjectid:SpPTBvsHealthyTerm, matches("(1y|6m|3m|1m|cpt).visit2")) -> tmp_v2 # N=405 participants have both [air pollution data] and [live birth delivery] information
colnames(tmp_v2) = str_replace(colnames(tmp_v2), "\\.visit2$", "")

## 3.2 TRAP correlation patterns ------------------------------
# you could see the correlation patterns of 
 # these air pollution constituents wre VERY HIGH, so we 
 # did not export results for them.
tmp_v1 %>% dplyr::select(contains("_1y")) %>% cor(method = "spearman")
# spearmen cortest results
cor.mtest <- function(mat, conf.level = 0.95) {
  mat <- as.matrix(mat)
  n <- ncol(mat)
  p.mat <- matrix(NA, n, n)
  diag(p.mat) <- 0
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      tmp <- cor.test(mat[, i], mat[, j], method = "spearman", conf.level = conf.level)
      p.mat[i, j] <- p.mat[j, i] <- tmp$p.value
    }
  }
  colnames(p.mat) <- rownames(p.mat) <- colnames(mat)
  p.mat
}
cor.mtest(tmp_v1 %>% dplyr::select(contains("_1y")), conf.level = 0.95)
cor.mtest(tmp_v1 %>% dplyr::select(contains("_6m")), conf.level = 0.95)
cor.mtest(tmp_v1 %>% dplyr::select(contains("_3m")), conf.level = 0.95)
cor.mtest(tmp_v1 %>% dplyr::select(contains("_1m")), conf.level = 0.95)
cor.mtest(tmp_v1 %>% dplyr::select(contains("_cc")), conf.level = 0.95)
cor.mtest(tmp_v2 %>% dplyr::select(contains("_1y")), conf.level = 0.95)
cor.mtest(tmp_v2 %>% dplyr::select(contains("_6m")), conf.level = 0.95)
cor.mtest(tmp_v2 %>% dplyr::select(contains("_3m")), conf.level = 0.95)
cor.mtest(tmp_v2 %>% dplyr::select(contains("_1m")), conf.level = 0.95)
cor.mtest(tmp_v2 %>% dplyr::select(contains("_cc")), conf.level = 0.95)
# test 
corrplot(tmp_v1 %>% dplyr::select(contains("_1y")) %>% cor.mtest(conf.level = 0.95),
         method = "circle", type = "upper", 
         col = colorRampPalette(c("blue", "white", "red"))(200), 
         title = "Correlation Matrix")

## 3.3 Gestational age related descriptives---------------------------------------
# tmp_v1$TobaccoUse_MRorSR %>% table(useNA = "always")
# tmp_v1$MarijuanaUse_MRorSR %>% table(useNA = "always")
tmp_v1 %<>% 
  dplyr::mutate(TAM_comb = case_when(TobaccoUse_MRorSR == "Yes"| MarijuanaUse_MRorSR == "Yes" ~ 1, 
                                     TRUE ~ 0), 
                TAM_comb = factor(TAM_comb, labels = c("No", "Yes"), levels = c(0, 1)))
tmp_v2 %<>% 
  dplyr::mutate(TAM_comb = case_when(TobaccoUse_MRorSR == "Yes"| MarijuanaUse_MRorSR == "Yes" ~ 1, 
                                     TRUE ~ 0), 
                TAM_comb = factor(TAM_comb, labels = c("No", "Yes"), levels = c(0, 1)))
# tmp_v1 and tmp_v2 will be used for the following associations analysis
# export 
tmp_v1 %>% 
  saveRDS(str_c(outpath, "/DataAnalysis_1_TRAP_PTB", 
                "/!Data_for_downstream_DataAnalysis_2_visit1.rds"))
tmp_v2 %>% 
  saveRDS(str_c(outpath, "/DataAnalysis_1_TRAP_PTB", 
                "/!Data_for_downstream_DataAnalysis_2_visit2.rds"))

# plot
tmp_v1 %>% 
  dplyr::select(birthga)  %>% 
  dplyr::mutate(birthga_log2 = log2(birthga), birthga_log10 = log10(birthga)) %>% 
  pivot_longer(cols = everything(), names_to = "treatment", values_to = "value") %>% 
  ggplot(aes(x = value), group = treatment) + 
  geom_histogram(fill = "grey", position = "identity") + 
  facet_grid(.~treatment, scales = "free") +
  labs(
    title = "Distributions of gestational age in various log-transformations (N=547)",
    x = "TRAP (non)transformed non-scaled concentrations",
    y = "Freq"
  )
ggsave(str_c(outpath, "/DataAnalysis_1_TRAP_PTB", 
       "/Gestational_age_Distributions_with_Log_transformations_v1.png"), 
       width = 12, 
       height = 6,
       dpi = 600)


# 4-Finalize datasets, export for SAS codes and downstream analysis -----
# Import demographic data
readRDS(str_c(outpath, "/DataAnalysis_1_TRAP_PTB", 
              "/!Data_for_downstream_DataAnalysis_2_visit1.rds")) -> df_v1
readRDS(str_c(outpath, "/DataAnalysis_1_TRAP_PTB", 
              "/!Data_for_downstream_DataAnalysis_2_visit2.rds")) -> df_v2

# Import prossessed metabolomic data
# C18
fread(str_c(outpath, 
            "/Met2020_C18_for.MWAS.csv"), 
      col.names = function(x) ifelse(x == "", NULL, x))  -> mdt_c18
mdt_c18 = mdt_c18[, -1] # remove row index
# impute missing values as [min/2]
mdt_c18 %<>% 
  dplyr::mutate(across(all_of(matches("V\\d+")), ~ifelse(is.na(.x), min(.x/2, na.rm = TRUE), .x)))
# merge with demographic data
df_v1 %>% 
  left_join(mdt_c18, by = "subjectid") %>% 
  dplyr::filter(visit == 1) -> df_c18.1 # N = 326
df_v2 %>% 
  left_join(mdt_c18, by = "subjectid") %>% 
  dplyr::filter(visit == 2) -> df_c18.2 # N = 270
rbind(df_c18.1, df_c18.2) -> df_c18.12 # N = 596

# HILIC
fread(str_c(outpath, 
            "/Met2020_HILIC_for.MWAS.csv"), 
      col.names = function(x) ifelse(x == "", NULL, x))  -> mdt_hilic
mdt_hilic = mdt_hilic[, -1] # remove row index
# impute missing values as [min/2]
mdt_hilic %<>% 
  dplyr::mutate(across(all_of(matches("V\\d+")), ~ifelse(is.na(.x), min(.x/2, na.rm = TRUE), .x)))
# merge with demographic data
df_v1 %>% 
  left_join(mdt_hilic, by = "subjectid") %>% 
  dplyr::filter(visit == 1) -> df_hilic.1 # N = 326
df_v2 %>% 
  left_join(mdt_hilic, by = "subjectid") %>% 
  dplyr::filter(visit == 2) -> df_hilic.2 # N = 270
rbind(df_hilic.1, df_hilic.2) -> df_hilic.12 # N = 596

# save image ----
save.image(str_c(outpath, "/DataAnalysis_2_Metabolome_PTB", 
                          "/!Data_for_DataAnalysis_3.rdata"))

################################################################################################
# #EXPORT: save csv file for inverse-gaussian models using SAS software
if(!file.exists(str_c(outpath,"/DataAnalysis_2_Metabolome_PTB/SASdata"))){
  dir.create(str_c(outpath,"/DataAnalysis_2_Metabolome_PTB/SASdata"))
}
# c18
df_c18.12 %>% 
  colnames() -> colnames
str_replace_all(colnames, "\\.", "_") -> colnames
df_c18.12 %>% 
  set_names(colnames) -> df_c18.12 # replace names containing . with _
df_c18.12 %>% 
  haven::write_sas(str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/SASdata", 
                "/data_c18.sas7bdat"))
df_hilic.12 %>% 
  colnames() -> colnames
str_replace_all(colnames, "\\.", "_") -> colnames
df_hilic.12 %>% 
  set_names(colnames) -> df_hilic.12 # replace names containing . with _
df_hilic.12 %>% 
  haven::write_sas(str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/SASdata", 
                "/data_hilic.sas7bdat"))
##################################################################################################
