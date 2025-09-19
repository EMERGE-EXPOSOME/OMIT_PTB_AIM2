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
# Import demographic data-----------------------
df = readRDS(str_c(outpath, "/1-ATL AA_Cleaned data_Demographics.rds"))

# 2- Air pollution data -------------------------
##  first visit - import and merge-----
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


# 2.3 Descriptive analysis ------------------
## 2.3.1 TableOne: for demographics -----------------
# of note: in 2.3.1, here we did not exclude participants without TRAP data
tt = c("age_enrollment", "FirstPrenatalBMI", "TobaccoUse_MRorSR", "MarijuanaUse_MRorSR", "AlcoholUse_MRorSR", # covariates in DAG
       "infant_sex", "gasamp1_wk.10", "gasamp2_wk.10", # modifiers
       "income_3cat", "insurrance", "Education_3.level", "parity_3cat", # other covariates
       "c_htn", "gh", "gdm", # other complications
       "GA_deli") 
cat = c("TobaccoUse_MRorSR", "MarijuanaUse_MRorSR", "AlcoholUse_MRorSR", # covariates in DAG
       "infant_sex", # modifiers
       "income_3cat", "insurrance", "Education_3.level", "parity_3cat", # other covariates
       "c_htn", "gh", "gdm") # other complications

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
# create TableOne: AllPTBcsAllFullTerm
tab1 <-  print(CreateTableOne(vars = tt, strata = "AllPTBvsFullTerm", 
                              data = df, factorVars = cat,
                              includeNA = FALSE),
               exact = c("gdm", "c_htn"),
               # nonnormal = c(),
               showAllLevels = TRUE)
rownames(tab1)  %>% as_tibble()  %>%
  cbind(tab1 %>% as_tibble()) %>%
  as_tibble() %>%
  set_names(c("Variables", "Levels","FullTerm", "Preterm", "Pvalue", "Test type")) %>%
writexl::write_xlsx(stringr::str_c(outpath,"/DataAnalysis_1_TRAP_PTB", 
                                  "/TableOne_2_DescriptiveResults_AllPTBvsFullTerm.xlsx"))
# create TableOne: SpPTBvsHealthyTerm
tab1 <-  print(CreateTableOne(vars = tt, strata = "SpPTBvsHealthyTerm",# here we use All term birth as control group, to show whole participants in our study
                              data = df, factorVars = cat,
                              includeNA = FALSE),
               exact = c("gdm", "c_htn", "gh", "AlcoholUse_MRorSR"),
               # nonnormal = c(),
               showAllLevels = TRUE)
rownames(tab1)  %>% as_tibble()  %>%
  cbind(tab1 %>% as_tibble()) %>%
  as_tibble() %>%
  set_names(c("Variables", "Levels","HealthyTerm", "SpPTB", "Pvalue", "Test type")) %>%
writexl::write_xlsx(stringr::str_c(outpath,"/DataAnalysis_1_TRAP_PTB", 
                                  "/TableOne_3_DescriptiveResults_SpPTBvsHealthyTerm.xlsx"))
# create TableOne: SpPTBvsHealthyFullTerm
tab1 <-  print(CreateTableOne(vars = tt, strata = "SpPTBvsHealthyFullTerm",# here we use All term birth as control group, to show whole participants in our study
                              data = df, factorVars = cat,
                              includeNA = FALSE),
              exact = c("gdm", "c_htn", "gh", "AlcoholUse_MRorSR", "insurrance"),
               # nonnormal = c(),
               showAllLevels = TRUE)
rownames(tab1)  %>% as_tibble()  %>%
  cbind(tab1 %>% as_tibble()) %>%
  as_tibble() %>%
  set_names(c("Variables", "Levels","HealthyFullTerm", "SpPTB", "Pvalue", "Test type")) %>%
writexl::write_xlsx(stringr::str_c(outpath,"/DataAnalysis_1_TRAP_PTB", 
                                  "/TableOne_4_DescriptiveResults_SpPTBvsHealthyFullTerm.xlsx"))

## 2.3.2 TRAP among different outcome groups--------
# make plotdata
df %>% 
  dplyr::filter(!is.na(PM25_avg_1m.visit1)) %>% 
  dplyr::select(subjectid:SpPTBvsHealthyTerm, matches("(1y|6m|3m|1m|cpt).visit1")) -> tmp_v1 # N=547 participants have both [air pollution data] and [live birth delivery] information
colnames(tmp_v1) = str_replace(colnames(tmp_v1), "\\.visit1$", "")

df %>% 
  dplyr::filter(!is.na(PM25_avg_1m.visit2)) %>% 
  dplyr::select(subjectid:SpPTBvsHealthyTerm, matches("(1y|6m|3m|1m|cpt).visit2")) -> tmp_v2 # N=405 participants have both [air pollution data] and [live birth delivery] information
colnames(tmp_v2) = str_replace(colnames(tmp_v2), "\\.visit2$", "")
### 2.3.2.1 first visit ----

# loop function 
var = "AllPTBvsFullTerm"
visit = "v1"
BoxPlot = function(var, visit){
  switch(visit,
         "v1" = {
          tmp = tmp_v1
          },  
         "v2" = {
          tmp = tmp_v2
          }
        )
  
  tmp %>% 
  dplyr::select(contains(c("CO_avg", "PM25_avg", "NOx_avg")), # TRAP
                infant_sex, income_3cat, insurrance, Education_3.level, 
                AllPTBvsFullTerm, AllPTBvsAllTerm, SpPTBvsHealthyFullTerm, SpPTBvsHealthyTerm, 
                birthga)  %>% 
  pivot_longer(cols = contains(c("CO_avg", "PM25_avg", "NOx_avg")), names_to = "TRAPs", values_to = "value") %>% 
  dplyr::mutate(TRAPs = factor(TRAPs, 
                               levels = tmp %>% 
                               dplyr::select(contains(c("CO_avg", "PM25_avg", "NOx_avg"))) %>% 
                               colnames()))  -> plotdata
  # extract maximum range of plot
  plotdata %>% 
    dplyr::mutate(subgrp = str_extract(TRAPs, "\\w+(?=_avg_)"), 
                  tms = str_extract(TRAPs, "(?<=_avg_)\\w+")) %>% 
    dplyr::filter(subgrp  %in% c("CO")) ->  a
  max_y_range = max(log2(a$value)) - min(log2(a$value))

  plotdata %>% 
    dplyr::select(any_of(var), TRAPs, value)  %>% 
    set_names(c("var", "TRAPs", "value")) %>% 
    dplyr::filter(!is.na(var)) -> a
  
  comparisons = combn(unique(as.numeric(a$var)), 2, simplify = FALSE)
  a %>% 
    dplyr::mutate(subgrp = str_extract(TRAPs, "\\w+(?=_avg_)"), 
                  tms = str_extract(TRAPs, "(?<=_avg_)\\w+")) %>% 
    dplyr::filter(subgrp  %in% c("CO", "NOx", "PM25")) %>%
    ggplot(aes(x = var, y = log2(value), fill = var)) + 

     geom_half_violin(aes(fill=var, color=var),trim=FALSE, side="r") + # half violin
      geom_half_dotplot(aes(x=as.numeric(var) - 0.07, fill=var, color=NA),
                        alpha = 0.2, method="histodot", 
                        #binwidth = 0.02,
                        dotsize =  0.3*(max(log2(plotdata$value)) - min(log2(plotdata$value)))/max_y_range,
                        stackdir="down", stackratio = 0.28, 
                        position = position_jitter(height = .03, width = .005)) + #half dot plot
      geom_boxplot(color="black",fill="white", outlier.colour = NA, width=0.1) + # box
      stat_compare_means(comparisons = comparisons, label = "p.signif") + 
      guides(fill=FALSE, color=FALSE) + 
      theme( #plot parameters
          panel.border = element_rect(fill=NA,color="black", size=0.7, linetype="solid"),
          panel.background=element_blank(),
          axis.text = element_text(size = 11, family = "serif", color = "black", face = "plain"),
          axis.title = element_text(size = 15, family = "serif", color = "black", face = "plain"))+
      coord_cartesian()+
    scale_fill_manual(values=c("#E69F00", "#56B4E9", "#a33c30")) + 
    scale_color_manual(values=c("#E69F00", "#56B4E9", "#a33c30")) + 
    facet_grid(subgrp~tms ,scales = "free_y") +  
      labs(
        title = str_c("Distributions of TRAP of various exposure windows among group: ", var, " and visit: ", visit),
        y = "log2(TRAP) transformed non-scaled concentrations",
        x = var)
  ddpcr::quiet(
  ggsave(str_c(outpath, "/DataAnalysis_1_TRAP_PTB", 
         "/TRAP_comparison_among_[", var, "]_", visit, "_.png"), 
         width = 16, 
         height = 10,
         dpi = 600)
  )
  print(str_c("Distributions of TRAP of various exposure windows among group: ", var, " and visit: ", visit, " accomplished!"))
}

# execute visit1
map2(c("infant_sex", "income_3cat", "insurrance", "Education_3.level", 
      "AllPTBvsFullTerm", "AllPTBvsAllTerm", 
      "SpPTBvsHealthyFullTerm", "SpPTBvsHealthyTerm"),
     rep("v1", 8), 
     BoxPlot)

# execute visit2
map2(c("infant_sex", "income_3cat", "insurrance", "Education_3.level", 
      "AllPTBvsFullTerm", "AllPTBvsAllTerm", 
      "SpPTBvsHealthyFullTerm", "SpPTBvsHealthyTerm"),
     rep("v2", 8), 
     BoxPlot)

# For gestational age
var = "birthga"
tmp_v1 %>% 
dplyr::select(contains(c("CO_avg", "PM25_avg", "NOx_avg")), # TRAP
              infant_sex, income_3cat, insurrance, Education_3.level, 
              AllPTBvsFullTerm, AllPTBvsAllTerm, SpPTBvsHealthyFullTerm, SpPTBvsHealthyTerm, 
              birthga)  %>% 
pivot_longer(cols = contains(c("CO_avg", "PM25_avg", "NOx_avg")), names_to = "TRAPs", values_to = "value") %>% 
dplyr::mutate(TRAPs = factor(TRAPs, 
                             levels = tmp_v1 %>% 
                             dplyr::select(contains(c("CO_avg", "PM25_avg", "NOx_avg"))) %>% 
                             colnames()))  -> plotdata
plotdata %>% 
  dplyr::select(any_of(var), TRAPs, value)  %>% 
  set_names(c("var", "TRAPs", "value")) %>% 
  dplyr::filter(!is.na(var)) -> a
a %>% 
  dplyr::mutate(subgrp = str_extract(TRAPs, "\\w+(?=_avg_)"), 
                tms = str_extract(TRAPs, "(?<=_avg_)\\w+")) %>% 
  dplyr::filter(subgrp  %in% c("CO", "NOx", "PM25")) %>%
  ggplot(aes(x = var, y = log2(value), fill = var)) + 
  geom_point(color="grey",fill="white") + 
  geom_smooth(method = "lm", color = "#e64343", fill = "#3939f1", alpha = 0.1) + 
  stat_regline_equation(aes(label = ..eq.label..)) +  # Add regression equation
  stat_cor(aes(label = ..p.label..), label.x.npc = "left", label.y.npc = "bottom") + 
  facet_grid(subgrp~tms ,scales = "free_y") 
ggsave(str_c(outpath, "/DataAnalysis_1_TRAP_PTB", 
       "/TRAP_distributions_among_[", var, "]_v1.png"), 
       width = 20, 
       height = 12,
       dpi = 600)

tmp_v2 %>% 
  dplyr::select(contains(c("CO_avg", "PM25_avg", "NOx_avg")), # TRAP
              infant_sex, income_3cat, insurrance, Education_3.level, 
              AllPTBvsFullTerm, AllPTBvsAllTerm, SpPTBvsHealthyFullTerm, SpPTBvsHealthyTerm, 
              birthga)  %>% 
  pivot_longer(cols = contains(c("CO_avg", "PM25_avg", "NOx_avg")), names_to = "TRAPs", values_to = "value") %>% 
  dplyr::mutate(TRAPs = factor(TRAPs, 
                             levels = tmp_v2 %>% 
                             dplyr::select(contains(c("CO_avg", "PM25_avg", "NOx_avg"))) %>% 
                             colnames()))  -> plotdata
plotdata %>% 
   dplyr::select(any_of(var), TRAPs, value)  %>% 
   set_names(c("var", "TRAPs", "value")) %>% 
   dplyr::filter(!is.na(var)) -> a
a %>% 
  dplyr::mutate(subgrp = str_extract(TRAPs, "\\w+(?=_avg_)"), 
                tms = str_extract(TRAPs, "(?<=_avg_)\\w+")) %>% 
  dplyr::filter(subgrp  %in% c("CO", "NOx", "PM25")) %>%
  ggplot(aes(x = var, y = log2(value), fill = var)) + 
  geom_point(color="grey",fill="white") + 
  geom_smooth(method = "lm", color = "#e64343", fill = "#3939f1", alpha = 0.1) + 
  stat_regline_equation(aes(label = ..eq.label..)) +  # Add regression equation
  stat_cor(aes(label = ..p.label..), label.x.npc = "left", label.y.npc = "bottom") + 
  facet_grid(subgrp~tms ,scales = "free_y") 
ggsave(str_c(outpath, "/DataAnalysis_1_TRAP_PTB", 
        "/TRAP_distributions_among_[", var, "]_v2.png"), 
        width = 20, 
        height = 12,
        dpi = 600)

# 2.2.3 TRAP correlation patterns ------------------------------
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


# 2.3 Association analysis---------------------------------------
tmp_v1$TobaccoUse_MRorSR %>% table(useNA = "always")
tmp_v1$AlcoholUse_MRorSR %>% table(useNA = "always")
tmp_v1$MarijuanaUse_MRorSR %>% table(useNA = "always")
tmp_v1 %<>% 
  dplyr::mutate(TAM_comb = case_when(TobaccoUse_MRorSR == "Yes"| MarijuanaUse_MRorSR == "Yes" ~ 1, 
                                     TRUE ~ 0), 
                TAM_comb = factor(TAM_comb, labels = c("No", "Yes"), levels = c(0, 1)))
tmp_v2 %<>% 
  dplyr::mutate(TAM_comb = case_when(TobaccoUse_MRorSR == "Yes"| MarijuanaUse_MRorSR == "Yes" ~ 1, 
                                     TRUE ~ 0), 
                TAM_comb = factor(TAM_comb, labels = c("No", "Yes"), levels = c(0, 1)))
# tmp_v1 and tmp_v2 will be used for the following associations (between TRAP and PTB) analysis

## 2.3.1 single pollutant-------- 
### 2.3.1.1 visit1 ----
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
### 2.3.1.2 visit2 (actually no need to do this) ----
tmp_v2 %>% 
  dplyr::select(birthga)  %>% 
  dplyr::mutate(birthga_log2 = log2(birthga), birthga_log10 = log10(birthga)) %>% 
  pivot_longer(cols = everything(), names_to = "treatment", values_to = "value") %>% 
  ggplot(aes(x = value), group = treatment) + 
  geom_histogram(fill = "grey", position = "identity") + 
  facet_grid(.~treatment, scales = "free") +
  labs(
    title = "Distributions of gestational age in various log-transformations (N=405)",
    x = "TRAP (non)transformed non-scaled concentrations",
    y = "Freq"
  )
ggsave(str_c(outpath, "/DataAnalysis_1_TRAP_PTB", 
       "/Gestational_age_Distributions_with_Log_transformations_v2.png"), 
       width = 12, 
       height = 6,
       dpi = 600)

