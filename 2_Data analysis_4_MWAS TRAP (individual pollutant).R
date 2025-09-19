rm(list=(ls()))
# 1- Prepare steps -------------------------------------
# load package ---------
pacman::p_load("readxl", 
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
               "ggpubr", 
               "corrplot", 
               "glue", 
               "qgcomp", 
               "data.table", 
               "lme4", 
               "lmerTest", 
               "statmod")
# set work directory----------
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs")
# outpath <- str_c(getwd(), "")

# Create output folder for the upcoming MWAS results of traffic-related air pollution and metabolomic signatures
if(!file.exists(str_c(outpath,"/DataAnalysis_3_AirPollution_Metabolome"))){
  dir.create(str_c(outpath,"/DataAnalysis_3_AirPollution_Metabolome"))
}
# import data
load(str_c(outpath, "/DataAnalysis_2_Metabolome_PTB/!Data_for_DataAnalysis_3.rdata"))

# data for c18 column------
df_c18.1 # observations with metabolomic data in 1st visit
df_c18.2 # observations with metabolomic data in 2nd visit
df_c18.12 # total (1st + 2nd visit)

# data for hilic column------
df_hilic.1 # 1st visit
df_hilic.2 # 2nd visit
df_hilic.12 # 1st + 2nd visit


df_c18.2$SpPTBvsHealthyFullTerm %>% table(useNA = "always")
# create TableOne-----
# of note: in 2.3.1, here we did not exclude participants without TRAP data
tt = c("age_enrollment", "FirstPrenatalBMI", "TAM_comb", # covariates in DAG
       "infant_sex", "gasamp1_wk.10", "gasamp2_wk.10", # modifiers
       "income_3cat", "insurrance", "Education_3.level", "parity_3cat", # other covariates
       "c_htn", "gh", "gdm", # other complications
       "GA_deli", "preterm_3cat") 
cat = c("TAM_comb", # covariates in DAG
       "infant_sex", # modifiers
       "income_3cat", "insurrance", "Education_3.level", "parity_3cat", # other covariates
       "c_htn", "gh", "gdm", "preterm_3cat") # other complications

# create TableOne visit1 ----
tab1 <-  print(CreateTableOne(vars = tt, 
                              data = df_c18.1, factorVars = cat,
                              includeNA = FALSE),
               # exact = c("gdm"),
               # nonnormal = c(),
               showAllLevels = TRUE)
rownames(tab1)  %>% as_tibble()  %>%
  cbind(tab1 %>% as_tibble()) %>%
  as_tibble() %>%
  set_names(c("Variables", "Levels","Stats")) %>%
  writexl::write_xlsx(stringr::str_c(outpath,"/Tables", 
                                  "/TableOne_visit1.xlsx"))
# create TableOne visit2 ----
tab2 <-  print(CreateTableOne(vars = tt, 
                              data = df_c18.2, factorVars = cat,
                              includeNA = FALSE),
               # exact = c("gdm"),
               # nonnormal = c(),
               showAllLevels = TRUE)
rownames(tab2)  %>% as_tibble()  %>%
  cbind(tab2 %>% as_tibble()) %>%
  as_tibble() %>%
  set_names(c("Variables", "Levels","Stats")) %>%
  writexl::write_xlsx(stringr::str_c(outpath,"/Tables", 
                                  "/TableOne_visit2.xlsx"))

###You are now ready for the MWAS data analysis----

# 2- Metabolomics-wide Association Study (MWAS)------------------------------

# test = df_c18.1[, 1:150] # subset smaller data to test the customized fuction is workable
# 2.1 cross-sectional setting --------------------
Ex.coef.cros = function(
  expo = "PM25_avg_6m", # air pollution features
  gasamp = "gasamp2_wk.10" # gestational age when blood samples were collected for metabolome measurements
  ){
 
  # assign data
  switch(gasamp, 
    "gasamp1_wk.10" = { # 1st visit
      data_c18 = df_c18.1 
      data_hilic = df_hilic.1 
    }, 
    "gasamp2_wk.10" = { # 2nd visit
      data_c18 = df_c18.2 
      data_hilic = df_hilic.2
    })
  
  #create list to store results
  res = list(l1=list(), l2 = list())
  names(res) = c("c18", "hilic")

  # c18------------
  data_c18 %>% dplyr::select(all_of(expo)) -> X
  data_c18 %>% dplyr::select(matches("V\\d+")) -> M
  data_c18 %>% dplyr::select(all_of(gasamp), 
                             all_of(c("age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level",
                                      "infant_sex", "income_3cat", "parity_3cat",  "c_htn", "gh"))) -> C
  df <- dplyr::bind_cols(X, M, C)
  name <- colnames(M)

  #loop function
  F1 = function(
      meta,# metabolites
      name # name of metabolites
  ){
      
      # name = "V6465"
      # meta = df$V6465
    
      #continuous exposures, IQR change
      IQR = quantile(as.matrix(df[,expo]),0.75) - quantile(as.matrix(df[,expo]),0.25)

      #1. crude coef and 95% CI
      tmp = NULL
      eqt = paste(name, " ~ ", expo)
      fit <- lm(as.formula(eqt), data = df)
      tmp <- summary(fit)$coefficients
      if(is.null(tmp) | !(expo %in% row.names(tmp))){
        # in some cases, model may not fit (due to low variance of specific metabolites)
        # so we need to assign tmp1 as follow:
        tmp1 <- cbind(cCoef = NA,
                      LCI_c = NA,
                      UCI_c = NA,
                      t_c = NA,
                      Pvalue_c = NA)
        print(str_c("Warning!! metabolite [", name, "] could not fit raw models for ", expo, " due to low variates !"))
      }else{
        tmp1 <- cbind(cCoef = coef(fit)[[2]]*IQR,
                      LCI_c = confint.default(fit)[2,1]*IQR,
                      UCI_c = confint.default(fit)[2,2]*IQR, 
                      t_c = tmp[2,3],
                      Pvalue_c = tmp[2,4])
      }

      tmp = NULL
      #2. adjusted coef and 95% CI
      eqt = paste(name, " ~ ", expo, " + ", gasamp, " + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
        # + parity_3cat + c_htn +  gh # additional covariates
        # + income_3cat # significant covariates with both air pollution and PTB
      fit2 <- lm(as.formula(eqt), data = df)
      tmp <- summary(fit2)$coefficients
      if(is.null(tmp) | !(expo %in% row.names(tmp))){
        # in some cases, model may not fit (due to low variance of specific metabolites)
        # so we need to assign tmp1 as follow:
        tmp2 <- cbind(aCoef = NA,
                      LCI_a = NA,
                      UCI_a = NA, 
                      t_a = NA,
                      Pvalue_a = NA)
        print(str_c("Warning!! metabolite [", name, "] could not fit adjusted models for ", expo, " due to low variates !"))
      }else{      
        tmp2 <- cbind(aCoef = coef(fit2)[[2]]*IQR,
                      LCI_a = confint.default(fit2)[2,1]*IQR,
                      UCI_a = confint.default(fit2)[2,2]*IQR, 
                      t_a = tmp[2,3],
                      Pvalue_a = tmp[2,4])
      }
      #3. combine cCoef and aCoef
      cbind(tmp1, tmp2) %>% 
          tibble::as_tibble() %>% 
          dplyr::mutate(Components = name) %>% 
          dplyr::select(Components, everything()) -> tmp3
      return(tmp3)
    }
  # A TEST
  # purrr::map2_dfr(M[,6465:6470],colnames(M[,6465:6470]), ~F1(.x, .y))
  
  # execute for c18 column 
  res[["c18"]] <- purrr::map2_dfr(M, name, F1)
  gc()
  print(paste("Associatios between [c18] metabolites and ", expo," on  have been calculated!"))

  # hilic----------------
  data_hilic %>% dplyr::select(all_of(expo)) -> X
  data_hilic %>% dplyr::select(matches("V\\d+")) -> M
  data_hilic %>% dplyr::select(all_of(gasamp), 
                               all_of(c("age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level",
                                      "infant_sex", "income_3cat", "parity_3cat",  "c_htn", "gh"))) -> C
  df <- dplyr::bind_cols(X, M, C)
  name <- colnames(M)
  
  # A TEST
  # purrr::map2_dfr(M[,6465:6470],colnames(M[,6465:6470]), ~F1(.x, .y))

  # execute for hilic column 
  res[["hilic"]] <- purrr::map2_dfr(M, name, F1)
  gc()
  print(paste("Associatios between [hilic] metabolites and ", expo," on  have been calculated!"))

  return(res)
}

# 2.1.1 for single visit (v1)------------------------------------------
# execute
tictoc::tic()
future::plan(multisession, workers = 8)
furrr::future_map2(.x = c("PM25_avg_1y","PM25_avg_6m","PM25_avg_3m","PM25_avg_1m","PM25_avg_cpt", 
                          "NOx_avg_1y","NOx_avg_6m","NOx_avg_3m","NOx_avg_1m","NOx_avg_cpt",
                          "CO_avg_1y","CO_avg_6m","CO_avg_3m","CO_avg_1m","CO_avg_cpt"), 
                    .y = c(rep("gasamp1_wk.10", 15)), 
                    ~Ex.coef.cros(.x, .y)) -> out.APtoM.v1
names(out.APtoM.v1)=c("PM25_avg_1y","PM25_avg_6m","PM25_avg_3m","PM25_avg_1m","PM25_avg_cpt", 
            "NOx_avg_1y","NOx_avg_6m","NOx_avg_3m","NOx_avg_1m","NOx_avg_cpt",
            "CO_avg_1y","CO_avg_6m","CO_avg_3m","CO_avg_1m","CO_avg_cpt")
future::plan(sequential)
tictoc::toc() # ~ 1637 second


# ########### update cpt list elements ##################
# out.APtoM.v1 = readRDS(file = str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome", 
#                                    "/MWAS_AirPollution_Metabolome_visit1.rds"))
# out.APtoM.v1 %>% list.names()
# names(out.APtoM.v1)=c("PM25_avg_1y","PM25_avg_6m","PM25_avg_3m","PM25_avg_1m","PM25_avg_cpt", 
#             "NOx_avg_1y","NOx_avg_6m","NOx_avg_3m","NOx_avg_1m","NOx_avg_cpt",
#             "CO_avg_1y","CO_avg_6m","CO_avg_3m","CO_avg_1m","CO_avg_cpt")
# tictoc::tic()
# map2(.x = c("PM25_avg_cpt", "NOx_avg_cpt", "CO_avg_cpt"), 
#      .y = c(rep("gasamp1_wk.10", 3)), 
#      ~Ex.coef.cros(.x, .y)) -> new.cpt
# names(new.cpt)=c("PM25_avg_cpt", "NOx_avg_cpt","CO_avg_cpt")
# tictoc::toc() # ~ 900s
# out.APtoM.v1 = modifyList(out.APtoM.v1, new.cpt)
# ########### update cpt list elements end ##################

saveRDS(out.APtoM.v1, file = str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome", 
                                   "/MWAS_AirPollution_Metabolome_visit1.rds"))


# 2.1.2 for single visit (v2)------------------------------------------
# execute
tictoc::tic()
future::plan(multisession, workers = 8)
furrr::future_map2(.x = c("PM25_avg_1y","PM25_avg_6m","PM25_avg_3m","PM25_avg_1m","PM25_avg_cpt", 
                          "NOx_avg_1y","NOx_avg_6m","NOx_avg_3m","NOx_avg_1m","NOx_avg_cpt",
                          "CO_avg_1y","CO_avg_6m","CO_avg_3m","CO_avg_1m","CO_avg_cpt"), 
                   .y = c(rep("gasamp2_wk.10", 15)), 
                   ~Ex.coef.cros(.x, .y)) -> out.APtoM.v2
names(out.APtoM.v2)=c("PM25_avg_1y","PM25_avg_6m","PM25_avg_3m","PM25_avg_1m","PM25_avg_cpt", 
            "NOx_avg_1y","NOx_avg_6m","NOx_avg_3m","NOx_avg_1m","NOx_avg_cpt",
            "CO_avg_1y","CO_avg_6m","CO_avg_3m","CO_avg_1m","CO_avg_cpt")
future::plan(sequential)
tictoc::toc() # ~0.5 hours

# ########### update cpt list elements ##################
# out.APtoM.v2 = readRDS(file = str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome", 
#                                    "/MWAS_AirPollution_Metabolome_visit2.rds"))
# out.APtoM.v2 %>% list.names()
# names(out.APtoM.v2)=c("PM25_avg_1y","PM25_avg_6m","PM25_avg_3m","PM25_avg_1m","PM25_avg_cpt", 
#             "NOx_avg_1y","NOx_avg_6m","NOx_avg_3m","NOx_avg_1m","NOx_avg_cpt",
#             "CO_avg_1y","CO_avg_6m","CO_avg_3m","CO_avg_1m","CO_avg_cpt")
# tictoc::tic()
# map2(.x = c("PM25_avg_cpt", "NOx_avg_cpt", "CO_avg_cpt"), 
#      .y = c(rep("gasamp2_wk.10", 3)), 
#      ~Ex.coef.cros(.x, .y)) -> new.cpt
# names(new.cpt)=c("PM25_avg_cpt", "NOx_avg_cpt","CO_avg_cpt")
# tictoc::toc() # ~ 900s
# out.APtoM.v2 = modifyList(out.APtoM.v2, new.cpt)
# ########### update cpt list elements end ##################

# save rds file for further extraction
saveRDS(out.APtoM.v2, file = str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome", 
                                   "/MWAS_AirPollution_Metabolome_visit2.rds"))



save.image(str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome", 
                          "/!Data_for_DataAnalysis_4.rdata"))


############################################################################################


