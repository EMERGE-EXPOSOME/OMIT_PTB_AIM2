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
               "glue", 
               "qgcomp", 
               "data.table", 
               "lme4", 
               "lmerTest", 
               "statmod", 
               "R6", 
			         "tictoc")
# set work directory----------
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs")

# Create output folder for results in TRAP-PTB
if(!file.exists(str_c(outpath,"/DataAnalysis_3_AirPollution_Metabolome"))){
  dir.create(str_c(outpath,"/DataAnalysis_3_AirPollution_Metabolome"))
}
# import data
load(str_c(outpath, "/DataAnalysis_2_Metabolome_PTB", "/!Data_for_DataAnalysis_3.rdata"))

# data for c18------
df_c18.1 # 1st visit
df_c18.2 # 2nd visit
df_c18.12 # 1st + 2nd visit
# data for hilic------
df_hilic.1 # 1st visit
df_hilic.2 # 2nd visit
df_hilic.12 # 1st + 2nd visit

###Now, your feature table has been linked with the demographic/pollutant data. The final analytic database has been assembled 
###You are now ready for the MWAS data analysis

# 2- Metabolomics-wide Association Study ------------------------------

# 2.1.4 for air pollution mixture model (qgcomp)------------------
#scenario-1: cross-sectional setting---visit-1 (c18+hilic)
# data used: df_c18.1, df_hilic.1
#scenario-2: cross-sectional setting---visit-2 (c18+hilic)
# data used: df_c18.2, df_hilic.2
#scenario-3: longitudinal setting---visit-1 + visit-2 (c18+hilic)
# data used: df_c18.12, df_hilic.12

# Initialize a R6 object to store our results
res <- R6::R6Class(
  "res",
  lock_class = FALSE,
  lock_objects = FALSE
)

# # execute--------
# # for each air pollution component, we have five exposure windows, "1y", "6m", "3m", "1m", and "cpt"
# # "1y": one year prior first visit sample collection
# # "6m": six months prior first visit sample collection
# # "3m": three months prior first visit sample collection
# # "1m": one month prior first visit sample collection
# # "cpt": time period from conception date to first visit sample collection date

# function for scenario-1: first visit-------------------------
# test = df_c18.1[, 1:140]
# colnames(test)

Ex.qg.v1or2 = function(window = "6m", 
                       v="1"){
  # assign data
  switch(v, 
    "1"={
      data_c18 = df_c18.1
      data_hilic = df_hilic.1
    }, 
    "2"={
      data_c18 = df_c18.2
      data_hilic = df_hilic.2
    })
  
  #loop function
  # mname = "V2"
  # meta = df$V2
  F_1 = function(meta, mname){
    # assign equation
    switch(v, 
      "1"={
        coding = glue("{mname} ~ PM25_avg_{window} + CO_avg_{window} + NOx_avg_{window} + gasamp1_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
      }, 
      "2"={
        coding = glue("{mname} ~ PM25_avg_{window} + CO_avg_{window} + NOx_avg_{window} + gasamp2_wk.10 + infant_sex + age_enrollment + FirstPrenatalBMI + TAM_comb + Education_3.level")
      })
    # qgcomp 
    qgfit <- qgcomp.glm.noboot(
      as.formula(coding),
      expnms = c(glue("PM25_avg_{window}"), glue("CO_avg_{window}"), glue("NOx_avg_{window}")),
      data = df,
      family = gaussian(),  # linear model
      q = 4  # Quartiles for exposure quantiles
    )
    # summary(qgfit)
    #extract coefficients
    weights = qgfit$fit$coefficients[2:4]
    c(qgfit$psi, qgfit$ci, sum(weights[which(weights>=0)]), sum(weights[which(weights<=0)]), qgfit$tstat[2], qgfit$pval[2]) %>% 
          t() %>% 
          as_tibble() %>% 
          dplyr::mutate(Windows = window,
                        Outcome = mname) %>% 
          purrr::set_names("MixEffect", "LowerCI", "UpperCI", 
                           "Positive.Size", "Negative.Size", "tstat", "P.value", "Windows", "Outcome") %>% 
          dplyr::select(Outcome, Windows, everything()) -> qg.coef
    # extract weights
    if(qg.coef$Positive.Size[[1]]!=0){
      pos.weights = weights[which(weights>=0)]/sum(weights[which(weights>=0)])
      pos.weights %>%
          as_tibble() %>% cbind(names(pos.weights)) %>% 
          dplyr::mutate(Direction = "Positive") %>% 
          purrr::set_names("Weight", "Component", "Direction") -> qg.pos
    }else{qg.pos=NULL}
    if(qg.coef$Negative.Size[[1]]!=0){
      neg.weights = weights[which(weights<=0)]/sum(weights[which(weights<=0)])
      neg.weights %>%
          as_tibble() %>% cbind(names(neg.weights)) %>% 
          dplyr::mutate(Direction = "Negative") %>% 
          purrr::set_names("Weight", "Component", "Direction") -> qg.neg
    }else{qg.neg=NULL}
    # rbind
    rbind(qg.pos, qg.neg) %>% 
        dplyr::mutate(Windows = window,
                      Outcome = mname) %>% 
        dplyr::select(Outcome, Windows, Component, Direction, Weight) -> qg.weight
    return(list(qg.coef, qg.weight))
  }# end F_1
  
  # c18 ---------------
  data_c18 %>% dplyr::select(matches("V\\d+")) -> M
  data_c18 %>% dplyr::select(contains(glue("_{window}")))  -> X
  data_c18 %>% dplyr::select(all_of(c("age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level",
                                      "gasamp1_wk.10", "gasamp2_wk.10", "infant_sex", "visit", "subjectid",
                                      "income_3cat", 
                                      "parity_3cat", "c_htn", "gh"))) -> C
  df <- dplyr::bind_cols(X, C, M)
  mname <- colnames(M) 
  # # test
  # purrr::map2(M[,1:5],colnames(M[,1:5]), ~F_1(.x, .y)) -> tmp

  # execute for c18
  furrr::future_map2(M,mname, ~F_1(.x, .y)) -> tmp
  print(glue("MWAS for the relations between Air pollution mixture of {window} window and metabolome(c18) have been done!"))
  
  switch(v, 
    "1"={
      # coefficients
      purrr::map(tmp, 1) %>% 
        bind_rows() -> res$v1$c18$coef[[window]]
      # weights
      purrr::map(tmp, 2) %>% 
        bind_rows() -> res$v1$c18$weight[[window]]      
    }, 
    "2"={
      # coefficients
      purrr::map(tmp, 1) %>% 
        bind_rows() -> res$v2$c18$coef[[window]]
      # weights
      purrr::map(tmp, 2) %>% 
        bind_rows() -> res$v2$c18$weight[[window]]   
    })
  
  # hilic ---------------
  data_hilic %>% dplyr::select(matches("V\\d+")) -> M
  data_hilic %>% dplyr::select(contains(glue("_{window}")))  -> X
  data_hilic %>% dplyr::select(all_of(c("age_enrollment", "FirstPrenatalBMI", "TAM_comb", "Education_3.level",
                                      "gasamp1_wk.10", "gasamp2_wk.10", "infant_sex", "visit", "subjectid",
                                      "income_3cat", 
                                      "parity_3cat", "c_htn", "gh"))) -> C
  df <- dplyr::bind_cols(X, C, M)
  mname <- colnames(M) 
  # # test
  # purrr::map2(M[,1:3],colnames(M[,1:3]), ~F_1(.x, .y)) -> tmp
  # execute for hilic
  furrr::future_map2(M,mname, ~F_1(.x, .y)) -> tmp
  print(glue("MWAS for the relations between Air pollution mixture of {window} window and metabolome(hilic) have been done!"))
  
  switch(v, 
    "1"={
      # coefficients
      purrr::map(tmp, 1) %>% 
        bind_rows() -> res$v1$hilic$coef[[window]]
      # weights
      purrr::map(tmp, 2) %>% 
        bind_rows() -> res$v1$hilic$weight[[window]]      
    }, 
    "2"={
      # coefficients
      purrr::map(tmp, 1) %>% 
        bind_rows() -> res$v2$hilic$coef[[window]]
      # weights
      purrr::map(tmp, 2) %>% 
        bind_rows() -> res$v2$hilic$weight[[window]]   
    }) 
  return(res)
}

# execute--------
tictoc::tic()
purrr::map2(rep(c("1y", "6m", "3m", "1m", "cpt"), times = 2),
            rep(c("1","2"), each = 5), 
                  Ex.qg.v1or2)
tictoc::toc() # 1.7 hours


# save rds file for further extraction
saveRDS(res, file = str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome/Mixture_analysis_qgcomp", 
                                   "/MWAS_AirPollution_mixture_Crosssectional_results.rds"))


# save image
save.image(str_c(outpath, "/DataAnalysis_3_AirPollution_Metabolome", 
                          "/!Data_for_DataAnalysis_4.rdata"))



