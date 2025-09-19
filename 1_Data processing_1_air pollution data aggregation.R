rm(list=(ls()))
# 0 -Prepare steps ----------------------------------
## 0.1 load package ---------
pacman::p_load("readxl", 
               "purrr", 
               "lubridate", 
               "dplyr", 
               "magrittr",
               "stringr", 
               "rlist", 
               "tidyverse", 
               "sf", 
               "data.table", 
               "ddpcr")
getwd()
## 0.2 set work directory----------
work.dir = str_c(getwd(), "/1_Aim2_TRAP_metabolome_PTB")
inpath <- str_c(work.dir, 
                "/1_Original_data")
outpath <- str_c(work.dir,
                "/3_Outputs")

# 1 Process demographic data, extract visit dates of individuals-------------------
## 1.1 Load maternal demographic data--------
survey = read.csv(stringr::str_c(inpath, 
                                "/Maternal Demographic and Clinical Outcome/",
                                "MPTB_AA Cohort Data_N710_addhomeevironment.csv"))
var_names <- names(survey)

## 1.2 Select variables that we will use------------
survey %<>% 
  dplyr::select(all_of(
    c("subjectid", # Subject id
      "finaledc",  # Final due DATE of the pregnancy
      "datevisit1", # DATE of sample collection at visit-1
      "datevisit2", # DATE of sample collection at visit-2
      "age_enrollment", "Race", "Ethnicity","MarriedCohab_Not", "income", # demographics
       grep("Education|education",var_names,value = T), 
       grep("Insurance|insurance",var_names,value = T), 
       "CoreVisits", # Complete 1 or 2 prenatal study visits
       "Site_Prenatal", # Hospital Site of Prenatal Care
       grep("gasamp1|gasamp2",var_names,value = T), # gestational age at which sample was collected
       grep("wksbetedc_samp",var_names,value = T), # number of weeks between EDC and sample
       "gravidity", # Number of prior pregnancies
       grep("prior",var_names,value = T), 
       "parity", "Sex", 
       "g_htn", # gestational hypertension, 0 no 1 g-hypertension, 2 preeclampsia
       "g_dm", # gestational diabetes
       "labor", # type of labor
       "PROM", "birthoutcome", "Outcome_BirthCategory", 
       "birthga", # gestational age in weeks.days format 
       "GA_WKS", # Completed gestational weeks
       "GA_DAYS", # Completed gestational weeks
       "GA_Method", # Gestational age calculation method
       "mode", # type of delivery, including c-section and vaginal
       "c_htn", # chronic hypertension? 
       "Other_Chronic", 
       "FirstPrenatalBMI", # BMI at first visit
       grep("Tobacco|tobacco",var_names,value = T), 
       grep("Alcohol|alcohol",var_names,value = T), 
       grep("Marijuana|marijuana",var_names,value = T), # cannabis
       grep("Comp_",var_names,value = T), # some clean features for PTB related variables
       "birth_weight") 
  ))
# View(survey)
colnames(survey)
## 1.3 Set DATE variables--------------
survey$finaledc <- as.Date(survey$finaledc, format = "%m/%d/%Y")
survey$datevisit1 <- as.Date(survey$datevisit1, format = "%m/%d/%Y")
survey$datevisit2 <- as.Date(survey$datevisit2, format = "%m/%d/%Y")
# View(survey)
# Set gestational week variables as numeric variables
survey %<>% 
  dplyr::mutate(across(
      .cols = all_of(c("gasamp1_wk.10", "gasamp1_wk.d", "gasamp2_wk.10", "gasamp2_wk.d", 
                       "wksbetedc_samp1", "wksbetedc_samp2", 
                       "GA_WKS", "GA_DAYS")),
      .fns = as.numeric))
# Set factor variables and set levels
survey$GA_Method <- as.factor(survey$GA_Method)
head(survey$GA_Method)
levels(survey$GA_Method) <- c(NA, # also set 0 as NA
                              "Estimated from CRL on U/S prior to 14 weeks", 
                              "Estimated from BPD on U/S between 14-28 weeks with confirming LMP", 
                              "Estimated from BPD on U/S between 14-28 weeks with unsure/no LMP", 
                              "Best obstetrical estimate using LMP, scans, etc., but no details provided", 
                              NA)
## 1.4 Calculate conception date, conception season, and trimester end dates ----------
survey %<>% 
  dplyr::mutate(v1 = str_extract(gasamp1_wk.d, "\\d+"), 
                v2 = str_extract(gasamp1_wk.d, "(?<=\\.)\\d"), 
                across(.cols = c("v1", "v2"), .fns = ~replace(., is.na(.), 0))) %>%
  dplyr::mutate(conception_date = datevisit1 - (as.numeric(v1)*7 + as.numeric(v2)), 
                first_tri_end_date = conception_date + 14*7 -1, # equals to 13*7 + 6
                second_tri_end_date = conception_date + 28*7 -1,
                third_tri_end_date = conception_date + 41*7 -1,
                delivery_date = conception_date + GA_WKS*7 + GA_DAYS - 1,
                conception_season = case_when(month(conception_date) %in% c(12, 1, 2) ~ "winter", 
                                              month(conception_date) %in% c( 3, 4, 5) ~ "spring", 
                                              month(conception_date) %in% c( 6, 7, 8) ~ "summer", 
                                              month(conception_date) %in% c( 9,10,11) ~ "autumn", 
                                              TRUE ~ NA)) %>% 
  dplyr::select(-v1, -v2)
# check: one individual did not have visit-1 and visit-2 date information
survey %>% 
  as_tibble() %>% 
  dplyr::select(subjectid, conception_date, datevisit1, datevisit2, first_tri_end_date, second_tri_end_date, third_tri_end_date, delivery_date)
# Delete G0069
survey %<>% 
  dplyr::filter(!is.na(datevisit1)|!is.na(datevisit2))
# View(survey)
survey %>% as_tibble()

# 2 Match Address with grid id-------------
## 2.1 read subjects' lat and lon data----
read_xlsx(str_c(inpath, "/Air Pollution", 
               "/AACohort_AddressesGeocoded_2024-10-29 (DO NOT SHARE).xlsx")) %>% 
  dplyr::select(studyid, visit, latitude, longitude) %>% 
  set_names(c("subjectid", "visit", "lat", "lon")) %>% 
  dplyr::filter(visit %in% c("Pre-1", "Pre-2"))  %>% 
  dplyr::mutate(visit = as.numeric(str_extract(visit, "(?<=Pre-)\\d")))  %>% 
  pivot_wider(names_from = "visit", 
              values_from = c("lat", "lon")) -> lonlat
lonlat %>% 
  # match visit dates
  left_join(
    survey %>% 
      # here if we further focus on air pollution data of time frames after visit-2 date, we may need other date variables
      dplyr::select(subjectid, conception_date, datevisit1, datevisit2, 
                    first_tri_end_date, second_tri_end_date, third_tri_end_date, delivery_date)
    ,by = "subjectid"
  ) -> lonlat_v1

## 2.2 match: lon/lat ~ grid id------------------------
# import geo grid information
# before 2019
geo_grid_b = read_csv(str_c(inpath, "/Air Pollution", 
               "/xy_wgs84.csv")) %>% 
              set_names(c("Grid_id", "X", "Y", "lon", "lat"))
# after 2019
geo_grid_a = read_csv(str_c(inpath, "/Air Pollution", 
               "/xy_wgs84_2019.csv"))  %>% 
              set_names(c("X", "Y", "lon", "lat")) %>% 
              dplyr::mutate(Grid_id = as.numeric(rownames(.))) 

## 2.3  create sf objects ---------------
# grids before 2019y
geo_grid_b <- st_as_sf(geo_grid_b, 
                       coords = c("lon", "lat"), 
                       crs = "epsg:4326")
# grids after 2019y
geo_grid_a <- st_as_sf(geo_grid_a, 
                       coords = c("lon", "lat"), 
                       crs = "epsg:4326")

## 2.4 Match address with grid id---------------
########### here we will address the residence address change issue, and 2019y grid id update issue###########                      
### 2.4.1 for address 1 + before 2019y-----------
lonlat_v1_1 <- st_as_sf(lonlat_v1, 
                        coords = c("lon_1", "lat_1"), # address 1
                        crs = "epsg:4326")                                       
# Spatial join
nearest_grid_to_subject <- st_nearest_feature(lonlat_v1_1, geo_grid_b)
dist_grid_to_subject <- st_distance(lonlat_v1_1, geo_grid_b[nearest_grid_to_subject,], by_element = TRUE)
# evaluate match results
table(as.numeric(dist_grid_to_subject) < 300) #688 TRUE, 1 FALSE
table(as.numeric(dist_grid_to_subject) < 150) #652 TRUE, 37 FALSE
table(as.numeric(dist_grid_to_subject) < 100) #363 TRUE, 326 FALSE
max(dist_grid_to_subject) # 3892.185m 
# merge geoid into individual address data
lonlat_v1$Grid_address1_B2019 <- nearest_grid_to_subject
lonlat_v1$Dist_to_Grid_address1_B2019 <- dist_grid_to_subject

### 2.4.2 for address 2 + before 2019y------------
lonlat_v1_2 <- st_as_sf(lonlat_v1, 
                        coords = c("lon_2", "lat_2"), # address 2
                        crs = "epsg:4326")  
# Spatial join
nearest_grid_to_subject <- st_nearest_feature(lonlat_v1_2, geo_grid_b)
dist_grid_to_subject <- st_distance(lonlat_v1_2, geo_grid_b[nearest_grid_to_subject,], by_element = TRUE)
# evaluate match results
table(as.numeric(dist_grid_to_subject) < 300) #687 TRUE, 2 FALSE
table(as.numeric(dist_grid_to_subject) < 150) #651 TRUE, 38 FALSE
table(as.numeric(dist_grid_to_subject) < 100) #354 TRUE, 335 FALSE
max(dist_grid_to_subject) # 15470.9m 
# merge geoid into individual address data
lonlat_v1$Grid_address2_B2019 <- nearest_grid_to_subject
lonlat_v1$Dist_to_Grid_address2_B2019 <- dist_grid_to_subject

### 2.4.3 for address 1 + after 2019y-----------
lonlat_v1_1 <- st_as_sf(lonlat_v1, 
                        coords = c("lon_1", "lat_1"), # address 1
                        crs = "epsg:4326")                                       
# Spatial join
nearest_grid_to_subject <- st_nearest_feature(lonlat_v1_1, geo_grid_a)
dist_grid_to_subject <- st_distance(lonlat_v1_1, geo_grid_a[nearest_grid_to_subject,], by_element = TRUE)
# evaluate match results
table(as.numeric(dist_grid_to_subject) < 300) #688 TRUE, 1 FALSE
table(as.numeric(dist_grid_to_subject) < 150) #649 TRUE, 40 FALSE
table(as.numeric(dist_grid_to_subject) < 100) #327 TRUE, 362 FALSE
max(dist_grid_to_subject) # 2539.973m 
# merge geoid into individual address data
lonlat_v1$Grid_address1_A2019 <- nearest_grid_to_subject
lonlat_v1$Dist_to_Grid_address1_A2019 <- dist_grid_to_subject

### 2.4.4 for address 2 + after 2019y------------
lonlat_v1_2 <- st_as_sf(lonlat_v1, 
                        coords = c("lon_2", "lat_2"), # address 2
                        crs = "epsg:4326")  
# Spatial join
nearest_grid_to_subject <- st_nearest_feature(lonlat_v1_2, geo_grid_a)
dist_grid_to_subject <- st_distance(lonlat_v1_2, geo_grid_a[nearest_grid_to_subject,], by_element = TRUE)
# evaluate match results
table(as.numeric(dist_grid_to_subject) < 300) #687 TRUE, 2 FALSE
table(as.numeric(dist_grid_to_subject) < 150) #650 TRUE, 39 FALSE
table(as.numeric(dist_grid_to_subject) < 100) #320 TRUE, 369 FALSE
max(dist_grid_to_subject) # 16307.62m 
# merge geoid into individual address data
lonlat_v1$Grid_address2_A2019 <- nearest_grid_to_subject
lonlat_v1$Dist_to_Grid_address2_A2019 <- dist_grid_to_subject

colnames(lonlat_v1)
### Here we finished generating: 
###   Grid_address1_B2019, geo-grid id for individual address in their first visit, according to geo-grids before 2019y version
###   Grid_address1_A2019, geo-grid id for individual address in their first visit, according to geo-grids after 2019y version
###   Grid_address2_B2019, geo-grid id for individual address in their second visit, according to geo-grids before 2019y version
###   Grid_address2_A2019, geo-grid id for individual address in their second visit, according to geo-grids after 2019y version

# check min value of visit dates, to determine which period we should extrat from large datasets (PM25_data NOx_data and CO_data)
lonlat_v1$datevisit1  %>% min() # 2014-03-29
lonlat_v1$datevisit2  %>% min(na.rm = T) # 2014-08-14
# according to these minimum values, we only need to extract daily data after 2011-01-01(since we only need 1 year at maximum prior the 1st visit date)

unique(lonlat_v1$subjectid)


# 3 Air pollution data extraction ------------------
## 3.1 exposure time windows defination --------------
lonlat_v1 %>% colnames()

lonlat_v1  %>% 
  dplyr::select(subjectid, datevisit1, datevisit2, conception_date, first_tri_end_date, second_tri_end_date, third_tri_end_date, delivery_date) %>% 
  dplyr::mutate(# trimesters
                  end_1tri = first_tri_end_date, # 1st trimester
                start_1tri = conception_date, 
                  end_2tri = second_tri_end_date, # 2nd trimester
                start_2tri = first_tri_end_date + 1,
                  end_3tri = third_tri_end_date, # 3rd trimester
                start_3tri = second_tri_end_date + 1,
                # time windows before conception
                  end_3y.cpt = conception_date, # 3 year before conception, need discussion: whether -1 or not
                start_3y.cpt = conception_date - 365*3 + 1,
                  end_1y.cpt = conception_date, # 1 year before conception, need discussion: same question
                start_1y.cpt = conception_date - 365 + 1,
                  end_6m.cpt = conception_date, # 6 months before conception
                start_6m.cpt = conception_date - 180 + 1,
                  end_3m.cpt = conception_date, # 3 months before conception
                start_3m.cpt = conception_date - 90 + 1,
                  end_1m.cpt = conception_date, # 1 month before conception
                start_1m.cpt = conception_date - 30 + 1,
                  end_1w.cpt = conception_date, # 1 week before conception
                start_1w.cpt = conception_date - 7 + 1,
                # time windows before 1st visit
                end_1y.visit1 = datevisit1, # one year before 1st visit, which is mengyuan used now
                start_1y.visit1 = datevisit1 - 365 + 1,
                end_6m.visit1 = datevisit1, # six months before 1st visit, which is mengyuan used now
                start_6m.visit1 = datevisit1 - 180 + 1,
                end_3m.visit1 = datevisit1, # three months before 1st visit, which is mengyuan used now
                start_3m.visit1 = datevisit1 - 90 + 1,
                end_1m.visit1 = datevisit1, # one month before 1st visit, which is mengyuan used now
                start_1m.visit1 = datevisit1 - 30 + 1,
                end_1w.visit1 = datevisit1, # one week before 1st visit
                start_1w.visit1 = datevisit1 - 7 + 1,
                # time windows before 2nd visit
                end_1y.visit2 = datevisit2, # one year before 2nd visit
                start_1y.visit2 = datevisit2 - 365 + 1,
                end_6m.visit2 = datevisit2, # six months before 2nd visit
                start_6m.visit2 = datevisit2 - 180 + 1,
                end_3m.visit2 = datevisit2, # three months before 2nd visit
                start_3m.visit2 = datevisit2 - 90 + 1,
                end_1m.visit2 = datevisit2, # one month before 2nd visit
                start_1m.visit2 = datevisit2 - 30 + 1,
                end_1w.visit2 = datevisit2, # one week before 2nd visit
                start_1w.visit2 = datevisit2 - 7 + 1,
                # others
                end_cpt.visit1 = datevisit1, # conception date to 1st visit date, which is mengyuan used now
                start_cpt.visit1 = conception_date,
                end_cpt.visit2 = datevisit2, # conception date to 2nd visit date, which is mengyuan used now
                start_cpt.visit2 = conception_date,
                end_cpt.deliver = delivery_date, # conception date to delivery date
                start_cpt.deliver = conception_date,
                end_visit1.visit2 = datevisit2, # 1st visit date to 2nd visit date
                start_visit1.visit2 = datevisit1)  -> date.index

(date.index$delivery_date - date.index$conception_date) %>% min(na.rm=T)
(date.index$delivery_date - date.index$conception_date) %>% max(na.rm=T)

## 3.2 Extract union grid id --------------
ll_data = lonlat_v1 # all participants (N=732) along with grid information
# ll_data$datevisit = ll_data$datevisit1
windows <- c("1tri", "2tri", "3tri", # trimesters
             "3y.cpt", "1y.cpt", "6m.cpt", "3m.cpt", "1m.cpt", "1w.cpt", # time windows before conception
             "1y.visit1", "6m.visit1", "3m.visit1", "1m.visit1", "1w.visit1", # time windows before 1st visit
             "1y.visit2", "6m.visit2", "3m.visit2", "1m.visit2", "1w.visit2", # time windwos before 2nd visit
             "cpt.visit1", "cpt.visit2", "cpt.deliver", "visit1.visit2") # others

lst.grid.id <-  Reduce(union, 
                list(ll_data$Grid_address1_B2019 %>% unique(), 
                     ll_data$Grid_address2_B2019 %>% unique(), 
                     ll_data$Grid_address1_A2019 %>% unique(), 
                     ll_data$Grid_address2_A2019 %>% unique())) # 1241 grid id in total

## 3.3 Pull daily air pollution data for ATLAA participants --------------
# Pull air pollution data for each individual, time period crosses from year 2010-2019
F_pull_data = function(lst){
  purrr::map(lst, ~ .x %>% dplyr::filter(GeoIndex %in% lst.grid.id)) -> test
    test %>% 
      rbindlist() %>% 
      arrange(GeoIndex, Years) %>% 
      setDT(key = c("GeoIndex", "Years")) -> res
  gc()
  return(res)
}

# Read huge air pollution data into R environment
Load.Daily.Ap.Data = function(pollu, year){
  # pollu: CO
  tictoc::tic()
  load(str_c(inpath, "/Air Pollution/1_Full_Daily_Air_pollution_Data/", pollu, "_", year, ".RData"))

  dat %>% 
    as_tibble() %>% 
    set_names(c(as.Date(str_c(year,"-01-01")):as.Date(str_c(year,"-12-31")) %>% 
                as.Date() %>% as.character())) %>% 
    dplyr::mutate(GeoIndex = as.numeric(rownames(.)), 
                  Years = year) %>% 
    dplyr::select(GeoIndex, everything()) %>% 
    pivot_longer(cols = starts_with(str_c(year,"-")), 
                 names_to = "Days", 
                 values_to = "concentrataion") -> tmp
  print(str_c("[--Daily ", pollu, " data of ", year, " year have been imported", "\n",
                "and converted into long data !", "--] "))
  # need to release memory
  gc()
  tictoc::toc()
  return(tmp)
}

### 3.3.1 PM25------------------------
purrr::map2(rep("PM25", length(2010:2019)),
            as.character(2010:2019), 
            ~ Load.Daily.Ap.Data(.x, .y)) -> PM25_data # 431 seconds
gc()
F_pull_data(PM25_data) -> PM25_N732 # for ATL AA cohort, N732 represents there are 732 participants in total as of 2025-03-04
# 149 sec
PM25_N732 %>% saveRDS(str_c(inpath, "/Air Pollution/1_Full_Daily_Air_pollution_Data", 
                           "/Daily_PM25_data_Long_form_2010to2019_ATLAAcohort_N732.rds"))
rm(PM25_data)

PM25_N732 = readRDS(str_c(inpath, "/Air Pollution/1_Full_Daily_Air_pollution_Data", 
                           "/Daily_PM25_data_Long_form_2010to2019_ATLAAcohort_N732.rds"))


### 3.3.2 CO------------------------
map2(rep("CO", length(2010:2014)),
     as.character(2010:2014), 
     ~ Load.Daily.Ap.Data(.x, .y)) -> CO_data_p1 # 91 seconds
F_pull_data(CO_data_p1) -> CO_N732_p1 # 83 seconds
rm(CO_data_p1)
gc()
map2(rep("CO", length(2015:2019)),
     as.character(2015:2019), 
     ~ Load.Daily.Ap.Data(.x, .y)) -> CO_data_p2 # 90 seconds
F_pull_data(CO_data_p2) -> CO_N732_p2 # 133 seconds
rm(CO_data_p2)
gc()
# bind
rbind(CO_N732_p1, CO_N732_p2) %>% 
  arrange(GeoIndex, Years) %>% 
  setDT(key = c("GeoIndex", "Years")) -> CO_N732 
CO_N732 %>% saveRDS(str_c(inpath, "/Air Pollution/1_Full_Daily_Air_pollution_Data", 
                           "/Daily_CO_data_Long_form_2010to2019_ATLAAcohort_N732.rds"))

CO_N732 = readRDS(str_c(inpath, "/Air Pollution/1_Full_Daily_Air_pollution_Data", 
                           "/Daily_CO_data_Long_form_2010to2019_ATLAAcohort_N732.rds"))

### 3.3.3 NOx-----------------------
map2(rep("NOx", length(2010:2014)),
     as.character(2010:2014), 
     ~ Load.Daily.Ap.Data(.x, .y)) -> NOx_data_p1
F_pull_data(NOx_data_p1) -> NOx_N732_p1
rm(NOx_data_p1)
gc()
map2(rep("NOx", length(2015:2019)),
     as.character(2015:2019), 
     ~ Load.Daily.Ap.Data(.x, .y)) -> NOx_data_p2
F_pull_data(NOx_data_p2) -> NOx_N732_p2
rm(NOx_data_p2)
gc()
# bind
rbind(NOx_N732_p1, NOx_N732_p2) %>% 
  arrange(GeoIndex, Years) %>% 
  setDT(key = c("GeoIndex", "Years")) -> NOx_N732
NOx_N732 %>% saveRDS(str_c(inpath, "/Air Pollution/1_Full_Daily_Air_pollution_Data", 
                           "/Daily_NOx_data_Long_form_2010to2019_ATLAAcohort_N732.rds"))

NOx_N732 = readRDS(str_c(inpath, "/Air Pollution/1_Full_Daily_Air_pollution_Data", 
                           "/Daily_NOx_data_Long_form_2010to2019_ATLAAcohort_N732.rds"))

# save environment
save.image(str_c(outpath, "/ATL_AA_Maternal_Demographic_and_Grid_data.rdata"))
gc()


## 3.4 Extract averaged air pollution data (final step)----------------------------------

# average pollutant function for each individual and window (1y, 6m, 3m, 1m, cc)
F_pollu_avg = function(i, window, pollu){
  # pollu = "PM25"
  # i = 226# 1 to nrow(ll_data)
  # window = "1tri" 
  

  # f1-assign pollutant dataset----
  if(pollu == "PM25"){
    dt = PM25_N732
  }else if (pollu == "NOx") {
    dt = NOx_N732
  }else if (pollu == "CO") {
    dt = CO_N732
  }
  
  # f2-Address participant address changes issue and grid id change issue since y2019 ----
  if(is.na(ll_data$datevisit2[[i]]) | ll_data$datevisit2[[i]] > as.Date("2019-12-31")){
    dt[GeoIndex == ll_data$Grid_address1_B2019[[i]], ] %>% # for address 1 before 2019y
     # in a separate step to make filter faster!!!
     dplyr::filter(Days %in% as.character(seq(as.Date("2010-01-01"), as.Date("2018-12-31"), by="days")))  -> p1
    dt[GeoIndex == ll_data$Grid_address1_A2019[[i]], ] %>% # for address 1 after 2019y
      # in a separate step to make filter faster!!!
      dplyr::filter(Days %in% as.character(seq(as.Date("2019-01-01"), as.Date("2019-12-31"), by="days")))  -> p2
    p = rbind(p1, p2)
  }else if(!is.na(ll_data$datevisit2[[i]]) && ll_data$datevisit2[[i]] < as.Date("2019-01-01")){
    dt[GeoIndex == ll_data$Grid_address1_B2019[[i]], ] %>% # for address 1 before 2019y
      # in a separate step to make filter faster!!!
      dplyr::filter(Days %in% as.character(seq(as.Date("2010-01-01"), ll_data$datevisit2[[i]], by="days")))  -> p1
    dt[GeoIndex == ll_data$Grid_address2_B2019[[i]], ] %>% # for address 2 before 2019y
      # in a separate step to make filter faster!!!
      dplyr::filter(Days %in% as.character(seq(ll_data$datevisit2[[i]]+1, as.Date("2018-12-31"), by="days")))  -> p2
    dt[GeoIndex == ll_data$Grid_address2_A2019[[i]], ] %>% # for address 2 after 2019y
      # in a separate step to make filter faster!!!
      dplyr::filter(Days %in% as.character(seq(as.Date("2019-01-01"), as.Date("2019-12-31"), by="days")))  -> p3
    p = rbind(p1, p2, p3)
  }else if(!is.na(ll_data$datevisit2[[i]]) && ll_data$datevisit2[[i]] >= as.Date("2019-01-01")) {
    dt[GeoIndex == ll_data$Grid_address1_B2019[[i]], ] %>% # for address 1 before 2019y
      # in a separate step to make filter faster!!!
      dplyr::filter(Days %in% as.character(seq(as.Date("2010-01-01"), as.Date("2018-12-31"), by="days")))  -> p1
    dt[GeoIndex == ll_data$Grid_address1_A2019[[i]], ] %>% # for address 1 after 2019y
      # in a separate step to make filter faster!!!
      dplyr::filter(Days %in% as.character(seq(as.Date("2019-01-01"), ll_data$datevisit2[[i]]-1, by="days")))  -> p2
    dt[GeoIndex == ll_data$Grid_address2_A2019[[i]], ] %>% # for address 2 after 2019y
      # in a separate step to make filter faster!!!
      dplyr::filter(Days %in% as.character(seq(ll_data$datevisit2[[i]], as.Date("2019-12-31"), by="days")))  -> p3
    p = rbind(p1, p2, p3)
  }
  
  # f3-start and end date --------
  date.1 = date.index %>% 
    dplyr::filter(subjectid==ll_data$subjectid[[i]]) %>% 
    dplyr::select(str_c("start_", window)) 
  date.2 = date.index %>% 
    dplyr::filter(subjectid==ll_data$subjectid[[i]]) %>% 
    dplyr::select(str_c("end_", window))
  
  # f4-start and end date index----------
  idx.1 = which(p$Days == date.1 %>% as.matrix() %>% as.vector())
  idx.2 = which(p$Days == date.2 %>% as.matrix() %>% as.vector())
  idx.deli = which(p$Days == ll_data %>% dplyr::filter(subjectid==ll_data$subjectid[i]) %>% dplyr::select(delivery_date) %>% as.matrix() %>% as.vector())
  
  # survey %>% dplyr::filter(is.na(datevisit2) & !is.na(delivery_date)) %>% .$GA_WKS %>% hist()

  # f5-calculate average level----------
  if(length(idx.2) == 0 | length(idx.1) == 0){ 
    # if time window end date exceeds 2019-12-31, or, if they did not have 2nd visit, or deliver date information, it turns NA value for this time window
    print(str_c("Note: f5.1 individual ", ll_data$subjectid[[i]], " at window: ", window, " has no available data since it's later than 2019-12-31, or has no 2nd visit"))
    tibble(subjectid = ll_data$subjectid[[i]], 
           windows = c(str_c(pollu, "_avg_", window)), 
           values = as.numeric(NA)) -> tmp
  } else if(is.na(ll_data$delivery_date[i])){ # now, time windows are totally located before 2019-12-31, if deliver date was unknown, we directly use idx.1:idx.2
    p %>% 
      slice(idx.1:idx.2)  %>% 
      dplyr::select(concentrataion)  %>% 
      summarise(across(everything(), ~mean(.x, na.rm = TRUE))) %>% 
      dplyr::mutate(
        subjectid = ll_data$subjectid[[i]], 
        windows = c(str_c(pollu, "_avg_", window))
      ) %>% 
      set_names(c("values", "subjectid", "windows")) %>% 
      dplyr::select(subjectid, windows, values) -> tmp
  } else if(date.1[[1]] >= ll_data$delivery_date[i]){ # now, when start date > delivery date, we think the time window has no real meaning, and returns NA
    # if time window start date exceeds deliverate date, returns NA
    print(str_c("Note: f5.2 individual ", ll_data$subjectid[[i]], " at window: ", window, " exceeds deliver_date"))
    tibble(subjectid = ll_data$subjectid[[i]], 
           windows = c(str_c(pollu, "_avg_", window)), 
           values = as.numeric(NA)) -> tmp
  } else if(date.2[[1]] >= ll_data$delivery_date[i]){ # now, when end date > delivery date, we consider using delivery date as end date
    p %>% 
      slice(idx.1:idx.deli)  %>% 
      dplyr::select(concentrataion)  %>% 
      summarise(across(everything(), ~mean(.x, na.rm = TRUE))) %>% 
      dplyr::mutate(
        subjectid = ll_data$subjectid[[i]], 
        windows = c(str_c(pollu, "_avg_", window))
      ) %>% 
      set_names(c("values", "subjectid", "windows")) %>% 
      dplyr::select(subjectid, windows, values) -> tmp
  } else if(date.2[[1]] < ll_data$delivery_date[i]){ # other normal circumustances
    p %>% 
      slice(idx.1:idx.2)  %>% 
      dplyr::select(concentrataion)  %>% 
      summarise(across(everything(), ~mean(.x, na.rm = TRUE))) %>% 
      dplyr::mutate(
        subjectid = ll_data$subjectid[[i]], 
        windows = c(str_c(pollu, "_avg_", window))
      ) %>% 
      set_names(c("values", "subjectid", "windows")) %>% 
      dplyr::select(subjectid, windows, values) -> tmp
  }
  print(str_c("Individual--[ ", i, " ] and window: ", window, " --has been extracted!"))

  gc()
  return(tmp)
}

# !!! ------DO TEST HERE------ !!!--------------------

# A. Execute PM25_data----------------------------------

# # test on small portion of participants
# tictoc::tic()
# pmap(list(
#      rep(500:550, times = length(windows)), 
#      rep(windows, each = length(500:550)), 
#      rep("PM25", times = length(500:550)*length(windows))
#      ), 
#      F_pollu_avg) %>% bind_rows() %>% 
# pivot_wider(values_from = values, 
#             names_from = windows) -> test
# tictoc::toc() # 2 min for 10 participants, for total participant, may cost 2~3 hours
# test %>% as.data.frame()

#  !!! ------DO TEST END------ !!!----------------------------------------

# execute whole population, which takes time
tictoc::tic()
pmap(list(
     rep(1:nrow(lonlat_v1), times = length(windows)), 
     rep(windows, each = length(lonlat_v1$subjectid)), 
     rep("PM25", times = length(date.index$subjectid)*length(windows))
     ), 
     F_pollu_avg) %>% bind_rows() %>% 
pivot_wider(values_from = values, 
            names_from = windows) -> avg_PM25
tictoc::toc() # 1.67 hours
avg_PM25
gc()

# export
avg_PM25 %>% 
  write_csv(str_c(inpath, "/Air Pollution/0_Cleaned_data/ATL_AA_PM25_average_level_N732.csv"))

# B. Execute NOx_data----------------------------------

# # test on small portion of participants
# tictoc::tic()
# pmap(list(
#      rep(1:10, times = length(windows)), 
#      rep(windows, each = length(11:20)), 
#      rep("NOx", times = length(11:20)*length(windows))
#      ), 
#      F_pollu_avg) %>% bind_rows() %>% 
# pivot_wider(values_from = values, 
#             names_from = windows) -> test
# tictoc::toc() # 2 min for 10 participants, for total participant, may cost 2~3 hours
# test %>% as.data.frame()

# execute whole population, which takes time
tictoc::tic()
pmap(list(
     rep(1:nrow(lonlat_v1), times = length(windows)), 
     rep(windows, each = length(lonlat_v1$subjectid)), 
     rep("NOx", times = length(date.index$subjectid)*length(windows))
     ), 
     F_pollu_avg) %>% bind_rows() %>% 
pivot_wider(values_from = values, 
            names_from = windows) -> avg_NOx
tictoc::toc() # 1 hours
avg_NOx
gc()

# export
avg_NOx %>% 
  write_csv(str_c(inpath, "/Air Pollution/0_Cleaned_data//ATL_AA_NOx_average_level_N732.csv"))


# C. Execute CO_data----------------------------------

# # test on small portion of participants
# tictoc::tic()
# pmap(list(
#      rep(1:10, times = length(windows)), 
#      rep(windows, each = length(11:20)), 
#      rep("CO", times = length(11:20)*length(windows))
#      ), 
#      F_pollu_avg) %>% bind_rows() %>% 
# pivot_wider(values_from = values, 
#             names_from = windows) -> test
# tictoc::toc() # 2 min for 10 participants, for total participant, may cost 2~3 hours
# test %>% as.data.frame()

# execute whole population, which takes time
tictoc::tic()
pmap(list(
     rep(1:nrow(lonlat_v1), times = length(windows)), 
     rep(windows, each = length(lonlat_v1$subjectid)), 
     rep("CO", times = length(date.index$subjectid)*length(windows))
     ), 
     F_pollu_avg) %>% bind_rows() %>% 
pivot_wider(values_from = values, 
            names_from = windows) -> avg_CO
tictoc::toc() # xxx hours
avg_CO
gc()

# export
avg_CO %>% 
  write_csv(str_c(inpath, "/Air Pollution/0_Cleaned_data/ATL_AA_CO_average_level_N732.csv"))


#-----------------------------------------------------------------------------------------------
