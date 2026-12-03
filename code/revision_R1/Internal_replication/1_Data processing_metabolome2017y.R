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
               "lmerTest", 
               "lme4", 
               "readr")

# set work directory----------
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs/0_Appeal/3_Internal_validation")
if(!dir.exists(outpath)) dir.create(outpath)

# Step 1 Metabolomics Analytic Database Assembly ========================================
# Step 1.1 Import and Clean the Metabolomic Feature Table--------------------
# This workflow, we will focus on ATL AA cohort 2017y lab sequence, done by Jones' lab, as internal validation

# Import the metabolome feature table: C18----------
mft <- read.table(str_c(inpath, 
  "/Maternal Metabolome",
  "/Metabolomics Profiling_Jones Lab_2017",
  "/c18_ComBat_mzcalibrated_untargeted_averaged_featuretable_2017.txt"),
  header = TRUE)

# In this dataset, each row is a metabolomic feature-- hence, there are 13,043 features in this dataset
dim(mft) #checks how many variables
# Starting from column #10, each column represents the signal intensity (relative concentrations)for 
mft %>% 
  dplyr::select(mz:Max.Intensity) %>% 
  head(5)
summary(mft[,1:10])
# filter out features with <15% detection rate and >30 median CV
mft %<>% 
  dplyr::filter(NumPres.All.Samples >= 0.15*ncol(mft-10) & median_CV <= 30)

# Import the metabolome feature table: HILIC---------
mft2 <- read.table(str_c(inpath, 
  "/Maternal Metabolome",
  "/Metabolomics Profiling_Jones Lab_2017",
  "/hilic_ComBat_mzcalibrated_untargeted_averaged_featuretable_2017.txt"),
  header = TRUE)
# View(mft2 %>% as_tibble())
# In this dataset, each row is a metabolomic feature-- hence, there are 16481 features in this dataset
dim(mft2) #checks how many variables
# Starting from column #10, each column represents the signal intensity (relative concentrations)for 
mft2 %>% 
  dplyr::select(mz:Max.Intensity) %>% 
  head(5)
summary(mft2[,1:10])
# filter out features with <15% detection rate and >30 median CV
mft2 %<>% 
  dplyr::filter(NumPres.All.Samples >= 0.15*ncol(mft2-10) & median_CV <= 30) # 2 features were filtered out



# Step 1.2 Extract Sample ID from mapping file-----------------------
# C18-------------------------------
# Import the sample sequence ID file
read.table(str_c(inpath, 
  "/Maternal Metabolome",
  "/Metabolomics Profiling_Jones Lab_2017",
  "/c18_sample_id_mapfile_combined_2017.txt"),
  header = TRUE, 
  fill = TRUE) %>% 
  set_names(c("File_Name", "Sample_ID", "Batch")) -> infofile
View(infofile)
# Extract file name as id.index
colnames(mft)[1:10]
colnames(mft)[11:dim(mft)[2]]
## create a vector of all of the column names 
colnames(mft)[11:dim(mft)[2]] %>% 
  as.data.frame() %>% set_names("File_Name") -> id.index
View(id.index)
# Extract File_Name and Sample_ID from id.index
infofile %>% 
  # as_tibble() %>% 
  dplyr::filter(File_Name %in% id.index$File_Name)  %>% 
  # deal with file F069_200212_M429_062 with abnormal sample ID and Batch information
  dplyr::mutate(
                Sample_ID = str_extract(Sample_ID, "(\\w\\d+-(1|2|3|PP)(?=-))|nist\\d_\\d|(q3\\w+\\d+_(\\d+\\w)_\\d)"), 
                Sample_ID = str_replace(Sample_ID, "-", "_")) %>% 
  dplyr::mutate(Sample_ID = case_when(str_detect(Sample_ID, "^nist|^q3") ~ str_c(Sample_ID,"_", Batch),
                TRUE ~ Sample_ID)) %>%
  dplyr::select(-Batch) -> var.list
# check duplicate
table(var.list$Sample_ID) %>% 
  as.data.frame() %>% 
  filter(Freq > 1) # E0615 has two observations
infofile %>% 
  dplyr::filter(str_detect(Sample_ID, "E0615")) # we might wrongly marked visit-2 as visit-1 for this case
# correct the sample id as E0615_2, and delete it later
var.list %<>% 
  dplyr::mutate(Sample_ID = case_when(File_Name == "F002_170724_M216_218" ~ "E0615_2", 
                                      TRUE ~ Sample_ID))
                                      
# make sure the file_names were correctly ordered with those in mft
var.list %<>% 
  dplyr::mutate(tmp = factor(File_Name, levels = id.index$File_Name)) %>% 
  arrange(tmp) %>% 
  dplyr::select(-tmp)
View(var.list)
# rename colnames of mft
mft %>% 
  dplyr::select(any_of(id.index$File_Name)) %>% 
  set_names(var.list$Sample_ID)  %>% as_tibble() %>% 
  dplyr::mutate(across(everything(), ~dplyr::na_if(.x, 0))) -> tmp1
# combine metabolomic signature information
mft %>%
  as_tibble() %>% 
  dplyr::select(-any_of(id.index$File_Name)) %>% 
  cbind(tmp1) -> mdta

# HILIC----------------------------------------------
# Import the sample sequence ID file
read.table(str_c(inpath, 
  "/Maternal Metabolome",
  "/Metabolomics Profiling_Jones Lab_2017",
  "/hilic_sample_id_mapfile_combined_2017.txt"),
  header = TRUE, 
  fill = TRUE) %>% 
  set_names(c("File_Name", "Sample_ID", "Batch")) -> infofile2
View(infofile2)
# Extract file name as id.index
colnames(mft2)[1:10]
colnames(mft2)[11:dim(mft)[2]]
## create a vector of all of the column names 
colnames(mft2)[11:dim(mft)[2]] %>% 
  as.data.frame() %>% set_names("File_Name") -> id.index2
View(id.index2)
# Extract File_Name and Sample_ID from id.index
infofile2 %>% 
  # as_tibble() %>% 
  dplyr::filter(File_Name %in% id.index2$File_Name)  %>% 
  dplyr::mutate(
                Sample_ID = str_extract(Sample_ID, "(\\w\\d+-(1|2|3|PP)(?=-))|nist\\d_\\d|(q3\\w+\\d+_(\\d+\\w)_\\d)"), 
                Sample_ID = str_replace(Sample_ID, "-", "_")) %>% 
  dplyr::mutate(Sample_ID = case_when(str_detect(Sample_ID, "^nist|^q3") ~ str_c(Sample_ID,"_", Batch),
                TRUE ~ Sample_ID)) %>%              
  dplyr::select(-Batch) -> var.list2
# check duplicates
table(var.list2$Sample_ID) %>% 
  as.data.frame() %>% 
  filter(Freq > 1)# E0615 has two observations
# correct the sample id as E0615_2, and delete it later
infofile2 %>% 
  dplyr::filter(str_detect(Sample_ID, "E0615")) 
var.list2 %<>% 
  dplyr::mutate(Sample_ID = case_when(File_Name == "F002_170724_M216_217" ~ "E0615_2", 
                                      TRUE ~ Sample_ID))
# make sure the file_names were correctly ordered with those in mft
var.list2 %<>% 
  dplyr::mutate(tmp = factor(File_Name, levels = id.index2$File_Name)) %>% 
  arrange(tmp) %>% 
  dplyr::select(-tmp)
View(var.list2)
# rename colnames of mft
mft2 %>% 
  dplyr::select(any_of(id.index2$File_Name)) %>% 
  set_names(var.list2$Sample_ID)  %>% as_tibble() %>% 
  dplyr::mutate(across(everything(), ~dplyr::na_if(.x, 0))) -> tmp2
# combine metabolomic signature information
mft2 %>%
  as_tibble() %>% 
  dplyr::select(-any_of(id.index2$File_Name)) %>% 
  cbind(tmp2) -> mdta2


# Step 1.3 Log transformation --------------------------------------
# C18 ----------------
dim(mdta)
###check metabolomics feature intensity distribution -- check the fifth metabolic feature
hist(as.numeric(mdta[30,11:674]))
hist(as.numeric(log2(mdta[30,11:674])))
###Apply universal log2 transformation to the feature table
mdta.log <- log2(mdta[,11:674])
mdta.log <- cbind(mdta[,1:10],mdta.log)
mdta.log %>% as_tibble()
# Convert all NaN values to NA
mdta.log %<>% 
  dplyr::mutate(across(everything(), ~ if_else(is.na(.x), NA, .x)))
View(mdta.log)

# HILIC ----------------
dim(mdta2)
###check metabolomics feature intensity distribution -- check the fifth metabolic feature
hist(as.numeric(mdta2[30,11:674]))
hist(as.numeric(log2(mdta2[30,11:674])))
###Apply universal log2 transformation to the feature table
mdta2.log <- log2(mdta2[,11:674])
mdta2.log <- cbind(mdta2[,1:10],mdta2.log)
mdta2.log %>% as_tibble()
# Convert all NaN values to NA
mdta2.log %<>% 
  dplyr::mutate(across(everything(), ~ if_else(is.na(.x), NA, .x)))
View(mdta2.log)

# Step 1.4 Delete observation with E0615 ----------------
# Any questions upon this, contact Youran, Donghai and Mengyuan-------
# C18----
dim(mdta.log) # 674 columns
mdta.log %<>% 
  dplyr::select(-any_of(c("E0615", "E0615_1", "E0615_2", "E0615_PP")))
dim(mdta.log) # 672 columns

# HILIC----
dim(mdta2.log) # 674 columns
mdta2.log %<>% 
  dplyr::select(-any_of(c("E0615", "E0615_1", "E0615_2", "E0615_PP")))
dim(mdta2.log) # 672 columns

#  Upon this step, you have: ##################
## 1) filtered the feature table by removing low-presence and signals with bad data quality
## 2) replaced the colnames in the feature table with sample ID
## 3) replaced all missing values (0) with NA
## 4) log-transformed the data 
#  The feature table is clean and now ready for MWAS analysis
###############################################

# # Step 1.5 Save and export datasets ----------------

# # export the dataset
# mdta.log %>% 
#   write.csv(str_c(outpath, '/Met2017_mean.triplicate_log2.transformed_C18.csv'))
# mdta2.log %>% 
#   write.csv(str_c(outpath, '/Met2017_mean.triplicate_log2.transformed_HILIC.csv'))

# convert matrix from signature-level data into individual-level data ------
# C18--
mdta.log %>% 
  dplyr::select(11:ncol(mdta.log))  %>% 
  t() %>% 
  as_tibble() %>% 
  dplyr::mutate(Sample_ID = colnames(mdta.log[, 11:ncol(mdta.log)]), 
                subjectid = str_extract(Sample_ID, "\\w+\\d+(?=_)"), 
                visit = str_extract(Sample_ID, "(?<=[A-Z]\\d{4}\\_)\\d")) %>% 
  dplyr::select(Sample_ID, subjectid, visit,  everything()) -> m1
# m1 %>% 
#   write.csv(str_c(outpath, '/Met2017_C18_for.MWAS.csv'))

# HILIC--
mdta2.log %>% 
  dplyr::select(11:ncol(mdta2.log))  %>%
  t() %>% 
  as_tibble() %>% 
  dplyr::mutate(Sample_ID = colnames(mdta2.log[, 11:ncol(mdta2.log)]), 
                subjectid = str_extract(Sample_ID, "\\w+\\d+(?=_)"), 
                visit = str_extract(Sample_ID, "(?<=[A-Z]\\d{4}\\_)\\d")) %>% 
  dplyr::select(Sample_ID, subjectid, visit,  everything()) -> m2
# m2 %>% 
#   write.csv(str_c(outpath, '/Met2017_HILIC_for.MWAS.csv'))


# # match metabolites to be validated ----------------
# mdta.log = fread(str_c(outpath, "/Met2017_mean.triplicate_log2.transformed_C18.csv"))
# mdta2.log = fread(str_c(outpath, "/Met2017_mean.triplicate_log2.transformed_HILIC.csv"))

# import metabolite to be validated: traditional analysis (MWAS+traditional mediation)
meta.index = read_xlsx(str_c(getwd(), '/3_Outputs/1_Internal_validation/0_Met2020_metabolites_to_be_validated.xlsx'))
meta.index


meta_match = function(i){
  if(meta.index$Mode[i]=="Negative"){
    # c18
    mdta.log %>% as_tibble() %>% 
      dplyr::filter(mz >= (meta.index$mz[i] - (meta.index$mz[i]/1000000*10)) & mz <= (meta.index$mz[i] + (meta.index$mz[i]/1000000*10))) %>% # 10 ppm
      #dplyr::filter(time >= (meta.index$time[i]-60) & time <= (meta.index$time[i]+60)) %>% 
      dplyr::mutate(mode = "Negative", 
                    metabolite = meta.index$Metabolite_name[i]) %>% 
      dplyr::select(mode, metabolite, everything()) -> tmp
  }else if(meta.index$Mode[i]=="Positive"){
    # hilic
    mdta2.log %>% as_tibble() %>% 
      dplyr::filter(mz >= (meta.index$mz[i] - (meta.index$mz[i]/1000000*10)) & mz <= (meta.index$mz[i] + (meta.index$mz[i]/1000000*10))) %>% # 10 ppm
      #dplyr::filter(time >= (meta.index$time[i]-60) & time <= (meta.index$time[i]+60)) %>% 
      dplyr::mutate(mode = "Positive", 
                    metabolite = meta.index$Metabolite_name[i]) %>% 
      dplyr::select(mode, metabolite, everything()) -> tmp
  }
  return(tmp)
}

nrow(meta.index) # 10 metabolites in total to be matched
# 10ppm
# no retention time threshold set
match = purrr::map_dfr(1:nrow(meta.index), meta_match) # 12 matches, where multiple matching exist
match %>% View()


# delete multiple matching according to meta.index
# we will delete row=4 and row=9 (duplicates)
match[-c(4,9), ] %>% 
  write.csv(str_c(outpath, '/1_Met2017_metabolites_to_be_modelled.csv'))


# import metabolite to be validated: traditional analysis (MWAS+traditional mediation)
meta.index.H = readxl::read_excel(str_c(getwd(), '/3_Outputs/1_Internal_validation/0_Met2020_metabolites_to_be_validated_HDMA.xlsx'))
meta.index = meta.index.H %>% 
  dplyr::mutate(Mode = case_when(str_detect(Components, "c") ~ "Negative", 
                                 str_detect(Components, "h") ~ "Positive", 
                                 TRUE ~ NA))

i=6
meta_match = function(i){
  if(meta.index$Mode[i]=="Negative"){
    # c18
    mdta.log %>% as_tibble() %>% 
      dplyr::filter(mz >= (meta.index$mz[i] - (meta.index$mz[i]/1000000*10)) & mz <= (meta.index$mz[i] + (meta.index$mz[i]/1000000*10))) %>% # 10 ppm
      #dplyr::filter(time >= (meta.index$time[i]-60) & time <= (meta.index$time[i]+60)) %>% 
      dplyr::mutate(mode = "Negative", 
                    metabolite = meta.index$Metabolite_1[i]) %>% 
      dplyr::select(mode, metabolite, everything()) -> tmp
  }else if(meta.index$Mode[i]=="Positive"){
    # hilic
    mdta2.log %>% as_tibble() %>% 
      dplyr::filter(mz >= (meta.index$mz[i] - (meta.index$mz[i]/1000000*10)) & mz <= (meta.index$mz[i] + (meta.index$mz[i]/1000000*10))) %>% # 10 ppm
      #dplyr::filter(time >= (meta.index$time[i]-60) & time <= (meta.index$time[i]+60)) %>% 
      dplyr::mutate(mode = "Positive", 
                    metabolite = meta.index$Metabolite_1[i]) %>% 
      dplyr::select(mode, metabolite, everything()) -> tmp
  }
  if(nrow(tmp)>1){# if mulptiple matching, select that with the closet retention time
    tmp %>% 
      dplyr::mutate(tdiff = abs(time-meta.index$time[i])) %>% 
      arrange(tdiff) %>% 
      slice(1) -> tmp
  }
  return(tmp)
}

nrow(meta.index) # 368 metabolites in total to be matched

# 10ppm
# no retention time threshold set
match = purrr::map_dfr(1:nrow(meta.index), meta_match) # 336 mathes


# export
match %>% 
  write.csv(str_c(outpath, '/1_Met2017_metabolites_to_be_modelled_HDMA.csv'))
