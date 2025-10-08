# load packages
pacman::p_load("openxlsx", 
               "purrr", 
               "lubridate", 
               "dplyr", 
               "magrittr",
               "stringr", 
               "rlist", 
               "tidyverse", 
               "data.table", 
               "ddpcr")

# 1. set path [need to change]
outpath = str_c(getwd(), "/0-Manuscript/3_Code_files_for Github")

# 2. export R version
names(R.version) %>% as_tibble() %>% 
    cbind(R.version %>% as.matrix() %>% unlist() %>% as_tibble()) %>% 
    set_names(c("info", "value")) %>% 
  openxlsx::write.xlsx(str_c(outpath, "/R_version.xlsx"))

#  3. export packages versions
# pkg list
pkg.list = c("readxl", "purrr", "lubridate", "dplyr", "magrittr","stringr", "rlist", "tidyverse", "sf", "data.table", "ddpcr", "readxl", "purrr", "lubridate", 
             "dplyr", "magrittr","stringr", "rlist", "tidyverse", "tableone", 
             "ddpcr","glue", "qgcomp", "data.table", "statmod", 
             "statmod", "R6", "tictoc", "RColorBrewer", 
             "metapone", "kableExtra", "apLCMS", "xMSanalyzer","statmod", 
             "mediation", "HIMA", "PDM", 
             "ggplot2","ggtext", "ggridges", "ggVennDiagram", "UpSetR", "ComplexUpset", "ggbreak", "ggsankey", "ggpubr", "corrplot", 
             "patchwork", "RColorBrewer"
            ) %>% unique()            
# export package versions
installed.packages() %>% as_tibble() %>% 
    dplyr::filter(Package  %in% pkg.list) %>% 
    openxlsx::write.xlsx(str_c(outpath, "/Package_versions.xlsx"))
