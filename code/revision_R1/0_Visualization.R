rm(list=(ls()))
# 1- Prepare steps -------------------------------------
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
               "statmod", 
               "ggridges")

# set work directory
work.dir = str_c(getwd(), "")
inpath <- str_c(work.dir, "/1_Original_data")
outpath <- str_c(work.dir, "/3_Outputs")

# Create output folder for results in TRAP-PTB
if(!file.exists(str_c(outpath,"/Visualizations"))){
  dir.create(str_c(outpath,"/Visualizations"))
}
if(!file.exists(str_c(outpath,"/Visualizations/Fig3"))){
  dir.create(str_c(outpath,"/Visualizations/Fig3"))
}
if(!file.exists(str_c(outpath,"/Visualizations/Supplementary_Fig"))){
  dir.create(str_c(outpath,"/Visualizations/Supplementary_Fig"))
}

# 2- Draw Sankey plot -------------------------------------
# that contains exposures metabolites, pathways and outcomes

## 2.1 -read mediation results, as confirmed metabolites among annotated metabolites ----
fread(str_c(outpath, "/0_Appeal/2_Mediation", 
           "/1_pairwise_mediation_results.csv")) -> tmp1

## 2.2 - read metabolites information ----
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation",
            "/0_Confirmed_metabolites_XtoM_rawp0.05.csv")) %>% 
  dplyr::select(mz, time, Components, Mode, Metabolite_1:Metabolite_6) %>% 
  unique()  %>% 
rbind(fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation",
            "/0_Confirmed_metabolites_MtoY_rawp0.05.csv")) %>% 
  dplyr::select(mz, time, Components, Mode, Metabolite_1:Metabolite_6) %>% 
  unique()) %>% 
  unique()  %>% 
  dplyr::rename(Mediator = "Components") -> confirmed_metabolites

## 2.3 - combine all information for sankey plot ----
tmp1 %>% 
  left_join(confirmed_metabolites, by = c("Mediator", "Mode"))  -> df.sankey

## 2.4 - export for metabolite table ----
df.sankey %>% 
  dplyr::select(Exposure, Window, Outcome, #group variables
                Mediator, Mode, Visit, 
                mz, time, Metabolite_1:Metabolite_6) %>%
  dplyr::mutate(Exposure = str_c(Exposure, "(", Window, ")")) %>%
  dplyr::filter(Visit %in% c("v1", "v2")) %>% 
  group_by(Mediator, Mode, Visit) %>% 
  summarise(Exposures = paste(unique(Exposure), collapse = ", "),
            Outcomes = paste(unique(Outcome), collapse = ", "), .groups = "keep") -> exp
# combine mz, time and metabolite names
exp %<>% 
  ungroup() %>% 
  left_join(df.sankey %>% 
                dplyr::select(Mediator, Mode, Visit, 
                mz, time, Metabolite_1:Metabolite_6), 
            by = c("Mediator", "Mode", "Visit"))  %>% unique() %>% 
  dplyr::select(mz, time, Visit, everything())
exp %<>% 
  dplyr::mutate(across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "D-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "L-", "")))

### visit1 ----
exp %>% 
  dplyr::filter(Visit == "v1") -> exp.1
fread(str_c(outpath, "/DataAnalysis_9_HDMA",
      "/Full_Union_pathways_and_metabolites(not annotated)_v1.csv")) %>% 
  dplyr::select(pathways, mz, time, mode) %>% 
  dplyr::rename(Mode = "mode") %>% 
  dplyr::mutate(Mode = case_when(Mode == "positive" ~ "Positive", 
                                 Mode == "negative" ~ "Negative")) -> ptw.lst

purrr::pmap_dfr(list(.x = exp.1$mz, .y =exp.1$time, .z = exp.1$Mode), 
   function(.x, .y, .z){
    ptw.lst %>% 
      dplyr::filter(mz == .x & time == .y & Mode == .z) %>%
      unique() %>% 
      group_by(mz, time, Mode) %>% 
      summarise(Pathways = paste(pathways, collapse = ", "), .groups = "keep")
  }) -> tmp1

### visit2 ----
exp %>% 
  dplyr::filter(Visit == "v2") -> exp.2
fread(str_c(outpath, "/DataAnalysis_9_HDMA",
      "/Full_Union_pathways_and_metabolites(not annotated)_v2.csv")) %>% 
  dplyr::select(pathways, mz, time, mode) %>% 
  dplyr::rename(Mode = "mode") %>% 
  dplyr::mutate(Mode = case_when(Mode == "positive" ~ "Positive", 
                                 Mode == "negative" ~ "Negative")) -> ptw.lst

purrr::pmap_dfr(list(.x = exp.2$mz, .y =exp.2$time, .z = exp.2$Mode), 
   function(.x, .y, .z){
    ptw.lst %>% 
      dplyr::filter(mz == .x & time == .y & Mode == .z) %>%
      unique() %>% 
      group_by(mz, time, Mode) %>% 
      summarise(Pathways = paste(pathways, collapse = ", "), .groups = "keep")
  }) -> tmp2

# export
exp.1 %>%
  left_join(tmp1, by = c("mz", "time", "Mode")) %>% 
rbind(
exp.2 %>%
  left_join(tmp2, by = c("mz", "time", "Mode"))  
)  %>% 
  writexl::write_xlsx(str_c(outpath, "/Tables",
               "/1_Confirmed_Metabolites_and_related_Pathways.xlsx"))

## 2.5 draw sankey plot ----
# devtools::install_github("davidsjoberg/ggsankey")
library(ggsankey)
df.sankey %<>% 
  dplyr::mutate(across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "D-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "L-", "")))
df.sankey %>% 
  dplyr::filter(Visit == "v1") %>% 
  dplyr::select(Exposure, Window, Metabolite_1, Outcome, IDE, IDE.Pvalue) %>% 
  ungroup() -> sankey.v1
df.sankey %>% 
  dplyr::filter(Visit == "v2") %>% 
  dplyr::select(Exposure, Window, Metabolite_1, Outcome, IDE, IDE.Pvalue) %>% 
  ungroup()-> sankey.v2

# export
# we will manually distinguish time window using these exported files further 
sankey.v1 %>% 
  writexl::write_xlsx(str_c(outpath, "/Tables",
               "/2_Sankey_plot_data_v1.xlsx"))
sankey.v2 %>% 
  writexl::write_xlsx(str_c(outpath, "/Tables",
               "/2_Sankey_plot_data_v2.xlsx"))

sankey.v1 %>% 
  dplyr::filter(IDE.Pvalue < 0.05) %>%
  arrange(Exposure, Metabolite_1, Outcome)
sankey.v2 %>% 
  dplyr::filter(IDE.Pvalue < 0.05) %>%
  arrange(Exposure, Metabolite_1, Outcome)

# plot ------
# v1
sankey.v1 %>% 
  dplyr::filter(IDE.Pvalue < 0.05) %>%
  dplyr::select(-Window) %>% 
  group_by(Exposure, Metabolite_1, Outcome) %>% 
  dplyr::mutate(IDE_scaled = (abs(IDE)-min(abs(IDE)))/(max(abs(IDE))-min(abs(IDE))) + 2)  %>% 
  dplyr::mutate(IDE_scaled = ifelse(is.na(IDE_scaled), 2, IDE_scaled)) %>% 
  summarise(value = sum(IDE_scaled), .groups = "keep") %>%
  ungroup() %>% 
  dplyr::mutate(value_scaled = (abs(value)-min(abs(value)))/(max(abs(value))-min(abs(value))) + 2)  %>% 
  make_long(Exposure, Metabolite_1, Outcome, value = value_scaled) -> plot.1

plot.1 %>% View()
plot.1 %>% 
  ggplot(aes(x = x, 
             next_x = next_x, 
             node = node, 
             next_node = next_node,
             fill = factor(node), 
             label = node,
             value = value)) +
  geom_sankey(flow.alpha = 0.5) +
  geom_sankey_label(size = 3.5, color = 1, fill = "white") +
  scale_fill_viridis_d(option = "B", alpha = 0.95) + 
  theme_sankey()
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_A_visit1_sankey", ".png"), height = 7, width = 11, dpi = 600)
# without lables
plot.1 %>% 
  ggplot(aes(x = x, 
             next_x = next_x, 
             node = node, 
             next_node = next_node,
             fill = factor(node), 
             label = node,
             value = value)) +
  geom_sankey(flow.alpha = 0.5) +
  # geom_sankey_label(size = 3.5, color = 1, fill = "white") +
  scale_fill_viridis_d(option = "B", alpha = 0.95) + 
  theme_sankey()
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_A_visit1_sankey_without_label", ".png"), height = 7, width = 11, dpi = 600)

# v2
sankey.v2 %>% 
  dplyr::filter(IDE.Pvalue < 0.05) %>%
  dplyr::select(-Window) %>% 
  group_by(Exposure, Metabolite_1, Outcome) %>% 
  dplyr::mutate(IDE_scaled = (abs(IDE)-min(abs(IDE)))/(max(abs(IDE))-min(abs(IDE))) + 2)  %>% 
  dplyr::mutate(IDE_scaled = ifelse(is.na(IDE_scaled), 2, IDE_scaled)) %>% 
  summarise(value = sum(IDE_scaled), .groups = "keep") %>%
  ungroup() %>% 
  dplyr::mutate(value_scaled = (abs(value)-min(abs(value)))/(max(abs(value))-min(abs(value))) + 2)  %>% 
  make_long(Exposure, Metabolite_1, Outcome, value = value_scaled) -> plot.2

plot.2 %>% 
  ggplot(aes(x = x, 
             next_x = next_x, 
             node = node, 
             next_node = next_node,
             fill = factor(node), 
             label = node,
             value = value)) +
  geom_sankey(flow.alpha = 0.5) +
  geom_sankey_label(size = 3.5, color = 1, fill = "white") +
  scale_fill_viridis_d(option = "B", alpha = 0.95) + 
  theme_sankey()
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_A_visit2_sankey", ".png"), height = 7, width = 11, dpi = 600)
#without label
plot.2 %>% 
  ggplot(aes(x = x, 
             next_x = next_x, 
             node = node, 
             next_node = next_node,
             fill = factor(node), 
             label = node,
             value = value)) +
  geom_sankey(flow.alpha = 0.5) +
  # geom_sankey_label(size = 3.5, color = 1, fill = "white") +
  scale_fill_viridis_d(option = "B", alpha = 0.95) + 
  theme_sankey()
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_A_visit2_sankey_without_label", ".png"), height = 7, width = 11, dpi = 600)



# 3. Pathway visualizations for those overlapping with both exposures and outcomes, while within these pathways, at least one confirmed metabolite being identified --------------------------
## 3.1  pathways and related confirmed metabolites ----
fread(str_c(outpath, "/DataAnalysis_9_HDMA", 
           "/Annotated_metabolites_wthin_union_pathways_v1.csv")) %>% 
  dplyr::mutate(Visit = "v1") %>% 
rbind(
fread(str_c(outpath, "/DataAnalysis_9_HDMA", 
           "/Annotated_metabolites_wthin_union_pathways_v2.csv")) %>% 
  dplyr::mutate(Visit = "v2")
) %>% 
  dplyr::rename(Components = "mid") %>% 
  dplyr::mutate(Mode = case_when(mode == "negative" ~ "Negative", 
                                 mode == "positive" ~ "Positive")) %>% 
  dplyr::select(-mode) %>% 
  dplyr::select(mz, time, Mode, Visit, everything()) -> pathways.info
# split exposure and outcome separately
pathways.info %>% 
  dplyr::filter(linked.group == "exposure") -> XtoM.ptw
pathways.info %>% 
  dplyr::filter(linked.group == "outcome") -> MtoY.ptw

## 3.2 metabolites information ---- 
readxl::read_xlsx(str_c(outpath,"/@_mzMine", 
                        "/Part_1_Metabolite_Signatures_for_mzMine_Jan21.2026.xlsx"), sheet = "final version") %>% # metabolites in individual TRAP
  dplyr::select(mz, time, Components, Mode, Metabolite_1:Metabolite_6, all_of(c("Score #1-Youran", "Score #3-Donghai"))) %>% 
  dplyr::rename(Score_1 = "Score #1-Youran",
                Score_3 = "Score #3-Donghai") %>% 
  dplyr::filter(Score_1 == 3 | Score_3 == 3)  -> confirmed_metabolites_p1
readxl::read_xlsx(str_c(outpath,"/@_mzMine", 
                        "/Part_2_Metabolite_Signatures_for_mzMine_update_mixture_Jan21.2026.xlsx"), sheet = "final version") %>% # extra metabolites in TRAP mixture
  dplyr::select(mz, time, Components, Mode,  all_of(c("Score #1-Youran", "Score #3-Donghai"))) %>% 
  dplyr::rename(Score_1 = "Score #1-Youran",
                Score_3 = "Score #3-Donghai") %>% 
  dplyr::filter(Score_1 == 3 | Score_3 == 3)  -> confirmed_metabolites_p2
readxl::read_xlsx(str_c(outpath,"/@_mzMine", 
                        "/Part_3_Metabolites_to_be_confirmed_with_mzMine_union_unique_subset_for_HDMA_Jan21.2026.xlsx"), sheet = "final version") %>% # extra metabolites in TRAP mixture
  dplyr::select(mz, time, Components, Mode,  all_of(c("Score #1-Youran", "Score #3-Donghai"))) %>% 
  dplyr::rename(Score_1 = "Score #1-Youran",
                Score_3 = "Score #3-Donghai") %>% 
  dplyr::filter(Score_1 == 3 | Score_3 == 3)  -> confirmed_metabolites_p3
# merge
confirmed_metabolites_p1 %>%
  dplyr::mutate(Score_1 = as.character(Score_1), Score_3 = as.character(Score_3)) %>%  
  bind_rows(confirmed_metabolites_p2 %>% 
              dplyr::mutate(Score_1 = as.character(Score_1), Score_3 = as.character(Score_3))) %>% 
  bind_rows(confirmed_metabolites_p3 %>% 
              dplyr::mutate(Score_1 = as.character(Score_1), Score_3 = as.character(Score_3))) %>%               
  unique() -> confirmed_metabolites
# confirmed metabolite list to be used for mediation
confirmed_metabolites %>% 
  dplyr::select(mz, time, Components, Mode) %>% 
  dplyr::mutate(flag = "confirmed") -> meta.list

## 3.3 extract pathways and related metabolites ----
### 3.3.1 extract related metabolites
XtoM.ptw %>% 
  left_join(meta.list, by = c("mz", "time", "Components", "Mode"), relationship = "many-to-many") %>% 
  dplyr::filter(!is.na(flag) & str_detect(group, "mixture")==FALSE)  %>% 
  dplyr::select(mz, time, Mode, Components, Metabolite_name) %>% 
  unique() %>% 
  group_by(mz, time, Mode, Components) %>% 
  dplyr::mutate(name = paste0("Metabolite_", row_number())) %>%
  pivot_wider(names_from = name, values_from = Metabolite_name) %>%
  ungroup() -> meta.XtoM
MtoY.ptw %>% 
  left_join(meta.list, by = c("mz", "time", "Components", "Mode"), relationship = "many-to-many") %>% 
  dplyr::filter(!is.na(flag))  %>% 
  dplyr::select(mz, time, Mode, Components, Metabolite_name) %>% 
  unique() %>% 
  group_by(mz, time, Mode, Components) %>% 
  dplyr::mutate(name = paste0("Metabolite_", row_number())) %>%
  pivot_wider(names_from = name, values_from = Metabolite_name) %>% 
  ungroup() -> meta.MtoY

### 3.3.2 export raw files as supplementary files
#XtoM
XtoM.ptw %>% 
  left_join(meta.list, by = c("mz", "time", "Components", "Mode"), relationship = "many-to-many") %>% 
  dplyr::filter(!is.na(flag) & str_detect(group, "mixture")==FALSE)  %>% # remove mixture related metabolites
  dplyr::select(mz, time, Mode, Components, Visit, group, pathways) %>% 
  unique() %>% 
  left_join(meta.XtoM, by = c("mz", "time", "Mode", "Components")) -> XtoM
XtoM %<>% 
  dplyr::mutate(pathways = str_replace_all(pathways, fixed("ascorbate (vitamin c) and aldarate metabolism"), "ascorbate and aldarate metabolism"))
XtoM %<>% 
  dplyr::mutate(across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "D-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "L-", "")))
XtoM %>% 
  writexl::write_xlsx(str_c(outpath, "/Tables",
                            "/3_Union_pathways_for_XtoM_with_confirmed_metabolites.xlsx"))
# MtoY
MtoY.ptw %>% 
  left_join(meta.list, by = c("mz", "time", "Components", "Mode"), relationship = "many-to-many") %>% 
  dplyr::filter(!is.na(flag)) %>%
  dplyr::select(mz, time, Mode, Components, Visit, group, pathways) %>% 
  unique() %>% 
  left_join(meta.MtoY, by = c("mz", "time", "Mode", "Components")) -> MtoY
MtoY %<>% 
  dplyr::mutate(across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "D-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "L-", "")))  
MtoY %>%
  writexl::write_xlsx(str_c(outpath, "/Tables",
                            "/3_Union_pathways_for_MtoY_with_confirmed_metabolites.xlsx"))


## 3.4 extract unique and distinct pathways, as well as related metabolites ----
library(ggsankey)
XtoM = readxl::read_xlsx(str_c(outpath, "/Tables/Cleaned_tables",
                            "/SM_Table_for_FIg3f_Union_pathways_for_XtoM_with_confirmed_metabolites_[modified Feb08.2026].xlsx"))
MtoY = readxl::read_xlsx(str_c(outpath, "/Tables/Cleaned_tables",
                            "/SM_Table_for_Fig2e_Union_pathways_for_MtoY_with_confirmed_metabolites_[modified Feb08.2026].xlsx"))
XtoM %>% View()
### 3.4.1 visit1 -----
XtoM %>% 
  dplyr::filter(Visit =="v1") %>% 
  .$pathways %>% unique() # 17
MtoY %>% 
  dplyr::filter(Visit =="v1") %>% 
  .$pathways %>% unique() # 18

# visit 1: zero overlapping pathways
intersect(
  XtoM %>% 
  dplyr::filter(Visit =="v1") %>% 
  .$pathways %>% unique(), 
  MtoY %>% 
  dplyr::filter(Visit =="v1") %>% 
  .$pathways %>% unique()
)

# XtoM
XtoM %>% 
  dplyr::filter(Visit =="v1") %>% 
  dplyr::select(pathways, Metabolite_1, pathway_cat) %>% 
  dplyr::mutate(across(everything(), as.factor)) %>% 
  arrange(pathway_cat) %>% 
  unique()  %>% .$pathways  %>% unique() %>% 
  as.character() -> ptw.level # pathway-specific levels
XtoM %>% 
  dplyr::filter(Visit =="v1") %>% 
  dplyr::select(pathways, Metabolite_1, pathway_cat) %>% 
  dplyr::mutate(across(everything(), as.factor)) %>% 
  arrange(pathway_cat) %>% 
  dplyr::select(-pathway_cat) %>%
  unique() %>%   
  make_long(Metabolite_1, pathways) -> fig.sankey # plotdata for sankey
fig.sankey %>% 
  dplyr::filter(x == "Metabolite_1") %>% .$node %>% unique() -> meta.level #metabolite-specific levels
fig.sankey %>% 
  dplyr::mutate(node = factor(node, levels = c(meta.level,ptw.level, NA)), # variable 'node' contains all levels across metabolites and pathways.
                next_node = factor(next_node, levels = c(ptw.level,NA))) %>% # variable next_node only contains pathways of different levels.
  dplyr::mutate(fill_grp = case_when(
    x == "Metabolite_1" ~ node,
    x == "pathways" ~ "pathways"
  )) %>% 
  ggplot(aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(fill_grp), label = node)) +
  geom_sankey() + 
  # geom_sankey_label(size = 3.5, color = 1, fill = "white", 
  #                   hjust = 0.5, vjust = 0.5) +
  scale_fill_viridis_d(option = "D", alpha = 0.5) +
  theme_sankey() + 
  labs(title = "Union pathways for XtoM (visit-1) that contain confirmed metabolites")
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_B_union_pathways_XtoM_visit1_without_label", ".png"), 
            height = 14, width = 22, dpi = 600)
fig.sankey %>% 
  dplyr::mutate(node = factor(node, levels = c(meta.level,ptw.level, NA)), # variable 'node' contains all levels across metabolites and pathways.
                next_node = factor(next_node, levels = c(ptw.level,NA))) %>% # variable next_node only contains pathways of different levels.
  dplyr::mutate(fill_grp = case_when(
    x == "Metabolite_1" ~ node,
    x == "pathways" ~ "pathways"
  )) %>% 
  ggplot(aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(fill_grp), label = node)) +
  geom_sankey() + 
  geom_sankey_label(size = 3.5, color = 1, fill = "white", 
                    hjust = 0.5, vjust = 0.5) +
  scale_fill_viridis_d(option = "D", alpha = 0.5) +
  theme_sankey() + 
  labs(title = "Union pathways for XtoM (visit-1) that contain confirmed metabolites")
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_B_union_pathways_XtoM_visit1", ".png"), 
            height = 14, width = 22, dpi = 600)

# MtoY
MtoY %>% 
  dplyr::filter(Visit =="v1") %>% 
  dplyr::select(pathways, Metabolite_1, pathway_cat) %>% 
  dplyr::mutate(across(everything(), as.factor)) %>% 
  arrange(pathway_cat) %>% 
  unique()  %>% .$pathways  %>% unique() %>% 
  as.character() -> ptw.level # pathway-specific levels
MtoY %>% 
  dplyr::filter(Visit =="v1") %>% 
  dplyr::select(pathways, Metabolite_1, pathway_cat) %>% 
  dplyr::mutate(across(everything(), as.factor)) %>% 
  arrange(pathway_cat) %>% 
  dplyr::select(-pathway_cat) %>%
  unique() %>%   
  make_long(Metabolite_1, pathways) -> fig.sankey # plotdata for sankey
fig.sankey %>% 
  dplyr::filter(x == "Metabolite_1") %>% .$node %>% unique() -> meta.level #metabolite-specific levels
fig.sankey %>% 
  dplyr::mutate(node = factor(node, levels = c(meta.level,ptw.level, NA)), # variable 'node' contains all levels across metabolites and pathways.
                next_node = factor(next_node, levels = c(ptw.level,NA))) %>% # variable next_node only contains pathways of different levels.
  dplyr::mutate(fill_grp = case_when(
    x == "Metabolite_1" ~ node,
    x == "pathways" ~ "pathways"
  )) %>% 
  ggplot(aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(fill_grp), label = node)) +
  geom_sankey() + 
  #geom_sankey_label(size = 3.5, color = 1, fill = "white", 
  #                  hjust = 0.5, vjust = 0.5) +
  scale_fill_viridis_d(option = "D", alpha = 0.5) +
  theme_sankey() + 
  labs(title = "Union pathways for MtoY (visit-1) that contain confirmed metabolites")
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_B_union_pathways_MtoY_visit1_without_label", ".png"), 
        height = 14, width = 16, dpi = 600)
fig.sankey %>% 
  dplyr::mutate(node = factor(node, levels = c(meta.level,ptw.level, NA)), # variable 'node' contains all levels across metabolites and pathways.
                next_node = factor(next_node, levels = c(ptw.level,NA))) %>% # variable next_node only contains pathways of different levels.
  dplyr::mutate(fill_grp = case_when(
    x == "Metabolite_1" ~ node,
    x == "pathways" ~ "pathways"
  )) %>% 
  ggplot(aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(fill_grp), label = node)) +
  geom_sankey() + 
  geom_sankey_label(size = 3.5, color = 1, fill = "white", 
                    hjust = 0.5, vjust = 0.5) +
  scale_fill_viridis_d(option = "D", alpha = 0.5) +
  theme_sankey() + 
  labs(title = "Union pathways for MtoY (visit-1) that contain confirmed metabolites")
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_B_union_pathways_MtoY_visit1", ".png"), 
        height = 14, width = 16, dpi = 600)

### 3.4.2 visit2 -----
XtoM %>% 
  dplyr::filter(Visit =="v2") %>% 
  .$pathways %>% unique() # 13
MtoY %>% 
  dplyr::filter(Visit =="v2") %>% 
  .$pathways %>% unique() #22

# visit 2: one overlapping pathways
intersect(
  XtoM %>% 
  dplyr::filter(Visit =="v2") %>% 
  .$pathways %>% unique(), 
  MtoY %>% 
  dplyr::filter(Visit =="v2") %>% 
  .$pathways %>% unique()
)

# XtoM
XtoM %>% 
  dplyr::filter(Visit =="v2") %>% 
  dplyr::select(pathways, Metabolite_1, pathway_cat) %>% 
  dplyr::mutate(across(everything(), as.factor)) %>% 
  arrange(pathway_cat) %>% 
  unique()  %>% .$pathways  %>% unique() %>% 
  as.character() -> ptw.level # pathway-specific levels
XtoM %>% 
  dplyr::filter(Visit =="v2") %>% 
  dplyr::select(pathways, Metabolite_1, pathway_cat) %>% 
  dplyr::mutate(across(everything(), as.factor)) %>% 
  arrange(pathway_cat) %>% 
  dplyr::select(-pathway_cat) %>%
  unique() %>%   
  make_long(Metabolite_1, pathways) -> fig.sankey # plotdata for sankey
fig.sankey %>% 
  dplyr::filter(x == "Metabolite_1") %>% .$node %>% unique() -> meta.level #metabolite-specific levels
fig.sankey %>% 
  dplyr::mutate(node = factor(node, levels = c(meta.level,ptw.level, NA)), # variable 'node' contains all levels across metabolites and pathways.
                next_node = factor(next_node, levels = c(ptw.level,NA))) %>% # variable next_node only contains pathways of different levels.
  dplyr::mutate(fill_grp = case_when(
    x == "Metabolite_1" ~ node,
    x == "pathways" ~ "pathways"
  )) %>% 
  ggplot(aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(fill_grp), label = node)) +
  geom_sankey() + 
  #geom_sankey_label(size = 3.5, color = 1, fill = "white", 
  #                  hjust = 0.5, vjust = 0.5) +
  scale_fill_viridis_d(option = "D", alpha = 0.5) +
  theme_sankey() + 
  labs(title = "Union pathways for MtoY (visit-1) that contain confirmed metabolites")
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_B_union_pathways_XtoM_visit2_without_label", ".png"), 
        height = 14, width = 16, dpi = 600)

fig.sankey %>% 
  dplyr::mutate(node = factor(node, levels = c(meta.level,ptw.level, NA)), # variable 'node' contains all levels across metabolites and pathways.
                next_node = factor(next_node, levels = c(ptw.level,NA))) %>% # variable next_node only contains pathways of different levels.
  dplyr::mutate(fill_grp = case_when(
    x == "Metabolite_1" ~ node,
    x == "pathways" ~ "pathways"
  )) %>% 
  ggplot(aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(fill_grp), label = node)) +
  geom_sankey() + 
  geom_sankey_label(size = 3.5, color = 1, fill = "white", 
                    hjust = 0.5, vjust = 0.5) +
  scale_fill_viridis_d(option = "D", alpha = 0.5) +
  theme_sankey() + 
  labs(title = "Union pathways for XtoM (visit-2) that contain confirmed metabolites")
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_B_union_pathways_XtoM_visit2", ".png"), height = 6, width = 8, dpi = 600)


# MtoY
MtoY %>% 
  dplyr::filter(Visit =="v2") %>% 
  dplyr::select(pathways, Metabolite_1, pathway_cat) %>% 
  dplyr::mutate(across(everything(), as.factor)) %>% 
  arrange(pathway_cat) %>% 
  unique()  %>% .$pathways  %>% unique() %>% 
  as.character() -> ptw.level # pathway-specific levels
MtoY %>% 
  dplyr::filter(Visit =="v2") %>% 
  dplyr::select(pathways, Metabolite_1, pathway_cat) %>% 
  dplyr::mutate(across(everything(), as.factor)) %>% 
  arrange(pathway_cat) %>% 
  dplyr::select(-pathway_cat) %>%
  unique() %>%   
  make_long(Metabolite_1, pathways) -> fig.sankey # plotdata for sankey
fig.sankey %>% 
  dplyr::filter(x == "Metabolite_1") %>% .$node %>% unique() -> meta.level #metabolite-specific levels
fig.sankey %>% 
  dplyr::mutate(node = factor(node, levels = c(meta.level,ptw.level, NA)), # variable 'node' contains all levels across metabolites and pathways.
                next_node = factor(next_node, levels = c(ptw.level,NA))) %>% # variable next_node only contains pathways of different levels.
  dplyr::mutate(
    fill_grp = case_when(
      x == "Metabolite_1" ~ node,
     x == "pathways" ~ "pathways"
    ),
    label_color = case_when(
      node == "ascorbate and aldarate metabolism" ~ "#a30505a1",
      TRUE ~ "black"
    )
  ) %>% 
  ggplot(aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(fill_grp), label = node)) +
  geom_sankey() + 
  # geom_sankey_label(size = 3.5, fill = "white",
  #                   aes(label = node, color = label_color),
  #                   hjust = 0.5, vjust = 0.5) +
  scale_fill_viridis_d(option = "D", alpha = 0.5) +
  scale_colour_identity() +
  theme_sankey() + 
  labs(title = "Union pathways for MtoY (visit-2) that contain confirmed metabolites")
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_B_union_pathways_MtoY_visit2_without_label", ".png"), height = 14, width = 18, dpi = 600)
fig.sankey %>% 
  dplyr::mutate(node = factor(node, levels = c(meta.level,ptw.level, NA)), # variable 'node' contains all levels across metabolites and pathways.
                next_node = factor(next_node, levels = c(ptw.level,NA))) %>% # variable next_node only contains pathways of different levels.
  dplyr::mutate(
    fill_grp = case_when(
      x == "Metabolite_1" ~ node,
     x == "pathways" ~ "pathways"
    ),
    label_color = case_when(
      node == "ascorbate and aldarate metabolism" ~ "#a30505a1",
      TRUE ~ "black"
    )
  ) %>% 
  ggplot(aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(fill_grp), label = node)) +
  geom_sankey() + 
  geom_sankey_label(size = 3.5, fill = "white",
                    aes(label = node, color = label_color),
                    hjust = 0.5, vjust = 0.5) +
  scale_fill_viridis_d(option = "D", alpha = 0.5) +
  scale_colour_identity() +
  theme_sankey() + 
  labs(title = "Union pathways for MtoY (visit-2) that contain confirmed metabolites")
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_B_union_pathways_MtoY_visit2", ".png"), height = 14, width = 18, dpi = 600)




# 4 Draw hotplot for sensitive analyses strategies-------------
# 4.1 read data ------
# main analysis results
fread(str_c(outpath, "/0_Appeal/2_Mediation",
            "/1_pairwise_mediation_results.csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> main
# s1: season 
fread(str_c(outpath, "/0_Appeal/2_Mediation",
            "/1_pairwise_mediation_s1_season.csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s1
# s2: parity
fread(str_c(outpath, "/0_Appeal/2_Mediation",
            "/1_pairwise_mediation_s2_parity.csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s2
# s3: fullDAG
fread(str_c(outpath, "/0_Appeal/2_Mediation",
            "/1_pairwise_mediation_s3_fullDAG.csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s3
# s4: all
fread(str_c(outpath, "/0_Appeal/2_Mediation",
            "/1_pairwise_mediation_s4_all.csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s4
# s5: miniDAG
fread(str_c(outpath, "/0_Appeal/2_Mediation",
            "/1_pairwise_mediation_s5_miniDAG.csv")) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) -> s5



# 4.2 read metabolites information ----
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation", 
      "/0_Confirmed_metabolites_XtoM_rawp0.05.csv")) %>%
  dplyr::select(Components, Mode, Metabolite_1) %>% unique() %>% 
  dplyr::rename(Mediator = "Components") -> metabolites
#integrate metabolite information into results
main %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "main", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>% 
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue)
s1 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s1", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue)
s2 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s2", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue)
s3 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s3", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue)
s4 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s4", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue)
s5 %<>% 
  left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, Outcome, sep = "_"), 
                Group = "s5", 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y"))) %>% 
  as_tibble() %>% 
  arrange(Visit, Outcome, Window, Pair) %>% 
  dplyr::rename(Metabolite = "Metabolite_1") %>%
  dplyr::select(Group, Visit, Window, Exposure, Metabolite, Outcome, Pair, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue)

# 4.3 combine results ----
fig.sensi <- rbind(main, s1, s2, s3, s4, s5) %>% 
  dplyr::mutate(sig = ifelse(IDE.Pvalue < 0.05, 1, 0))
fig.sensi %>% 
  dplyr::filter(Group == "main" & sig == 1) %>% 
  .$Pair %>% as.character() %>% 
  unique() -> main.sig
fig.sensi %<>% 
  dplyr::filter(Pair %in% main.sig)
fig.sensi$Pair %>% unique() %>% as.matrix() %>% as.vector() -> pair.levels

library(patchwork)
library(RColorBrewer)

fig.sensi %<>% 
  dplyr::mutate(Group = factor(Group, levels = c("main", "s1", "s2", "s3", "s4", "s5")), 
                Pair = factor(Pair, levels = pair.levels), 
                Visit = factor(Visit, levels = c("v1", "v2")), 
                Exposure = factor(Exposure, levels = c("mixture", "CO", "NOx", "PM25")), 
                Metabolite = factor(Metabolite, levels = fig.sensi$Metabolite %>% unique()), 
                Outcome = factor(Outcome, levels = fig.sensi$Outcome %>% unique()))
                
#visit-1
fig.sensi %>% 
  dplyr::mutate(Metabolite = str_replace(Metabolite, "(D-|L-)", "")) %>%
  dplyr::filter(Visit == "v1") -> fig.sensi.v1

# p1: time windows
p1 = fig.sensi.v1 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Window)) + 
  scale_fill_manual(values = c("#FCEFC9", "#ACA6D1", "#8881BC", "#4850A0", "#103B95")) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p2: pollutants
p2 = fig.sensi.v1 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Exposure)) + 
  scale_fill_manual(values = c("lightgrey", "#dd9ba9", "#9085a4", "#c490b4")) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p3: metabolites
p3 = fig.sensi.v1 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Metabolite)) + 
  scale_fill_manual(values = brewer.pal(11, "Set3")[1:3]) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p4: outcomes
p4 = fig.sensi.v1 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Outcome)) + 
  scale_fill_manual(values = c("#C4C41A", "#BE1160", "#BAD3E9", "#F7C667", "#664498")) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p5: main figure
p5 = fig.sensi.v1 %>%       
  ggplot(aes(Group, Pair)) +
  geom_tile(aes(fill = IDE)) + 
  scale_fill_gradient2(low = "#16a0ca", high = "#dd4444ed", mid = "white", midpoint = 0) + 
  theme_bw() + 
  theme(panel.spacing = unit(0, "cm", data = NULL), 
        axis.text = element_text(size = 14), 
        axis.title = element_text(size = 14), 
        plot.title = element_text(size = 14, face = "bold")) +
  geom_point(data = fig.sensi.v1 %>% dplyr::filter(sig == 1),  # remember change datasets here
             aes(Group, Pair), 
             shape = 42, size = 8, color = "#4e4c4cf5") + 
  theme_bw() + 
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom")
# COMBINE
(p1|p2|p3|p4|p5) + plot_layout(widths = c(0.5,0.5,0.5,0.5, 5), guides = "collect") &
  theme(plot.margin = unit(c(0,0,0,0), "cm"), 
        legend.position = "right", 
        axis.text = element_text(size = 18))
# export
ggsave(str_c(outpath, "/Visualizations/0_SM_figs/Extended Data Fig8(visit-1)", ".tiff"), 
       height = 9, width = 8, dpi = 600)
  
#visit-2
fig.sensi %>% 
  dplyr::mutate(Metabolite = str_replace(Metabolite, "(D-|L-)", "")) %>%
  dplyr::filter(Visit == "v2") -> fig.sensi.v2

# p1: time windows
p1 = fig.sensi.v2 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Window)) + 
  scale_fill_manual(values = c("#FCEFC9", "#ACA6D1", "#8881BC", "#4850A0", "#103B95")) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p2: pollutants
p2 = fig.sensi.v2 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Exposure)) + 
  scale_fill_manual(values = c("lightgrey", "#dd9ba9", "#9085a4", "#c490b4")) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p3: metabolites
p3 = fig.sensi.v2 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Metabolite)) + 
  scale_fill_manual(values = brewer.pal(11, "Set3")[4:10]) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p4: outcomes
p4 = fig.sensi.v2 %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Outcome)) + 
  scale_fill_manual(values = c("#C4C41A", "#BE1160", "#BAD3E9", "#F7C667", "#664498")) + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
# p5: main figure
p5 = fig.sensi.v2 %>%       
  ggplot(aes(Group, Pair)) +
  geom_tile(aes(fill = IDE)) + 
  scale_fill_gradient2(low = "#16a0ca", high = "#dd4444ed", mid = "white", midpoint = 0) + 
  theme_bw() + 
  theme(panel.spacing = unit(0, "cm", data = NULL), 
        axis.text = element_text(size = 14), 
        axis.title = element_text(size = 14), 
        plot.title = element_text(size = 14, face = "bold")) +
  geom_point(data = fig.sensi.v2 %>% dplyr::filter(sig == 1),  # remember change datasets here
             aes(Group, Pair), 
             shape = 42, size = 8, color = "#4e4c4cf5") + 
  theme_bw() + 
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom")
# COMBINE
(p1|p2|p3|p4|p5) + plot_layout(widths = c(0.5,0.5,0.5,0.5, 5), guides = "collect") &
  theme(plot.margin = unit(c(0,0,0,0), "cm"), 
        legend.position = "right", 
        axis.text = element_text(size = 18))
# export
ggsave(str_c(outpath, "/Visualizations/0_SM_figs/Extended Data Fig8(visit-2)", ".tiff"), 
       height = 9, width = 8, dpi = 600)



# 5 Draw error bar plots for stratification analyses results-------------
# here we only plot pairs with significant results for IDE effects in main analyses
# since in mixture anallysis, we didnt observe any significant result, we didnt import mixture analyses related files in following codes
## 5.1 import data ----
# main analysis results
fread(str_c(outpath, "/0_Appeal/2_Mediation",
            "/1_pairwise_mediation_results.csv")) %>% 
# rbind(
# fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation",
#             "/1_Pairwise_mediation_results_p2_mixture_pollutant_and_cross_sectional_setting.csv"))
# ) %>% 
  dplyr::select(Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) %>% 
  dplyr::filter(IDE.Pvalue < 0.05) %>% 
  dplyr::mutate(Strat_grp = "Main analysis") -> main
# read metabolites information
fread(str_c(outpath, "/DataAnalysis_8_PairwiseMediation", 
      "/0_Confirmed_metabolites_XtoM_rawp0.05.csv")) %>%
  dplyr::select(Components, Mode, Metabolite_1) %>% unique() %>% 
  dplyr::rename(Mediator = "Components") -> metabolites
# combine
main %<>% 
  dplyr::left_join(metabolites, by = c("Mediator", "Mode"))

# pairs to be used
main %>% 
  dplyr::select(Visit, Window, Exposure, Mediator, Mode, Outcome) %>% unique() %>% 
  dplyr::mutate(flag = 1) -> pair

## 5.2 plotting ----
library(patchwork)
library(RColorBrewer)
### 5.2.1 insurance ----
fread(str_c(outpath, "/0_Appeal/2_Mediation",
            "/1_pairwise_mediation_strat_Insurrance.csv")) %>% 
  dplyr::select(Strat_grp, Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) %>% 
  left_join(pair, by = c("Visit", "Window", "Exposure", "Mediator", "Mode", "Outcome")) %>%
  dplyr::filter(flag == 1) -> insurance
insurance %>% 
  dplyr::mutate(Strat_grp = str_replace_all(Strat_grp, "Insurrance_", "")) %>% 
  dplyr::select(-flag) %>% 
  dplyr::left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  rbind(main) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, sep = "_"), 
                Strat_grp = factor(Strat_grp, levels = c("Private", "Medicaid", "Main analysis")), 
                Visit = factor(Visit, levels = c("v1", "v2")), 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y")), 
                Outcome = factor(Outcome, levels = c("birthga", "AllPTBvsAllTerm", "AllPTBvsFullTerm", "SpPTBvsHealthyTerm", "SpPTBvsHealthyFullTerm"))) %>% 
  unique() %>% 
  arrange(Window, Exposure, Mediator, Mode, Outcome, Strat_grp) -> plt.insurance

# export
plt.insurance %>% 
  fwrite(str_c(outpath, "/Tables/Cleaned_tables", 
               "/SM_Table_xx_Strat_analyses_insurance.csv"))

# processing data
plt.insurance %>% 
  dplyr::mutate(color = ifelse(Visit == "v1", "#0da308", "#a33049")) -> tmp
tmp$Pair %>% unique() -> pair.fcts
tmp %<>% 
  dplyr::mutate(Pair = factor(Pair, levels = pair.fcts))

# sub-figures
p1 = tmp %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Window)) + 
  scale_fill_manual(values = brewer.pal(11, "Spectral")[7:11]) + 
  facet_grid(Visit~., scales = "free") + 
  theme_minimal() +
  theme(#axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        strip.text.y = element_blank(), # remove y2 axis facet labels
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
p2 = tmp %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Exposure)) +
  scale_fill_manual(values = brewer.pal(11, "Set3")[1:3]) + 
  facet_grid(Visit~., scales = "free") + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        strip.text.y = element_blank(), # remove y2 axis facet labels
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
p3 = tmp %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Metabolite_1)) +
  scale_fill_manual(values = brewer.pal(11, "Set3")[4:9]) + 
  facet_grid(Visit~., scales = "free") + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        strip.text.y = element_blank(), # remove y2 axis facet labels
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
p4 = tmp %>%
  ggplot(aes(x = IDE, y = Pair)) + 
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey") +
  geom_point(aes(color = Strat_grp),
             size = 3,
             position = position_dodge(0.7)) + 
  geom_errorbar(aes(xmin = IDE.LCI, xmax = IDE.UCI, color = Strat_grp),
                width = 0.4,
                position = position_dodge(0.7)) + 
  scale_color_manual(values = c("#56B4E9", "#a33c30", "#20201e")) +
  facet_grid(Visit ~ Outcome, scales = "free") + 
  theme_bw() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom")

(p1|p2|p3|p4) + plot_layout(widths = c(0.5,0.5,0.5,7), guides = "collect") &
  theme(plot.margin = unit(c(0,0,0,0), "cm"), 
        legend.position = "bottom", 
        axis.text = element_text(size = 18))
# save
ggsave(str_c(outpath, "/Visualizations/0_SM_figs/Exd_Fig_x_Strat_analyses_insurance", ".png"), 
       height = 20, width = 23, dpi = 600)

### 5.2.2 infant sex ----
fread(str_c(outpath, "/0_Appeal/2_Mediation",
            "/1_pairwise_mediation_strat_InfantSex.csv")) %>% 
  dplyr::select(Strat_grp, Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) %>% 
  left_join(pair, by = c("Visit", "Window", "Exposure", "Mediator", "Mode", "Outcome")) %>%
  dplyr::filter(flag == 1) -> InfantSex
InfantSex %>% 
  dplyr::mutate(Strat_grp = str_replace_all(Strat_grp, "InfantSex_", "")) %>% 
  dplyr::select(-flag) %>% 
  dplyr::left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  rbind(main) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, sep = "_"), 
                Strat_grp = factor(Strat_grp, levels = c("Female", "Male", "Main analysis")), 
                Visit = factor(Visit, levels = c("v1", "v2")), 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y")), 
                Outcome = factor(Outcome, levels = c("birthga", "AllPTBvsAllTerm", "AllPTBvsFullTerm", "SpPTBvsHealthyTerm", "SpPTBvsHealthyFullTerm"))) %>% 
  unique() %>% 
  arrange(Window, Exposure, Mediator, Mode, Outcome, Strat_grp) -> plt.InfantSex

# export
plt.InfantSex %>% 
  fwrite(str_c(outpath, "/Tables/Cleaned_tables", 
               "/SM_Table_xx_Strat_analyses_InfantSex.csv"))
               
# processing data
plt.InfantSex %>% 
  dplyr::mutate(color = ifelse(Visit == "v1", "#0da308", "#a33049")) -> tmp
tmp$Pair %>% unique() -> pair.fcts
tmp %<>% 
  dplyr::mutate(Pair = factor(Pair, levels = pair.fcts))

# sub-figures
p1 = tmp %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Window)) + 
  scale_fill_manual(values = brewer.pal(11, "Spectral")[7:11]) + 
  facet_grid(Visit~., scales = "free") + 
  theme_minimal() +
  theme(#axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        strip.text.y = element_blank(), # remove y2 axis facet labels
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
p2 = tmp %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Exposure)) +
  scale_fill_manual(values = brewer.pal(11, "Set3")[1:3]) + 
  facet_grid(Visit~., scales = "free") + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        strip.text.y = element_blank(), # remove y2 axis facet labels
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
p3 = tmp %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Metabolite_1)) +
  scale_fill_manual(values = brewer.pal(11, "Set3")[4:9]) + 
  facet_grid(Visit~., scales = "free") + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        strip.text.y = element_blank(), # remove y2 axis facet labels
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
p4 = tmp %>%
  ggplot(aes(x = IDE, y = Pair)) + 
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey") +
  geom_point(aes(color = Strat_grp),
             size = 3,
             position = position_dodge(0.7)) + 
  geom_errorbar(aes(xmin = IDE.LCI, xmax = IDE.UCI, color = Strat_grp),
                width = 0.4,
                position = position_dodge(0.7)) + 
  scale_color_manual(values = c("#56B4E9", "#a33c30", "#20201e")) +
  facet_grid(Visit ~ Outcome, scales = "free") + 
  theme_bw() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom")

(p1|p2|p3|p4) + plot_layout(widths = c(0.5,0.5,0.5,7), guides = "collect") &
  theme(plot.margin = unit(c(0,0,0,0), "cm"), 
        legend.position = "bottom", 
        axis.text = element_text(size = 18))

ggsave(str_c(outpath, "/Visualizations/0_SM_figs/Exd_Fig_x_Strat_analyses_InfantSex", ".png"), 
       height = 20, width = 23, dpi = 600)

### 5.2.3 MarriedStatus ----
fread(str_c(outpath, "/0_Appeal/2_Mediation",
            "/1_pairwise_mediation_strat_MarriedStatus.csv")) %>% 
  dplyr::select(Strat_grp, Visit, Exposure, Window, Mediator, Mode, Outcome, IDE, IDE.LCI, IDE.UCI, IDE.Pvalue) %>% 
  arrange(Visit, Window, Exposure, Mediator, Mode, Outcome) %>% 
  left_join(pair, by = c("Visit", "Window", "Exposure", "Mediator", "Mode", "Outcome")) %>%
  dplyr::filter(flag == 1) -> MarriedStatus
MarriedStatus %>% 
  dplyr::mutate(Strat_grp = str_replace_all(Strat_grp, "MarriedStatus_", "")) %>% 
  dplyr::select(-flag) %>% 
  dplyr::left_join(metabolites, by = c("Mediator", "Mode")) %>% 
  rbind(main) %>% 
  dplyr::mutate(Pair = str_c(Window, Exposure, Metabolite_1, sep = "_"), 
                Strat_grp = factor(Strat_grp, levels = c("Not Married or Cohabitated", "Married or Cohabitated", "Main analysis")), 
                Visit = factor(Visit, levels = c("v1", "v2")), 
                Window = factor(Window, levels = c("cpt", "1m", "3m", "6m", "1y")), 
                Outcome = factor(Outcome, levels = c("birthga", "AllPTBvsAllTerm", "AllPTBvsFullTerm", "SpPTBvsHealthyTerm", "SpPTBvsHealthyFullTerm"))) %>% 
  unique() %>% 
  arrange(Window, Exposure, Mediator, Mode, Outcome, Strat_grp) -> plt.MarriedStatus


# export
plt.MarriedStatus %>% 
  fwrite(str_c(outpath, "/Tables/Cleaned_tables", 
               "/SM_Table_xx_Strat_analyses_MarriedStatus.csv"))
               
# processing data
plt.MarriedStatus %>% 
  dplyr::mutate(color = ifelse(Visit == "v1", "#0da308", "#a33049")) -> tmp
tmp$Pair %>% unique() -> pair.fcts
tmp %<>% 
  dplyr::mutate(Pair = factor(Pair, levels = pair.fcts))

# sub-figures
p1 = tmp %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Window)) + 
  scale_fill_manual(values = brewer.pal(11, "Spectral")[7:11]) + 
  facet_grid(Visit~., scales = "free") + 
  theme_minimal() +
  theme(#axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        strip.text.y = element_blank(), # remove y2 axis facet labels
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
p2 = tmp %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Exposure)) +
  scale_fill_manual(values = brewer.pal(11, "Set3")[1:3]) + 
  facet_grid(Visit~., scales = "free") + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        strip.text.y = element_blank(), # remove y2 axis facet labels
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
p3 = tmp %>% 
  ggplot(aes(x = 0, y = Pair)) + 
  geom_tile(aes(fill = Metabolite_1)) +
  scale_fill_manual(values = brewer.pal(11, "Set3")[4:9]) + 
  facet_grid(Visit~., scales = "free") + 
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom", 
        strip.text.y = element_blank(), # remove y2 axis facet labels
        axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
p4 = tmp %>%
  ggplot(aes(x = IDE, y = Pair)) + 
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey") +
  geom_point(aes(color = Strat_grp),
             size = 3,
             position = position_dodge(0.7)) + 
  geom_errorbar(aes(xmin = IDE.LCI, xmax = IDE.UCI, color = Strat_grp),
                width = 0.4,
                position = position_dodge(0.7)) + 
  scale_color_manual(values = c("#56B4E9", "#a33c30", "#20201e")) +
  facet_grid(Visit ~ Outcome, scales = "free") + 
  theme_bw() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        legend.position = "bottom")

(p1|p2|p3|p4) + plot_layout(widths = c(0.5,0.5,0.5,7), guides = "collect") &
  theme(plot.margin = unit(c(0,0,0,0), "cm"), 
        legend.position = "bottom", 
        axis.text = element_text(size = 18))

ggsave(str_c(outpath, "/Visualizations/0_SM_figs/Exd_Fig_x_Strat_analyses_MarriedStatus", ".png"), 
       height = 20, width = 23, dpi = 600)





# 6- draw Exposure-Metabolite sankey plots for manuscripts in main text and SM file-------
anno.XtoM = fread(str_c(outpath, "/DataAnalysis_6_Metabolite_annotation_XtoM", 
            "/Annotated_metabolites_XtoM_thresholds_mz10ppm_rawp0.05.csv")) %>% 
              dplyr::filter(Visit != "v12")
anno.XtoM %>% 
  group_by(MWAS_grp, Visit, Mode, Components) %>% 
  dplyr::mutate(tmp = 1:n()) %>% 
  ungroup() %>% 
  dplyr::select(mz, time, Components, Mode, Visit, MWAS_grp, tmp, Metabolite_name) %>%
  pivot_wider(names_prefix = c("Metabolite_"),
              names_from = "tmp",
              values_from = "Metabolite_name") %>%
  dplyr::mutate(across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "D-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "L-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "(R,R)-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "(S)-", "")), 
                across(Metabolite_1:Metabolite_6, ~ str_replace_all(.x, "DL-", ""))) -> anno.XtoM

# import confirmed metabolite list
readxl::read_xlsx(str_c(outpath,"/@_mzMine", 
                        "/Part_1_Metabolite_Signatures_for_mzMine_Jan21.2026.xlsx"), sheet = "final version") %>% # metabolites in individual TRAP
  dplyr::select(mz, time, Components, Mode, Metabolite_1:Metabolite_6, all_of(c("Score #1-Youran", "Score #3-Donghai"))) %>% 
  dplyr::rename(Score_1 = "Score #1-Youran",
                Score_3 = "Score #3-Donghai") %>% 
  dplyr::filter(Score_1 == 3 | Score_3 == 3)  -> confirmed_metabolites_p1
readxl::read_xlsx(str_c(outpath,"/@_mzMine", 
                        "/Part_2_Metabolite_Signatures_for_mzMine_update_mixture_Jan21.2026.xlsx"), sheet = "final version") %>% # extra metabolites in TRAP mixture
  dplyr::select(mz, time, Components, Mode,  all_of(c("Score #1-Youran", "Score #3-Donghai"))) %>% 
  dplyr::rename(Score_1 = "Score #1-Youran",
                Score_3 = "Score #3-Donghai") %>% 
  dplyr::filter(Score_1 == 3 | Score_3 == 3)  -> confirmed_metabolites_p2
readxl::read_xlsx(str_c(outpath,"/@_mzMine", 
                        "/Part_3_Metabolites_to_be_confirmed_with_mzMine_union_unique_subset_for_HDMA_Jan21.2026.xlsx"), sheet = "final version") %>% # extra metabolites in TRAP mixture
  dplyr::select(mz, time, Components, Mode,  all_of(c("Score #1-Youran", "Score #3-Donghai"))) %>% 
  dplyr::rename(Score_1 = "Score #1-Youran",
                Score_3 = "Score #3-Donghai") %>% 
  dplyr::filter(Score_1 == 3 | Score_3 == 3)  -> confirmed_metabolites_p3
# merge
confirmed_metabolites_p1 %>%
  dplyr::mutate(Score_1 = as.character(Score_1), Score_3 = as.character(Score_3)) %>%  
  bind_rows(confirmed_metabolites_p2 %>% 
              dplyr::mutate(Score_1 = as.character(Score_1), Score_3 = as.character(Score_3))) %>% 
  bind_rows(confirmed_metabolites_p3 %>% 
              dplyr::mutate(Score_1 = as.character(Score_1), Score_3 = as.character(Score_3))) %>%               
  unique() -> confirmed_metabolites
# flag
confirmed_metabolites %>%
  dplyr::select(Components, Mode) %>% 
  dplyr::mutate(Flag = "confirmed") %>% 
  unique() -> flag
# filter those confirmed with level-1 evidence
anno.XtoM %>% 
  left_join(flag, by=c("Components", "Mode")) %>% 
  dplyr::filter(Flag == "confirmed") %>% 
  dplyr::select(mz:Metabolite_1) %>% 
  dplyr::mutate(Exposure = str_extract(MWAS_grp, "\\w+(?=_(1m|3m|6m|1y|cpt)_)"),
                Window = str_extract(MWAS_grp, "(?<=_)(1m|3m|6m|1y|cpt)(?=_)")) %>% 
  dplyr::select(-MWAS_grp) %>%
  fwrite(str_c(outpath, "/Tables", 
              "/0_Confirmed_metabolites_but_pathway_to_be_manually_added.csv"))

# re-import data to be used plotting----
XtoM = readxl::read_xlsx(str_c(outpath, "/Tables/Cleaned_tables", 
              "/SM_Table_for_Fig3f(final)_XtoM_with_confirmed_metabolites_and_pathway_categories_(modified Feb08.2026).xlsx"))

# XtoM visit-1
XtoM %>% 
  dplyr::filter(Visit =="v1") %>% 
  dplyr::select(Metabolite_1, Pathway_cat) %>% 
  dplyr::mutate(across(everything(), as.factor)) %>% 
  arrange(Pathway_cat) %>% 
  unique()  %>% .$Metabolite_1  %>% unique() %>% 
  as.character() -> ptw.level # pathway-specific metabolite levels (to be drawn in figs)
XtoM %>% 
  dplyr::filter(Visit =="v1") %>% 
  dplyr::select(Exposure, Metabolite_1, Pathway_cat) %>% 
  dplyr::mutate(across(everything(), as.factor)) %>% 
  dplyr::mutate(Exposure = factor(Exposure, levels = c("mixture", "CO", "NOx", "PM25"))) %>%
  arrange(Pathway_cat, Exposure) %>% 
  dplyr::select(-Pathway_cat) %>%
  unique() %>%   
  make_long(Exposure,Metabolite_1) -> fig.sankey # plotdata for sankey
fig.sankey %>% 
  dplyr::filter(x == "Exposure") %>% .$node %>% unique() -> expo.level #exposure-specific levels
fig.sankey %>% 
  dplyr::mutate(node = factor(node, levels = c(expo.level,ptw.level, NA)), # variable 'node' contains all levels across metabolites and pathways.
                next_node = factor(next_node, levels = c(ptw.level,NA))) %>% # variable next_node only contains pathways of different levels.
  dplyr::mutate(fill_grp = case_when(
    x == "Exposure" ~ node,
    x == "Metabolite_1" ~ "metabolites"
  )) %>%
  dplyr::mutate(fill_grp = factor(fill_grp, levels = c(expo.level, "metabolites"))) %>%
  ggplot(aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(fill_grp), label = node)) +
  geom_sankey() + 
  # geom_sankey_label(size = 3.5, color = 1, fill = "white", 
  #                   hjust = 0.5, vjust = 0.5) +
  scale_fill_manual(values = c("lightgrey", "#dd9ba9", "#9085a4", "#c490b4", "#e9e9a8")) +
  theme_sankey() + 
  labs(title = "Confirmed metabolites for TRAP (visit-1)")
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_f_XtoM_confirmed_metabolites_visit1_without_label", ".png"), 
            height = 14, width = 22, dpi = 600)
fig.sankey %>% 
  dplyr::mutate(node = factor(node, levels = c(expo.level,ptw.level, NA)), # variable 'node' contains all levels across metabolites and pathways.
                next_node = factor(next_node, levels = c(ptw.level,NA))) %>% # variable next_node only contains pathways of different levels.
  dplyr::mutate(fill_grp = case_when(
    x == "Exposure" ~ node,
    x == "Metabolite_1" ~ "metabolites"
  )) %>%
  dplyr::mutate(fill_grp = factor(fill_grp, levels = c(expo.level, "metabolites"))) %>%
  ggplot(aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(fill_grp), label = node)) +
  geom_sankey() + 
  geom_sankey_label(size = 3.5, color = 1, fill = "white", 
                     hjust = 0.5, vjust = 0.5) +
  scale_fill_manual(values = c("lightgrey", "#dd9ba9", "#9085a4", "#c490b4", "#e9e9a8")) +
  theme_sankey() + 
  labs(title = "Confirmed metabolites for TRAP (visit-1)")
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_f_XtoM_confirmed_metabolites_visit1_with_label", ".png"), 
            height = 14, width = 22, dpi = 600)


# XtoM visit-2
XtoM %>% 
  dplyr::filter(Visit =="v2") %>% 
  dplyr::select(Metabolite_1, Pathway_cat) %>% 
  dplyr::mutate(across(everything(), as.factor)) %>% 
  arrange(Pathway_cat) %>% 
  unique()  %>% .$Metabolite_1  %>% unique() %>% 
  as.character() -> ptw.level # pathway-specific metabolite levels (to be drawn in figs)
XtoM %>% 
  dplyr::filter(Visit =="v2") %>% 
  dplyr::select(Exposure, Metabolite_1, Pathway_cat) %>% 
  dplyr::mutate(across(everything(), as.factor)) %>% 
  dplyr::mutate(Exposure = factor(Exposure, levels = c("mixture", "CO", "NOx", "PM25"))) %>%
  arrange(Pathway_cat, Exposure) %>% 
  dplyr::select(-Pathway_cat) %>%
  unique() %>%   
  make_long(Exposure,Metabolite_1) -> fig.sankey # plotdata for sankey
fig.sankey %>% 
  dplyr::filter(x == "Exposure") %>% .$node %>% unique() -> expo.level #exposure-specific levels
fig.sankey %>% 
  dplyr::mutate(node = factor(node, levels = c(expo.level,ptw.level, NA)), # variable 'node' contains all levels across metabolites and pathways.
                next_node = factor(next_node, levels = c(ptw.level,NA))) %>% # variable next_node only contains pathways of different levels.
  dplyr::mutate(fill_grp = case_when(
    x == "Exposure" ~ node,
    x == "Metabolite_1" ~ "metabolites"
  )) %>%
  dplyr::mutate(fill_grp = factor(fill_grp, levels = c(expo.level, "metabolites"))) %>%
  ggplot(aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(fill_grp), label = node)) +
  geom_sankey() + 
  # geom_sankey_label(size = 3.5, color = 1, fill = "white", 
  #                   hjust = 0.5, vjust = 0.5) +
  scale_fill_manual(values = c("lightgrey", "#dd9ba9", "#9085a4", "#c490b4", "#e9e9a8")) +
  theme_sankey() + 
  labs(title = "Confirmed metabolites for TRAP (visit-2)")
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_f_XtoM_confirmed_metabolites_visit2_without_label", ".png"), 
            height = 18, width = 14, dpi = 600)
fig.sankey %>% 
  dplyr::mutate(node = factor(node, levels = c(expo.level,ptw.level, NA)), # variable 'node' contains all levels across metabolites and pathways.
                next_node = factor(next_node, levels = c(ptw.level,NA))) %>% # variable next_node only contains pathways of different levels.
  dplyr::mutate(fill_grp = case_when(
    x == "Exposure" ~ node,
    x == "Metabolite_1" ~ "metabolites"
  )) %>%
  dplyr::mutate(fill_grp = factor(fill_grp, levels = c(expo.level, "metabolites"))) %>%
  ggplot(aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(fill_grp), label = node)) +
  geom_sankey() + 
  geom_sankey_label(size = 3.5, color = 1, fill = "white", 
                     hjust = 0.5, vjust = 0.5) +
  scale_fill_manual(values = c("lightgrey", "#dd9ba9", "#9085a4", "#c490b4", "#e9e9a8")) +
  theme_sankey() + 
  labs(title = "Confirmed metabolites for TRAP (visit-2)")
ggsave(str_c(outpath, "/Visualizations/Fig3/Fig3_f_XtoM_confirmed_metabolites_visit2_with_label", ".png"), 
            height = 18, width = 14, dpi = 600)
