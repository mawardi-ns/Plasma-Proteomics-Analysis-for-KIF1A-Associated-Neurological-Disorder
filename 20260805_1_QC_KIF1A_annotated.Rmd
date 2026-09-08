---
title: "KIF1A Quality Control Assessment"
author: "Habibah Agianda"
date: "2026-04-04"
edited : "2026-09-08"
output: html_document
---

```{r
knitr::opts_chunk$set(echo = TRUE)
library(tidyverse)
library(OlinkAnalyze)
library(dplyr)
library(stringr)
library(httr)
library(jsonlite)
library(tidyverse)
library(ggplot2)
library(dplyr)
library(stringr)
library(fuzzyjoin)
library(showtext)
library(readxl)
library(ggpubr)
library(plotly)
library(pheatmap)
library(knitr)

font_add(family = "mont", regular = "~/Documents/DEF-Lab/Montserrat/34872180009.ttf")
font_add(family = "label_font", regular = "~/Documents/DEF-Lab/Inter/static/Inter_18pt-Regular.ttf")

showtext_auto()

```

```{r}
files <- list.files("~/Documents/DEF-Lab/2. Project 2 Proteomics/Olink/Reanalyze", pattern = "\\.csv$", full.names = TRUE)

olink_data <- files %>%
  set_names(basename(.)) %>% 
  map_dfr(~ read_delim(
    .x, 
    delim = ";",              # <-- key fix
    locale = locale(decimal_mark = "."),  # change to "," if your decimals use commas
    trim_ws = TRUE,
    show_col_types = FALSE
  ), .id = "source_file")


```

# Olink data load

The olink data here is in **long-format** (sample by criteria). There are duplicates of sample code for each assay protein used in Olink Neurodegeneration 48 Target.

```{r
#Data loading and columns appending (plate_no, plate_well, SampleID, and Panel)
olink_data <- olink_data %>%
  mutate(
    plate_no = str_extract(source_file, "Plate\\d+") %>%   # extract "Plate" + digits, e.g. "Plate4"
                str_remove("Plate") %>%                     # strip the "Plate" prefix
                as.integer(),                                # -> 4
    plate_well = paste0("P", plate_no, "_", WellID),
    SampleID = plate_well
  )

olink_data <- olink_data %>%
  dplyr::mutate(
    Panel = dplyr::recode(
      Panel,
      "Olink Target 48 Neurodegeneration" = "T48 Neurodegeneration"
    )
  )

```

Filtering process using quantified value (QV) using **wide-format.**

```{r}
#data frame reformatting from long > wide
olink_data %>%
  group_by(Assay) %>%
  summarise(
    total = n(),
    n_NPX_NA = sum(is.na(NPX)),
    n_QuantifiedValue_NA = sum(is.na(QuantifiedValue)),
    .groups = "drop"
  ) %>%
  arrange(desc(n_QuantifiedValue_NA))

#The specific plate_well were excluded due to aberrant read for those in the list 
olink_data <- olink_data %>%
  filter(!plate_well %in% c("P2_A2", "P2_B2", "P2_C2", "P2_D2", 
                            "P2_E2", "P2_F2", "P2_G2", "P2_H2"))
  #filter(!Assay == "S100B") #per manufacturer's guideline (we ran 2025 panel with S100B included, but in 2026 they removed it)

#final format of the dataframe for QV wide-format
olink_data %>%
  group_by(Assay) %>%
  summarise(
    total                  = n(),
    n_NPX_NA               = sum(is.na(NPX)),
    n_QuantifiedValue_NA   = sum(is.na(QuantifiedValue)),
    n_NPX_below_zero       = sum(NPX < 0, na.rm = TRUE),        # NPX < 0
    .groups = "drop"
  ) %>%
  mutate(
    pct_NPX_NA             = round(n_NPX_NA / total * 100, 1),
    pct_QuantifiedValue_NA = round(n_QuantifiedValue_NA / total * 100, 1),
    pct_NPX_below_zero     = round(n_NPX_below_zero / total * 100, 1),
  ) %>%
  arrange(desc(n_QuantifiedValue_NA))
```

```{r}
#data missingness summarization and plotting
library(ggplot2)
library(dplyr)
missingness_summary <- olink_data %>%
  group_by(Assay) %>%
  summarise(
    total                  = n(),
    n_NPX_NA               = sum(is.na(NPX)),
    n_QuantifiedValue_NA   = sum(is.na(QuantifiedValue)),
    n_NPX_below_zero       = sum(NPX < 0, na.rm = TRUE),
    n_below_LLOQ           = sum(QuantifiedValue < LLOQ, na.rm = TRUE),
    n_above_ULOQ           = sum(QuantifiedValue > ULOQ, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    pct_NPX_NA             = round(n_NPX_NA / total * 100, 1),
    pct_QuantifiedValue_NA = round(n_QuantifiedValue_NA / total * 100, 1),
    pct_NPX_below_zero     = round(n_NPX_below_zero / total * 100, 1),
    pct_below_LLOQ         = round(n_below_LLOQ / total * 100, 1),
    pct_above_ULOQ         = round(n_above_ULOQ / total * 100, 1),
  ) %>%
  arrange(desc(n_QuantifiedValue_NA))

p_qc1 <- ggplot(missingness_summary, aes(x = reorder(Assay, pct_QuantifiedValue_NA), y = pct_QuantifiedValue_NA)) +
  geom_col(fill = "#a00000", alpha = 0.85) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey40") +
  coord_flip() +
  labs(
    title = "QuantifiedValue Missingness by Assay",
    x = NULL, y = "% Missing"
  ) +
  theme_classic(base_size = 14)

p_qc1
```

```{r}
missingness_overlay <- missingness_summary %>%
  dplyr::select(Assay, pct_QuantifiedValue_NA, pct_NPX_below_zero, 
                pct_below_LLOQ, pct_above_ULOQ, pct_NPX_NA)

p_qc_overlay <- ggplot(missingness_overlay, 
                        aes(x = reorder(Assay, pct_QuantifiedValue_NA))) +
  # Background: always 100% grey (the "valid" reference)
  geom_col(aes(y = 100), fill = "grey85", width = 0.7) +
  # Below LLOQ (widest overlay, most background)
  geom_col(aes(y = pct_below_LLOQ),     fill = "#f5c518", alpha = 0.85, width = 0.7) +
  # Below LOD / NPX < 0
  geom_col(aes(y = pct_NPX_below_zero), fill = "#e08c00", alpha = 0.85, width = 0.55) +
  # Missing NPX
  geom_col(aes(y = pct_NPX_NA),         fill = "#c05000", alpha = 0.85, width = 0.4) +
  # Missing QV (narrowest, most foreground)
  geom_col(aes(y = pct_QuantifiedValue_NA), fill = "#a00000", alpha = 0.95, width = 0.25) +
  # Above ULOQ (separate colour, same width as QV)
  geom_col(aes(y = pct_above_ULOQ),     fill = "#4a2377", alpha = 0.95, width = 0.25) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  labs(title = "Assay Data Quality Breakdown",
       x = NULL, y = "% of samples") +
  theme_classic(base_size = 14) +
  theme(
    axis.text  = element_text(size = 22),
    title      = element_text(size = 24),
    legend.position = "bottom",
    legend.text = element_text(size = 20)
  ) +
  # Manual legend via dummy points
  geom_point(aes(y = -999, color = "Valid (reference)"),  size = 0) +
  geom_point(aes(y = -999, color = "Below LLOQ"),         size = 0) +
  geom_point(aes(y = -999, color = "Below LOD (NPX < 0)"),size = 0) +
  geom_point(aes(y = -999, color = "Missing NPX"),        size = 0) +
  geom_point(aes(y = -999, color = "Missing QV"),         size = 0) +
  geom_point(aes(y = -999, color = "Above ULOQ"),         size = 0) +
  scale_color_manual(
    name = NULL,
    values = c(
      "Valid (reference)"  = "grey85",
      "Below LLOQ"         = "#f5c518",
      "Below LOD (NPX < 0)"= "#e08c00",
      "Missing NPX"        = "#c05000",
      "Missing QV"         = "#a00000",
      "Above ULOQ"         = "#4a2377"
    )
  ) +
  guides(color = guide_legend(override.aes = list(size = 5, shape = 15)))

p_qc_overlay
```

# Exclusive for KIF1A and EDTA controls

The master data of Olink protein intensity consists of multiple subtypes of HSP. For this specific study, we exclude non-KIF1A sample by filtering samples using PST tube (all KIF1A samples were sampled in EDTA tubes). `group=="Control/Sample_EDTA"` is the same as `spg=="Control/Sample_EDTA"`.

```{r}
#clinical metadata file loading 
manifest <- read_excel("~/Documents/DEF-Lab/2. Project 2 Proteomics/Olink/Chosen Patients.xlsx", col_names = TRUE)

#append plate_well and Sample_ID for file joining
manifest <- manifest %>%
  mutate(plate_well = paste0("P", plate_no, "_", well),
           SampleID = plate_well) %>%
  mutate(
    date_assessment = as.Date(date_assessment),
    date_sampling = as.Date(date_sampling),
    interval_days = as.numeric(difftime(date_sampling, date_assessment, units = "days"))
  ) %>%
  dplyr::select(-last_name, -first_name) %>%
  relocate(interval_days, .after = sample_correspond_to_assessment_no) %>%
  dplyr::filter(!group %in% c("Patient_PST", "Control_PST")) %>% # All subtypes other than KIF1A used PST tubes, removed
  dplyr::filter(!group %in% c("Olink_Internal_Control"))

manifest <- manifest %>%
   dplyr::mutate(
    group = dplyr::recode(
      group,
      "Control_EDTA" = "Control",
      "Patient_EDTA" = "Patient"
    )
  )%>%
  dplyr::mutate(spg = dplyr::recode(spg,"Control_EDTA" = "Control")) %>%
  dplyr::mutate(gene = dplyr::recode(gene,"Control_EDTA" = "Control")) 

#format change from wide > long 
merged_long_olink <- olink_data %>%
  inner_join(manifest, by = c("SampleID"))
```

```{r}
table(merged_long_olink$spg)
```

```{r}
#data missingness summarization and plotting
missingness_summary_clean <- merged_long_olink %>%
  group_by(Assay) %>%
  summarise(
    total                  = n(),
    n_NPX_NA               = sum(is.na(NPX)),
    n_QuantifiedValue_NA   = sum(is.na(QuantifiedValue)),
    n_NPX_below_zero       = sum(NPX < 0, na.rm = TRUE),
    n_below_LQL           = sum(QuantifiedValue < LQL, na.rm = TRUE),
    n_above_ULOQ           = sum(QuantifiedValue > ULOQ, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    pct_NPX_NA             = round(n_NPX_NA / total * 100, 1),
    pct_QuantifiedValue_NA = round(n_QuantifiedValue_NA / total * 100, 1),
    pct_NPX_below_zero     = round(n_NPX_below_zero / total * 100, 1),
    pct_below_LQL        = round(n_below_LQL / total * 100, 1),
    pct_above_ULOQ         = round(n_above_ULOQ / total * 100, 1),
  ) %>%
  arrange(desc(pct_below_LQL))

p_qc1_clean <- ggplot(missingness_summary_clean, aes(x = reorder(Assay, pct_QuantifiedValue_NA), y = pct_QuantifiedValue_NA)) +
  geom_col(fill = "#a00000", alpha = 0.85) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey40") +
  coord_flip() +
  labs(
    title = "QuantifiedValue Missingness by Assay",
    x = NULL, y = "% Missing"
  ) +
  theme_classic(base_size = 14)

ggsave(ggsave("p_qc1_clean.png",
       p_qc1_clean, width = 6, height = 6, dpi = 300))
write.csv(missingness_summary_clean, "~/Documents/DEF-Lab/2. Project 2 Proteomics/Olink/Olink Results/R Code/missingness_summary_clean_kif1a.csv")


p_qc1_clean
```

```{r}
missingness_overlay_clean <- missingness_summary_clean %>%
  dplyr::select(Assay, pct_QuantifiedValue_NA, pct_NPX_below_zero, 
                pct_below_LQL, pct_above_ULOQ, pct_NPX_NA)


# Create a consistent assay order based on overall below-LQL rate
assay_order <- missingness_summary_clean %>%
  arrange(pct_below_LQL) %>%
  pull(Assay)


p_qc_overlay_clean <- ggplot(missingness_overlay_clean, 
                        aes(x = reorder(Assay, pct_below_LQL))) +
  # Background: always 100% grey (the "valid" reference)
  geom_col(aes(y = 100), fill = "grey85", width = 0.7) +
  # Below LLOQ (widest overlay, most background)
  geom_col(aes(y = pct_below_LQL),     fill = "#f5c518", alpha = 0.85, width = 0.7) +
  # Below LOD / NPX < 0
  geom_col(aes(y = pct_NPX_below_zero), fill = "#e08c00", alpha = 0.85, width = 0.55) +
  # Missing NPX
  geom_col(aes(y = pct_NPX_NA),         fill = "#c05000", alpha = 0.85, width = 0.4) +
  # Missing QV (narrowest, most foreground)
  geom_col(aes(y = pct_QuantifiedValue_NA), fill = "#a00000", alpha = 0.95, width = 0.25) +
  # Above ULOQ (separate colour, same width as QV)
  geom_col(aes(y = pct_above_ULOQ),     fill = "#4a2377", alpha = 0.95, width = 0.25) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  labs(title = "Assay Data Quality Breakdown",
       x = NULL, y = "% of samples") +
  theme_classic(base_size = 14) +
  theme(
    axis.text  = element_text(size = 22),
    title      = element_text(size = 24),
    legend.position = "bottom",
    legend.text = element_text(size = 20)
  ) +
  # Manual legend via dummy points
  geom_point(aes(y = -999, color = "Valid (reference)"),  size = 0) +
  geom_point(aes(y = -999, color = "Below LQL"),         size = 0) +
  geom_point(aes(y = -999, color = "Below LOD (NPX < 0)"),size = 0) +
  geom_point(aes(y = -999, color = "Missing NPX"),        size = 0) +
  geom_point(aes(y = -999, color = "Missing QV"),         size = 0) +
  geom_point(aes(y = -999, color = "Above ULOQ"),         size = 0) +
  scale_color_manual(
    name = NULL,
    values = c(
      "Valid (reference)"  = "grey85",
      "Below LQL"         = "#f5c518",
      "Below LOD (NPX < 0)"= "#e08c00",
      "Missing NPX"        = "#c05000",
      "Missing QV"         = "#a00000",
      "Above ULOQ"         = "#4a2377"
    )
  ) +
  guides(color = guide_legend(override.aes = list(size = 5, shape = 15)))

ggsave("p_qc_overlay_clean_kif1a.png",
       p_qc_overlay_clean, width = 8, height = 10, dpi = 300)


p_qc_overlay_clean
```

```{r}
# Rebuild summary grouped by Assay + SubjectGroup
missingness_summary_bygroup <- merged_long_olink %>%
  group_by(Assay, spg) %>%
  summarise(
    total                = n(),
    n_NPX_NA             = sum(is.na(NPX)),
    n_QuantifiedValue_NA = sum(is.na(QuantifiedValue)),
    n_NPX_below_zero     = sum(NPX < 0 & !is.na(QuantifiedValue), na.rm = TRUE),
    n_below_LQL         = sum(QuantifiedValue < LQL & !is.na(QuantifiedValue) & 
                                 (NPX >= 0 | is.na(NPX)), na.rm = TRUE),
    n_above_ULOQ         = sum(QuantifiedValue > ULOQ & !is.na(QuantifiedValue), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    pct_NPX_NA             = round(n_NPX_NA / total * 100, 1),
    pct_QuantifiedValue_NA = round(n_QuantifiedValue_NA / total * 100, 1),
    pct_NPX_below_zero     = round(n_NPX_below_zero / total * 100, 1),
    pct_below_LQL         = round(n_below_LQL / total * 100, 1),
    pct_above_ULOQ         = round(n_above_ULOQ / total * 100, 1),
  )

missingness_overlay_bygroup <- missingness_summary_bygroup %>%
  dplyr::select(Assay, spg, pct_QuantifiedValue_NA, pct_NPX_below_zero,
                pct_below_LQL, pct_above_ULOQ, pct_NPX_NA)

missingness_overlay_bygroup <- missingness_overlay_bygroup %>%
  mutate(Assay = factor(Assay, levels = assay_order))

p_qc_overlay_bygroup <- ggplot(missingness_overlay_bygroup,
                        aes(x = reorder(Assay, pct_below_LQL))) +
  geom_col(aes(y = 100), fill = "grey85", width = 0.7) +
  geom_col(aes(y = pct_below_LQL),        fill = "#f5c518", alpha = 0.85, width = 0.7) +
  geom_col(aes(y = pct_NPX_below_zero),    fill = "#e08c00", alpha = 0.85, width = 0.55) +
  geom_col(aes(y = pct_NPX_NA),            fill = "#c05000", alpha = 0.85, width = 0.4) +
  geom_col(aes(y = pct_QuantifiedValue_NA),fill = "#a00000", alpha = 0.95, width = 0.25) +
  geom_col(aes(y = pct_above_ULOQ),        fill = "#4a2377", alpha = 0.95, width = 0.25) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  facet_wrap(~ spg, nrow = 2) +       # one panel per subtype side by side
  labs(title = "Assay Data Quality Breakdown by Subtype",
       x = NULL, y = "% of samples") +
  theme_classic(base_size = 14) +
  theme(
    axis.text        = element_text(size = 30),
    title            = element_text(size = 30),
    strip.text       = element_text(size = 30, face = "bold"),
    legend.position  = "bottom",
    legend.text      = element_text(size = 30)
  ) +
  geom_point(aes(y = -999, color = "Valid (reference)"),   size = 0) +
  geom_point(aes(y = -999, color = "Below LQL"),          size = 0) +
  geom_point(aes(y = -999, color = "Below LOD (NPX < 0)"), size = 0) +
  geom_point(aes(y = -999, color = "Missing NPX"),         size = 0) +
  geom_point(aes(y = -999, color = "Missing QV"),          size = 0) +
  geom_point(aes(y = -999, color = "Above ULOQ"),          size = 0) +
  scale_color_manual(
    name = NULL,
    values = c(
      "Valid (reference)"   = "grey85",
      "Below LQL"          = "#f5c518",
      "Below LOD (NPX < 0)" = "#e08c00",
      "Missing NPX"         = "#c05000",
      "Missing QV"          = "#a00000",
      "Above ULOQ"          = "#4a2377"
    )
  ) +
  guides(color = guide_legend(override.aes = list(size = 5, shape = 15)))

ggsave("p_qc_overlay_bygroup_kif1a.png",
       p_qc_overlay_bygroup, width = 8, height = 12, dpi = 300)

p_qc_overlay_bygroup
```

# Downstream exploration

Three proteins: ==GDNF, NLGN1, and SNCAIP== are missing quantified value >10% 
We decided to explore:

1. Remove GDNF, NLGN1, and SNCAIP for further analysis
2. Impute with median values?

This is the distribution of the proteins (for all, including internal controls)

```{r}
# Visualise distributions
p_distribution <- olink_data %>%
  #filter(Assay %in% flagged) %>%
  ggplot(aes(x = log10(QuantifiedValue), fill = SampleType)) +
  geom_histogram(bins = 40, alpha = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "red") +
  facet_wrap(~ Assay, scales = "free") +
  labs(title = "QV distribution") +
       #subtitle = "Red dashed line = NPX of 0") +
  theme_bw() +
  theme(legend.position = "none")
p_distribution

ggsave(ggsave("prot_dist_kif1a.png",
       p_distribution, width = 6, height = 6, dpi = 300))

```

```{r}

# Visualise distributions
p_distribution2 <- olink_data %>%
  #filter(Assay %in% flagged) %>%
  ggplot(aes(x = log2(QuantifiedValue), fill = SampleType)) +
  geom_histogram(bins = 40, alpha = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "red") +
  facet_wrap(~ Assay, scales = "free") +
  labs(title = "QV distribution") +
       #subtitle = "Red dashed line = NPX of 0") +
  theme_bw() +
  theme(legend.position = "none")
p_distribution2

ggsave(ggsave("prot_dist_log2_kif1a.png",
       p_distribution2, width = 6, height = 6, dpi = 300))

```

```{r}
#Table of % below LQL for all proteins
pct_below_LQL_table <- missingness_summary_clean %>%
  select(Assay, pct_below_LQL) %>%
  arrange(desc(pct_below_LQL))

print(pct_below_LQL_table)

#Table of % below LQL, separated by group
pct_below_LQL_by_group <- missingness_overlay_bygroup %>%
  select(Assay, spg, pct_below_LQL) %>%
  arrange(spg, desc(pct_below_LQL))

print(pct_below_LQL_by_group)
```

```{r}
library(gt)

missingness_overlay_bygroup %>%
  select(Assay, spg, pct_below_LQL) %>%
  arrange(spg, desc(pct_below_LQL)) %>%
  group_by(spg) %>%
  gt() %>%
  tab_header(title = "Percent of Samples Below LQL by Protein and Group") %>%
  fmt_number(columns = pct_below_LQL, decimals = 1) %>%
  cols_label(
    Assay = "Protein",
    pct_below_LQL = "% Below LQL"
  ) %>%
  data_color(
    columns = pct_below_LQL,
    colors = scales::col_numeric(
      palette = c("white", "#A00000"),
      domain = c(0, 100)
    )
  )
```

```{r}
library(gt)

gt_table <- missingness_summary_bygroup %>%
  select(Assay, spg, pct_below_LQL) %>%
  arrange(spg, desc(pct_below_LQL)) %>%
  gt()

# Word doc (for manuscript supplement)
gtsave(gt_table, "pct_below_LQL_table.docx")


```

```{r}
library(gt)

gt_table_all <- missingness_summary_clean %>%
  select(Assay, pct_below_LQL) %>%
  arrange(desc(pct_below_LQL)) %>%
  gt() %>%
  tab_header(title = "Percent of Samples Below LQL by Protein (All Samples)") %>%
  fmt_number(columns = pct_below_LQL, decimals = 1) %>%
  cols_label(
    Assay = "Protein",
    pct_below_LQL = "% Below LQL"
  ) %>%
  data_color(
    columns = pct_below_LQL,
    colors = scales::col_numeric(
      palette = c("white", "#A00000"),
      domain = c(0, 100)
    )
  )

gt_table_all
```

```{r}
gtsave(gt_table_all, "pct_below_LQL_table_all.docx")
```

# Handling missingness (assay level inspection)

The following section is reserved for code to handle missingness and filter out proteins below the lower limit of quantification (LLOQ) threshold. 

- Dropped proteins: depending on the threshold of LQL (this term is interchangeable with LLOQ).
- Imputation with LQL values.

```{r}
#Identify proteins with >30% below LQL
proteins_to_drop <- missingness_summary_clean %>%
  filter(pct_below_LQL > 50) %>%
  pull(Assay)

cat("Proteins removed (>50% below LQL):", paste(proteins_to_drop, collapse = ", "), "\n")

```

```{r}
merged_long_olink <- merged_long_olink %>%
  mutate(
    detect_status = case_when(
      is.na(QuantifiedValue)        ~ "Missing QV",
      BelowLQL == "TRUE"            ~ "Below LQL",
      QuantifiedValue > ULOQ        ~ "Above ULOQ",
      TRUE                          ~ "Detected"
    ),
    detect_status = factor(detect_status, 
                           levels = c("Detected", "Below LQL", "Above ULOQ", "Missing QV"))
  )
```

```{r}
#Remove flagged proteins
olink_data_clean <- merged_long_olink %>%
  filter(!Assay %in% proteins_to_drop)

#Impute remaining below-LQL values with LQL per Pui Lee's lab instructions 

olink_data_clean <- olink_data_clean %>%
  mutate(
    QuantifiedValue_imp = case_when(
      BelowLQL == "TRUE" & !is.na(LQL) ~ LQL,
      TRUE                              ~ QuantifiedValue
    )
  )


olink_data_wide <- olink_data_clean %>%
  dplyr::select(SampleID, WellID, plate_no.x, Assay, NPX, QuantifiedValue_imp) %>%
  pivot_wider(
    id_cols = c(SampleID, WellID, plate_no.x),   # these stay as identifiers
    names_from = Assay,                     # each assay becomes a column
    values_from = QuantifiedValue_imp           # values fill in with QV
  )

#Final modification for wide format 
olink_data_wide <- olink_data_wide %>%
  mutate(plate_well = paste0("P", plate_no.x, "_", WellID))  %>%
  dplyr::select (-SampleID, -WellID, -plate_no.x)

```

```{r}
status_cols <- c(
  "Detected"   = "#4a4a4a",
  "Below LQL"  = "#f5c518",
  "Above ULOQ" = "#4a2377",
  "Missing QV"  = "#a00000"
)

p_density <- merged_long_olink %>% #using raw
  #filter(!is.na(QuantifiedValue)) %>%
  ggplot(aes(x = log2(QuantifiedValue))) +
  geom_density(fill = "grey80", alpha = 0.5) +
  geom_rug(aes(color = detect_status), alpha = 0.8, sides = "b",
                    linewidth = 1.5, length = unit(0.08, "npc")) +
  facet_wrap(~ Assay, scales = "free", ncol = 6) +
  scale_color_manual(values = status_cols) +
  labs(title = "Log2(QV) Density with Detection Status",
       x = "log2(pg/mL)", y = "Density", color = NULL) +
  theme_bw(base_size = 12) +
  theme(strip.text = element_text(size = 30, face = "bold"),
        legend.position = "bottom",
        plot.title      = element_text(size = 30, face = "bold", hjust = 0.5),
    axis.text       = element_text(size = 24),
    axis.title      = element_text(size = 30),
    legend.text = element_text(size=30),
    plot.margin     = margin(15, 20, 15, 15)
  )

ggsave(
  "qc_density_kif1a.png",
  p_density,
  width  = 9,
  height = 9,
  dpi    = 300,
  limitsize = FALSE
)

p_density
```

```{r}
p_violin <- olink_data_clean %>%
  filter(!is.na(QuantifiedValue)) %>%
  ggplot(aes(x = detect_status, y = log2(QuantifiedValue_imp), fill = detect_status)) + #using an imputed value
  geom_violin(alpha = 0.5, scale = "width") +
  geom_jitter(size = 0.3, alpha = 0.4, width = 0.2) +
  facet_wrap(~ Assay, scales = "free_y", ncol = 6) +
  scale_fill_manual(values = status_cols) +
  labs(title = "Distribution by Detection Status (Imputed)",
       x = NULL, y = "log2(pg/mL)") +
  theme_bw(base_size = 12) +
  theme(strip.text = element_text(size = 20, face = "bold"),
        legend.position = "bottom",
        plot.title      = element_text(size = 32, face = "bold", hjust = 0.5),
    axis.text       = element_text(size = 12),
    axis.title      = element_text(size = 20),
    title = element_text(size = 20),
    legend.text = element_text(size=12),
    plot.margin     = margin(15, 20, 15, 15)
  )

ggsave(
  "qc_violin_kif1a.png",
  p_violin,
  width  = 9,
  height = 9,
  dpi    = 300,
  limitsize = FALSE
)


p_violin
```

```{r}
p_violin2 <- merged_long_olink %>%
  filter(!is.na(QuantifiedValue)) %>%
  ggplot(aes(x = detect_status, y = log2(QuantifiedValue), fill = detect_status)) + #using an imputed value
  geom_violin(alpha = 0.5, scale = "width") +
  geom_jitter(size = 0.3, alpha = 0.4, width = 0.2) +
  facet_wrap(~ Assay, scales = "free_y", ncol = 6) +
  scale_fill_manual(values = status_cols) +
  labs(title = "Distribution by Detection Status",
       x = NULL, y = "log2(pg/mL)") +
  theme_bw(base_size = 12) +
  theme(strip.text = element_text(size = 20, face = "bold"),
        legend.position = "bottom",
        plot.title      = element_text(size = 32, face = "bold", hjust = 0.5),
    axis.text       = element_text(size = 12),
    axis.title      = element_text(size = 20),
    title = element_text(size = 20),
    legend.text = element_text(size=12),
    plot.margin     = margin(15, 20, 15, 15)
  )

ggsave(
  "qc_violin2_kif1a.png",
  p_violin2,
  width  = 9,
  height = 9,
  dpi    = 300,
  limitsize = FALSE
)


p_violin2
```

## Assay filtering after initial inspection

This looks like the imputed value actually make the distribution skewed with spikes. To account for this, we decided to: 

1. Use a cut-off of 50% --> remove
2. Those that retains --> use the actual value even below LQL
   
   
   
   Previously `merged_long_olink` contains all intensity reading value (raw) without minimum 50% read across all samples minimum, whereas `olink_data_clean` is `merged_long_olink` after filtering, and `olink_data_wide` is the wide form of `olink_data_clean`.

```{r}
#Remove flagged proteins
olink_data_clean <- merged_long_olink %>%
  filter(!Assay %in% proteins_to_drop)

olink_data_wide <- olink_data_clean %>%
  dplyr::select(SampleID, WellID, plate_no.x, Assay, NPX, QuantifiedValue) %>%
  pivot_wider(
    id_cols = c(SampleID, WellID, plate_no.x),   # these stay as identifiers
    names_from = Assay,                     # each assay becomes a column
    values_from = QuantifiedValue          # values fill in with QV
  )

olink_data_wide <- olink_data_wide %>%
  mutate(plate_well = paste0("P", plate_no.x, "_", WellID))  %>%
  dplyr::select (-SampleID, -WellID, -plate_no.x)


write.csv(olink_data_wide, "~/Documents/DEF-Lab/2. Project 2 Proteomics/Olink/olink_data_wide_kif1a.csv")
write.csv(olink_data_clean, "~/Documents/DEF-Lab/2. Project 2 Proteomics/Olink/olink_data_clean_kif1a.csv")

```

# PCA plot visualization

PCA plot visualization used the filtered data, leaving assays that did not pass the QC removed. Samples are colored based on plate_no to check batch effects and group to see if the separation or clustering aligns with group division. 

```{r}
#PCA colored by plate_no (batch effect check)

# Build protein matrix from clean data
pca_plate_wide <- olink_data_clean %>%
  dplyr::select(SampleID, Assay, QuantifiedValue, run_no) %>%
  pivot_wider(
    id_cols = c(SampleID, run_no),
    names_from = Assay,
    values_from = QuantifiedValue
  )

# Extract metadata before matrix conversion
run_meta <- pca_plate_wide %>%
  dplyr::select(SampleID, run_no)

# Protein matrix (drop ID columns)
expr_mat <- pca_plate_wide %>%
  dplyr::select(-SampleID, -run_no) %>%
  as.matrix()

# Drop samples with any NA
complete_rows <- complete.cases(expr_mat)
expr_mat <- expr_mat[complete_rows, ]
run_meta <- run_meta[complete_rows, ]

# Log-transform and scale
expr_mat_scaled <- scale(log1p(expr_mat))

# Run PCA
pca_plate <- prcomp(expr_mat_scaled, center = FALSE, scale. = FALSE)
# (already centered/scaled above)

pca_plate_df <- data.frame(
  SampleID = run_meta$SampleID,
  run_no = factor(run_meta$run_no),
  pca_plate$x[, 1:2]
) %>%
  left_join(
    olink_data_clean %>% distinct(SampleID, spg),
    by = "SampleID"
  )

# Variance explained
ve1 <- round(summary(pca_plate)$importance[2, 1] * 100, 1)
ve2 <- round(summary(pca_plate)$importance[2, 2] * 100, 1)

# Plot
plate_colors <- c(
  "1" = "#4a2377",
  "2" = "#a00000",
  "3" = "#298c8c",
  "4" = "#e08c00", 
  "5" = "blue",
  "6" = "grey"

)

run_no_colors <- c(
  "1" = "#4a2377",
  "2" = "#a00000")

spg_colors <- c(
  "KIF1A" = "#e08c00",
  "Control" = "grey")

p_pca_plate <- ggplot(pca_plate_df, aes(x = PC1, y = PC2, color = spg, fill = spg )) +
  geom_point(size = 2, alpha = 0.5) +
  stat_ellipse(
    type = "norm",
    geom = "polygon",
    alpha = 0.12,        # light fill, so points stay visible
    linetype = "dashed",
    linewidth = 0.6
  ) +
  scale_color_manual(values = spg_colors) +
  scale_fill_manual(values = spg_colors) +
  labs(
    title = "PCA by Group",
    x = paste0("PC1 (", ve1, "%)"),
    y = paste0("PC2 (", ve2, "%)"),
    color = "Group"
  ) +
  theme_bw(base_size = 20) +
  theme(
    plot.title = element_text(family = "mont", size = 32, face = "bold"),
    text = element_text(family = "mont")
  )

ggsave("pca_by_group_kif1a.png", p_pca_plate, width = 10, height = 8, dpi = 300)

p_pca_plate
```

```{r}
#PCA colored by group, faceted across PC1/PC2/PC3 pairs

# (same setup as before, just pull PC1:PC3 instead of PC1:PC2)
pca_plate_df <- data.frame(
  SampleID = run_meta$SampleID,
  run_no   = factor(run_meta$run_no),
  pca_plate$x[, 1:3]   # <- now includes PC3
) %>%
  left_join(
    olink_data_clean %>% distinct(SampleID, spg),
    by = "SampleID"
  )

# Variance explained for PC1-PC3
ve <- round(summary(pca_plate)$importance[2, 1:3] * 100, 1)
ve1 <- ve[1]; ve2 <- ve[2]; ve3 <- ve[3]

# Build a long df with one row per (sample, pair), carrying x/y + labels
make_pair <- function(df, xcol, ycol, xlab, ylab, pair_label) {
  df %>%
    transmute(
      SampleID, spg,
      x = .data[[xcol]],
      y = .data[[ycol]],
      xlab = xlab,
      ylab = ylab,
      pair = pair_label
    )
}

pca_long <- bind_rows(
  make_pair(pca_plate_df, "PC1", "PC2", paste0("PC1 (", ve1, "%)"), paste0("PC2 (", ve2, "%)"), "PC1 vs PC2"),
  make_pair(pca_plate_df, "PC1", "PC3", paste0("PC1 (", ve1, "%)"), paste0("PC3 (", ve3, "%)"), "PC1 vs PC3"),
  make_pair(pca_plate_df, "PC2", "PC3", paste0("PC2 (", ve2, "%)"), paste0("PC3 (", ve3, "%)"), "PC2 vs PC3")
) %>%
  mutate(pair = factor(pair, levels = c("PC1 vs PC2", "PC1 vs PC3", "PC2 vs PC3")))

spg_colors <- c(
  "KIF1A"   = "#e08c00",
  "Control" = "grey"
)

p_pca_facet <- ggplot(pca_long, aes(x = x, y = y, color = spg, fill = spg)) +
  geom_point(size = 3.5, alpha = 0.85) +
  stat_ellipse(
    type = "norm",
    geom = "polygon",
    alpha = 0.12,        # light fill, so points stay visible
    linetype = "dashed",
    linewidth = 0.6
  ) +
  scale_color_manual(values = spg_colors) +
  scale_fill_manual(values = spg_colors) +
  facet_wrap(~ pair, scales = "free", nrow = 1) +
  labs(
    title = "PCA by Group",
    x = NULL,
    y = NULL,
    color = "Group",
    fill = "Group"
  ) +
  theme_bw(base_size = 16) +
  theme(
    plot.title = element_text(family = "mont", size = 28, face = "bold"),
    text = element_text(family = "mont"),
    strip.text = element_text(face = "bold", size = 14),
    strip.background = element_rect(fill = "grey90", color = NA)
  )

ggsave("pca_by_group_kif1a_facets.png", p_pca_facet, width = 14, height = 5, dpi = 300)
p_pca_facet
```

```{r}
library(vegan)
adonis2(expr_mat_scaled ~ factor(run_meta$run_no), 
        method = "euclidean", permutations = 999)
```

## Control only

Checking if the distribution of internal control is normal using Shapiro-Wilk method. 

```{r}
#Build transformation dataframe from olink_data_clean

transform_df_ctrl <- olink_data_clean %>%
  filter(group == "Control")  %>%
  filter(!is.na(QuantifiedValue), QuantifiedValue > 0) %>%
  group_by(Assay) %>%
  mutate(
    raw          = QuantifiedValue,
    log2_val     = log2(QuantifiedValue),
    log10_val    = log10(QuantifiedValue),
    quantile_val = orderNorm(QuantifiedValue)$x.t
  ) %>%
  ungroup()

transform_long_ctrl <- transform_df_ctrl %>%
  dplyr::select(SampleID, Assay, spg, raw, log2_val, log10_val, quantile_val) %>%
  pivot_longer(
    cols      = c(raw, log2_val, log10_val, quantile_val),
    names_to  = "transformation",
    values_to = "transformed_value"
  ) %>%
  mutate(
    transformation = factor(transformation,
                            levels = c("raw", "log2_val", "log10_val", "quantile_val"),
                            labels = c("Raw (pg/mL)", "log2", "log10", "Quantile (INT)"))
  )

#Shapiro-Wilk per protein × transformation

protein_list_clean <- unique(olink_data_clean$Assay)

shapiro_results_ctrl <- transform_long_ctrl %>%
  group_by(Assay, transformation) %>%
  summarise(
    n         = n(),
    shapiro_W = ifelse(n() >= 3 & n() <= 5000,
                       shapiro.test(transformed_value)$statistic, NA_real_),
    shapiro_p = ifelse(n() >= 3 & n() <= 5000,
                       shapiro.test(transformed_value)$p.value, NA_real_),
    .groups   = "drop"
  ) %>%
  mutate(
    normal = case_when(
      shapiro_p >= 0.05 ~ "Normal",
      shapiro_p < 0.05  ~ "Non-normal",
      TRUE              ~ "NA"
    )
  )

shapiro_summary_ctrl <- shapiro_results_ctrl %>%
  group_by(transformation) %>%
  summarise(
    n_proteins   = n(),
    n_normal     = sum(normal == "Normal", na.rm = TRUE),
    n_non_normal = sum(normal == "Non-normal", na.rm = TRUE),
    pct_normal   = round(100 * n_normal / n_proteins, 1),
    median_W     = round(median(shapiro_W, na.rm = TRUE), 4),
    .groups      = "drop"
  )


write.csv(shapiro_results_ctrl, "shapiro_wilk_ctrl_transformations_kif1a.csv", row.names = FALSE)
write.csv(shapiro_summary_ctrl, "shapiro_wilk_ctrl_summary_kif1a.csv", row.names = FALSE)
```
