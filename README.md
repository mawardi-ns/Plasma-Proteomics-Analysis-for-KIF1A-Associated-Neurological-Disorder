# NfL method comparison in EDTA plasma: Olink vs Simoa

Comparison of plasma neurofilament light (NfL) measured with Olink Target 48
Neurodegeneration (NEFL) and Simoa in EDTA-tube samples (KIF1A patients and
EDTA controls), using Pearson correlation and Passing-Bablok regression.

## Contents

- `edta_passing_bablok.Rmd` – analysis notebook
- `figures/` – plots written when the notebook is knitted

## Data availability

Participant-level data are not shared in this repository. The rendered
results are in `edta_passing_bablok.html`. To run the notebook on your own
data, place a CSV at `data/nfl_edta_public.csv` with the columns `spg`
(group), `mean_conc` (Simoa NfL, pg/mL) and `NEFL` (Olink NEFL, pg/mL), then:

```r
install.packages(c("tidyverse", "ggpubr", "mcr", "showtext", "rmarkdown"))
rmarkdown::render("edta_passing_bablok.Rmd", output_format = "github_document")
```
