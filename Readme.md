# Analysis code — Alcohol use disorder and hepatocellular carcinoma in type 2 diabetes (PMSI/SNDS)

Analysis code reproducing every table and figure of the manuscript:

> **Coded and hidden subclinical alcohol use disorder and the burden of
> hepatocellular carcinoma in type 2 diabetes: a nationwide cohort study reframed
> in the steatotic-liver-disease (MASLD/MetALD/ALD) framework.**
> Larbi M, Parlati L, Tzedakis S, Donfack S, Chavas J, Bouam S, Tsochatzis E,
> Rehm J, Audit E, Mallet V. Submitted to *The Lancet*.

The study uses the French national hospital discharge database (**PMSI**, part of the
**Système National des Données de Santé, SNDS**) to quantify the contribution of coded and
hidden severe alcohol use disorder (sAUD) to hepatocellular carcinoma (HCC) and HCC-free
decompensated cirrhosis among patients with type 2 diabetes.

---

## Data availability

**No patient-level data are included in this repository, and none can be shared.**
The individual-level data originate from the PMSI within the SNDS and are protected by law.
Researchers may request access from the Caisse Nationale de l'Assurance Maladie (CNAM) and
the Health Data Hub, subject to CNIL authorisation under the applicable reference methodology
(MR-004). This repository contains **analysis code only**.

---

## Repository contents

| Path | Description |
|------|-------------|
| `run_all.R` | Master script — runs the full pipeline end to end. |
| `R/file_preparation.R` | Ingests the raw source extract and writes the pre-processed analysis dataset (`.csv`). |
| `R/stage_0.R` | Cohort construction. |
| `R/stage_a.R` … `R/stage_g.R` | Sequential analysis stages (*[complete one-line description per stage]*): hidden-sAUD detection model, competing-risk models, additive interaction (RERI), attributable fractions, etc. |
| `results_json.R` | Exports numerical results consumed by the manuscript. |
| `theme_lancet.R` | Shared ggplot2 theme for figures. |
| `ms_T2D_sAUD_LancetGH.Rmd` | Manuscript source (R Markdown). |
| `references.bib` | Bibliography. |
| `the-lancet.csl` | Citation style (The Lancet). |

---

## Reproducing the analysis

1. Obtain access to the PMSI/SNDS data through the regulated national procedure (see above)
   and place the raw extract where `R/file_preparation.R` expects it (set the path variable at
   the top of the script).
2. Install [R](https://www.r-project.org/) (**version 4.6.0**). This project uses
   [`renv`](https://rstudio.github.io/renv/); from the project root, restore the exact
   package versions with:

   ```r
   renv::restore()
   ```
3. From the project root, run:

   ```r
   source("run_all.R")
   ```

   This runs data preparation, then `stage_0` through `stage_g` in order, and regenerates all
   tables and figures.
4. To rebuild the manuscript, knit `ms_T2D_sAUD_LancetGH.Rmd`.

### Environment

- R version: `4.6.0 (2026-04-24)`, aarch64-apple-darwin23.
- Exact package versions are pinned in `renv.lock` (restore with `renv::restore()`).
- Key analysis packages: `data.table`, `dplyr`, `tidyr`, `survival` (competing risks /
  cause-specific and Fine-Gray models), `xgboost` (gradient boosting with SHAP), `ggplot2`
  and `gt` (figures and tables).

---

## Citation

If you use this code, please cite the article and this archived release:

> *Larbi M, Parlati L, Tzedakis S, Donfack S, Chavas J, Bouam S, Tsochatzis E,
> Rehm J, Audit E, Mallet V. Coded and hidden subclinical alcohol use disorder and the
> burden of hepatocellular carcinoma in type 2 diabetes: a nationwide cohort study reframed
> in the steatotic-liver-disease (MASLD/MetALD/ALD) framework. Submitted to The Lancet.*
> Code archive: DOI [Zenodo DOI to be added on release].

---

## License

Released under the MIT License — see [`LICENSE`](LICENSE).