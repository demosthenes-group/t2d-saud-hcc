# Analysis code — Hidden alcohol use and liver cancer in type 2 diabetes (PMSI/SNDS)

Analysis code reproducing every table and figure of the manuscript:

> **Hidden alcohol use and the burden of liver cancer in type 2 diabetes: a nationwide
> cohort study of 2·3 million adults.**
> Larbi M, Parlati L, Tzedakis S, Donfack S, Chavas J, Bouam S, Tsochatzis E,
> Rehm J, Audit E, Mallet V. Submitted to *The Lancet*.

The study uses the French national hospital discharge database (**PMSI**, part of the
**Système National des Données de Santé, SNDS**) to quantify the contribution of coded and
uncoded alcohol exposure to hepatocellular carcinoma (HCC) and HCC-free decompensated
cirrhosis among adults with type 2 diabetes.

---

## Data availability

**No patient-level data are included in this repository, and none can be shared.**

The individual-level data originate from the PMSI within the SNDS and are protected by law.
Researchers may request access from the Caisse Nationale de l'Assurance Maladie (CNAM) and
the Health Data Hub, subject to CNIL authorisation under the applicable reference methodology
(MR-004). This repository contains **analysis code only**.

The manuscript source is not included in this repository.

### External reference file

`stage_0.R` merges an ecological deprivation index (FDep) keyed by geographic code, expected
at `Doc/code_geo17_FDEP15.csv`. This is a public reference file (INSERM/IRDES) and is not
distributed here; see Rey G *et al.*, *BMC Public Health* 2009.

---

## Repository contents

| Path | Description |
|------|-------------|
| `run_all.R` | Master script — runs the full pipeline end to end. |
| `R/file_preparation.R` | Ingests the raw PMSI extract, tags stays against the code dictionary, aggregates to patient level, merges the death registry. |
| `R/stage_0.R` | Cohort construction, washout, covariate derivation, STROBE flow. |
| `R/stage_a.R` | Descriptive burden of HCC by driver; Table 1; cumulative incidence. |
| `R/stage_b.R` | Age structure of HCC; model-free age-mixture ceiling on hidden alcohol. |
| `R/stage_c.R` | Ascertainment of coded alcohol; PU class prior; design-based lower bound. |
| `R/stage_d.R` | Phenotype of the flagged group (gradient boosting + SHAP). |
| `R/stage_e.R` | Attributable fractions; cause-specific and Fine-Gray models; RERI. |
| `R/stage_f.R` | Prospective validation against subsequent alcohol coding; calibration. |
| `R/stage_g.R` | HCC versus HCC-free decompensated cirrhosis (two-trajectory analysis). |
| `results_json.R` | Accumulates results into a single `Outputs/results.json`. |
| `theme_lancet.R` | Shared ggplot2 theme for figures. |
| `references.bib` | Bibliography. |
| `the-lancet.csl` | Citation style (The Lancet). |

`results_json.R`, `theme_lancet.R` and `run_all.R` sit at the project root and are sourced
relative to it; the analysis stages live in `R/`.

---

## Reproducing the analysis

1. Obtain access to the PMSI/SNDS data through the regulated national procedure (see above)
   and place the raw extract where `R/file_preparation.R` expects it (`Sources/`).
2. Install [R](https://www.r-project.org/) (**4.6.0**). This project uses
   [`renv`](https://rstudio.github.io/renv/); from the project root, restore the exact
   package versions with:
```r
   renv::restore()
```
3. From the project root, run:
```r
   source("run_all.R")
```
   This runs `stage_0` through `stage_g` in order and regenerates all tables and figures.
   Stage G must run in the same session as Stage E, which it depends on.

### Environment

- R version: `4.6.0 (2026-04-24)`, aarch64-apple-darwin23.
- Exact package versions are pinned in `renv.lock`.
- Key packages: `data.table`, `survival` (cause-specific and Fine-Gray competing-risk models),
  `xgboost` (gradient boosting with SHAP), `splines`, `ggplot2`.

---

## Citation

If you use this code, please cite the article and this archived release:

> Larbi M, Parlati L, Tzedakis S, Donfack S, Chavas J, Bouam S, Tsochatzis E,
> Rehm J, Audit E, Mallet V. Hidden alcohol use and the burden of liver cancer in type 2
> diabetes: a nationwide cohort study of 2·3 million adults. Submitted to *The Lancet*.
>
> Code archive: Zenodo, DOI [to be added on release].

---

## License

Released under the MIT License — see [`LICENSE`](LICENSE).