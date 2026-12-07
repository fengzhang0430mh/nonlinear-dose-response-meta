# Nonlinear dose-response meta-analysis of predictive biomarkers with aggregated data

Code for the paper

> Zhang F, Wu WY-H, Lee JJ. *Nonlinear Dose-Response Meta-Analysis of Predictive Biomarkers with Aggregated Data.*

The paper proposes two likelihood-based estimators for a four-parameter log-logistic biomarker-response curve
when studies report outcomes only for biomarker intervals defined by study-specific cutoffs:

* **RDSO** (Recursive Dual Step Optimizer) for continuous outcomes, and
* **USO** (Uni-Step Optimizer) for binary outcomes,

both compared with the standard grouped-data approach (**GLTE**).

## Repository layout

```
simulations/                 Simulation studies (Section 4; Tables 2-5; Supplementary Tables S1-S4)
  continuous/
    A1_A9/                   Main continuous scenarios A.1-A.9 (RDSO and GLTE)
    A10_A11/                 Misspecified biomarker distribution, Beta(2,2) and Beta(2,3)
    A12/                     Misspecified dose-response model (five-parameter log-logistic)
    M_sensitivity_A2/        Number of Monte Carlo draws M (reference scenario A.2)
  binary/
    B1_B7/                   Main binary scenarios B.1-B.7 (USO in src/, GLTE in GLTE/)
    B8_B9/                   Binary scenarios B.8-B.9 (USO and GLTE)
    B10_B11/                 Misspecified biomarker distribution
    B12/                     Misspecified dose-response model
    M_sensitivity_B2/        Number of Monte Carlo draws M (reference scenario B.2)
case_studies/                Real-data applications (Section 5; Figures 4 and 5; Supplementary Table S5)
  data/
    NSCLC_feed.csv           Case study 1: difference in RMST by PD-L1 group, six NSCLC trials
    binary_feed_literature.csv  Case study 2: responders / patients by PD-L1 interval, with the derivation of each count
  R/
    Functions_TSIA_2.R       RDSO functions used for case study 1
    nsclc_tsia_band.R        Case study 1: RDSO fit, delta-method 95% band, Figure 4
    binary_orr_literature.R  Case study 2: USO fits for the main analysis (C) and sensitivity analyses (A, B, D, E)
  python/                    Independent re-implementation used to produce and check the published figures
  results/                   Figures 4 and 5 and the intermediate results they are drawn from
```

Each simulation folder has its own `README.md` listing its files.

## Requirements

**R** (the simulations were run with R 4.4.1): `dplyr`, `tidyr`, `stringr`, `readr`, `reshape2`, `ggplot2` (>= 3.4),
`matrixStats`, `pbmcapply`, `parallel`, `optparse`, `poisbinom`, `drc`, `MASS`.

```r
install.packages(c("dplyr", "tidyr", "stringr", "readr", "reshape2", "ggplot2", "matrixStats",
                   "pbmcapply", "optparse", "poisbinom", "drc", "MASS"))
```

**Python** (only for `case_studies/python`): see `requirements.txt` (`pip install -r requirements.txt`).

## Running the simulations

The simulations were run on an LSF cluster as job arrays (1,000 replicates per scenario, 40 cores per task).
For a scenario folder, for example `simulations/binary/B1_B7`:

1. Set `PROJECT_ROOT` in `config/simulation_config.sh` to the absolute path of that folder.
2. Submit all scenarios: `bash jobs/submit_all_scenarios.sh` (each array task calls `src/main.R`).
3. Summarize: `PROJECT_ROOT=/path/to/B1_B7 Rscript summary_processor3.R`.

All R scripts locate their files through the environment variable `PROJECT_ROOT`; if it is not set they use the
current working directory, so a single replicate block can also be run locally from inside the scenario folder, e.g.

```bash
cd simulations/binary/B1_B7
Rscript src/main.R --sim 1 --trial_start 1 --trial_end 10 --output_dir simulation_output/test
```

The continuous scenarios A.1-A.9 are run with a single script (`A1_A9/RDSO_simulation_A1_A9.R`) from inside its folder;
`GLTE_est_and_performance.R` and `RDSO_Performance.R` compute the performance measures.
Queue names, wall times and core counts in `config/simulation_config.sh` are those of our cluster and may need to be changed.

## Running the case studies

Run from the repository root.

```bash
# Case study 1 (Section 5.1, Figure 4): NSCLC, difference in RMST
Rscript case_studies/R/nsclc_tsia_band.R

# Case study 2 (Section 5.2, Figure 5): NSCLC, objective response rate, anti-PD-(L)1 monotherapy
Rscript case_studies/R/binary_orr_literature.R
```

The expected numerical results are listed at the top of each R script.

The published Figures 4 and 5, the profile-likelihood confidence band and confidence intervals of case study 2, and all
numbers reported in Section 5 were computed with the Python code in `case_studies/python`, which reproduces R's random
number generator (`set.seed`, `runif`, `rnorm`, `rbeta`) exactly and therefore uses the same Monte Carlo draws as the R code:

```bash
cd case_studies/python
python nsclc_fit.py && python nsclc_step2.py && python fig4.py        # Figure 4
python fit_lit.py && python band_lit.py C_all_main && python fig_lit.py  # Figure 5 (band_lit.py takes several minutes)
```

Outputs are written to `case_studies/results/`.

## Data

* `NSCLC_feed.csv` contains the estimated difference in restricted mean survival time (and its standard error) between
  treatment arms within PD-L1 groups for six NSCLC trials. It was derived from the reconstructed individual patient data of
  Arfè et al. (JCO Precision Oncology, 2020) with the code of that paper.
* `binary_feed_literature.csv` contains the number of responders and patients by PD-L1 interval in the treatment arm of ten
  studies of anti-PD-(L)1 monotherapy (main analysis) and two studies used only in sensitivity analyses.
  The column `derivation` documents how each count was obtained from the publication; the same information is given in
  Supplementary Table S5. The column `role` defines the study sets: `core`, `new` and `new_rw` form the main analysis;
  `sens_ricciuti` and `sens_china` are used only in sensitivity analyses D and E.

## Notes

* The binary-outcome simulation code evaluates the interval likelihood with the Poisson binomial distribution
  (`poisbinom::dpoisbinom`). The case-study code uses the equivalent binomial form with the interval-averaged response
  probability (Section 3.2.2), which is numerically more stable for poorly fitting parameter values.
* Relative to the versions run on the cluster, only file paths were changed (hard-coded home-directory paths replaced by
  `PROJECT_ROOT`) and one file was renamed (`GLTE_est and performance.R` to `GLTE_est_and_performance.R`).

## Authors

Feng Zhang, Wayne Yi-Hung Wu, and J. Jack Lee, Department of Biostatistics, The University of Texas MD Anderson Cancer Center.
