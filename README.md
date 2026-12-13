<!-- SPDX-License-Identifier: CC-BY-4.0 -->
# WeakComparability

R code for trend analysis of recurrent gap times under the weak comparability constraint:

Liu P., Huang Y., Chan K.C.G., Chen Y.Q. (2023). *Semiparametric Trend Analysis for Stratified Recurrent Gap Times Under Weak Comparability Constraint.* Statistics in Biosciences 15(2): 455-474. DOI: [10.1007/s12561-023-09376-8](https://doi.org/10.1007/s12561-023-09376-8)

Archived software release: [10.5281/zenodo.25166062](https://doi.org/10.5281/zenodo.25166062) (Zenodo, v1.0.0).

## What it does

For recurrent events (for example repeated hospital admissions), the gap times between events are analysed with an accelerated failure time model. The code estimates the time-trend coefficient with two rank-based estimators:

- the **weak comparability** estimator proposed in the paper (called `M` in the code), and
- the **strong comparability** estimator of Wang and Chen (2000) (called `2000` in the code).

`R/main.R` runs the simulation study of Section 3 of the paper (30 subjects, censoring time 9, trend measure Z = j, true trend 0) and reports bias, standard deviation, bootstrap standard error and 95% coverage for both estimators.

## Quick start

Requires R (tested with 4.5.3) and nothing else: only base R is used, so there are no packages to install and no paid software.

```bash
git clone https://github.com/StatisticsMeetMachineLearning/WeakComparability.git
cd WeakComparability
make demo
```

`make demo` takes about 10 seconds. It runs 10 simulated data sets with 10 bootstrap resamples each (fixed seed 2026), prints a summary table, writes `results/summary.csv` and checks the output. Without `make`, run `Rscript R/main.R 10 10 2026`.

## Reproduce the paper's simulation

```bash
make reproduce
```

This runs 500 simulated data sets with 200 bootstrap resamples each, as in the paper, and takes a few hours. The arguments are `Rscript R/main.R [rep] [BOOT] [seed]`.

## Repository layout

| File | Content |
|---|---|
| `R/main.R` | simulation, estimation, bootstrap and summary |
| `R/2000zeroinitial.R` | strong comparability estimating equation (initial value) |
| `R/2000Miterative.R` | strong comparability objective function, iterative estimator |
| `R/ImproveMiterative.R` | weak comparability objective function, iterative estimator |
| `R/2000MiterativeBootstrap.R` | strong comparability, bootstrap version |
| `R/ImproveMiterativeBootstrap.R` | weak comparability, bootstrap version |
| `tests/check_demo.R` | sanity check used by `make demo` and by the continuous integration |

## Data

Only simulated data are used. The real-data example in the paper (HPTN 052 trial data) is not included and cannot be shared here.

## Changes from the original deposit

The code in `R/` is the code deposited with the paper, with these changes only: file paths no longer point to `C:/`; `rep`, `BOOT` and the random seed are command-line arguments; a fixed seed makes runs reproducible; a summary table is printed and saved; one file was renamed so that its name matches the way it is loaded (`ImproveMiterativeBootstrap.R`); and the file headers now carry the licence.

## Licence and citation

Code: Apache-2.0 (see `LICENSE`). Documentation: CC BY 4.0. Please cite the paper above (see `CITATION.cff`).
