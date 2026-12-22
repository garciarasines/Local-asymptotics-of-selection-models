# Local asymptotics of selection models: replication code

R code to reproduce all numerical results in

> D. García Rasines and G. A. Young, *Local asymptotics of selection models with application in Bayesian selective inference*, Journal of the Royal Statistical Society: Series B.

## Requirements

Base R only (the `stats`, `graphics` and `grDevices` packages, which are loaded by default). No add-on packages are needed. The results in the paper were produced with R [version].

## Files

| Script | Output | Result in the paper |
|---|---|---|
| `Figure1.R` | `Figure1.pdf` | Figure 1: selective p-values in the exponential example (Section 2.2) |
| `Figure2.R` | `Figure2.pdf` | Figure 2: exact and Gaussian log selection-probability ratios for four selection mechanisms (Section 3.4) |
| `Figure3.R` | `Figure3.pdf` | Figure 3: asymptotic selection function and log selection-probability ratios in the inference-on-winners example (Section 3.5) |
| `Figure4.R` | `Figure4.pdf`, `Gaussian_pvals_100k.csv` | Figure 4: selective p-values in the inference-on-winners example (Section 3.5) |
| `Figure5.R` | `Figure5.pdf` | Figure 5: selective posterior densities in the exponential example (Section 4.2) |
| `Figure6.R` | `Figure6.pdf` | Figure 6: distribution of the posterior CDF at the true parameter (Section 4.3) |
| `Supplement.R` | `Supplement_figure.pdf`, `Supplement_table.csv` | Figure S1 and Table S1 (Supplementary Material, Section G). The script also prints the rows of Table S1 in LaTeX and the interval limits and probabilities quoted in Section G |

## Usage

Each script is self-contained and writes its output to the working directory, for example

```
Rscript Figure1.R
```

## Reproducibility

Random seeds are fixed: `set.seed(123)` in `Figure1.R`, `Figure3.R` and `Figure6.R`, `set.seed(b)` for replication `b` in `Figure4.R`, and `set.seed(1123)` in `Supplement.R`. `Figure2.R` and `Figure5.R` use numerical integration only and involve no random numbers.

## Running time

`Figure1.R`, `Figure4.R`, `Figure6.R` and `Supplement.R` run large simulations (up to 100,000 replications per setting, or 10,000 datasets for each of the settings in `Supplement.R`) and can take a long time. The other scripts finish quickly.
