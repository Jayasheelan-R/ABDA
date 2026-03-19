# ABDA

## Summary

This repository contains analysis scripts, fitted model objects, and diagnostics for the ABDA project. The analysis is implemented in R and stores model artifacts as RDS files in `models/` and diagnostic outputs in `diagnostics/` and `ppc/`.

## Repository structure

- `initial.R` - main script to run preprocessing / model workflows (entrypoint).
- `train_data.csv` - primary dataset used for model fitting.
- `models/` - saved model objects as `.rds` files (e.g., `m1.rds`, `m2.rds`, ...).
- `diagnostics/` - textual diagnostic outputs (e.g., `loo.txt`, `variance_decomp.txt`).
  - `conditional_effects/` - stored conditional effect plots or outputs.
  - `trace/` - traceplots or sampling diagnostics.
- `ppc/` - posterior predictive check artifacts.

## Prerequisites

- R (recommend R >= 4.0)
- Common R packages used in this project (install if missing):

- tidyverse (readr, dplyr, ggplot2)
- readr
- here
- posterior
- bayesplot
- loo
- brms or rstanarm (if models were fit with brms/rstanarm)

Install packages from R using, for example:

```r
install.packages(c("tidyverse","here","bayesplot","loo","posterior"))
# if you use brms:
if (!requireNamespace("brms", quietly = TRUE)) {
  install.packages("brms")
}
```

If models were fit with Stan via `rstan`/`cmdstanr` you may need to follow those packages' setup instructions (C++ toolchain / CmdStan installation).

## Quick start

From the repository root you can run the main script with:

```bash
Rscript initial.R
```

Or open an R session and source the script:

```r
source("initial.R")
```

## Loading saved models

Model objects are stored in `models/` as `.rds` files. Load them in R with `readRDS()`:

```r
m1 <- readRDS("models/m1.rds")
summary(m1)

# If it is a brmsfit object, you can examine conditional effects and posterior summaries:
# library(brms)
# pp_check(m1)
# conditional_effects(m1)
```

