# Archived working notebooks

The five Quarto notebooks this library was compiled from. All data are **simulated** inside the notebooks (seeded with `set.seed(42)` / `seed = 42`), so no external data are needed.

| Notebook | Model |
|---|---|
| `rnaseq_deconvolution_bayes.qmd` | Negative-binomial deconvolution in Stan (via `rstan`) |
| `rnaseq_deconvolution_brms.qmd` | Gaussian deconvolution in `brms` |
| `dirichlet_deconvolution_brms.qmd` | Dirichlet-multinomial deconvolution in `brms` |
| `semibind_deconvolution_brms.qmd` | Semi-blind model in `brms` |
| `semibind_deconv_r_pymc.qmd` | Semi-blind model in PyMC, called from R via `reticulate` |

## Requirements

Package versions are not pinned (the notebooks were not saved with session information); they were written in August 2026 against then-current releases.

- **R:** `tidyverse` components (`dplyr`, `tidyr`, `tibble`, `ggplot2`), `patchwork`, `brms`, `rstan` (needs a working C++ toolchain), `posterior`, `bayesplot`, `nnls`, `DESeq2` (Bioconductor), `reticulate`
- **Python** (only for `semibind_deconv_r_pymc.qmd`): `pymc`, `arviz`, `numpy`, `pandas`, `matplotlib`

`semibind_deconv_r_pymc.qmd` selects its interpreter with `use_condaenv("pymc_env")` and a `use_python("/usr/bin/python3")` fallback; edit these lines to point at your own Python environment.
