# Bayesian Deconvolution — Fundamentals

*Compiled 18 Aug 2026 from five working notebooks (`rnaseq_deconvolution_bayes.qmd`, `rnaseq_deconvolution_brms.qmd`, `dirichlet_deconvolution_brms.qmd`, `semibind_deconv_r_pymc.qmd`, `semibind_deconvolution_brms.qmd`), archived in full under `../99_others/00_notebooks_archive/`. Everything in this series so far is **simulation-only** — no real bulk RNA-seq or real signature matrix has been run through this pipeline yet. That gap is tracked explicitly in `../07_swot_and_critical_appraisal/`.*

**Scope note:** the mixture/prior machinery used here (Dirichlet, EM, label switching, model selection) is general mixture-model theory. A standalone mixture-model theory note (finite mixtures, model selection, label switching, Dirichlet process) is planned but not yet published — it is not re-derived here, only applied.

---

## 1. What deconvolution is, as a mixture problem

Given a bulk sample whose signal is a blend of two (or more) underlying "pure" sources — cell types, conditions, taxa, whatever the unit of the domain is — deconvolution recovers each source's contribution from the mixed observation alone.

The general model is a convex combination on a probability simplex:

$$y_{n} \;=\; \sum_{k=1}^{K} \alpha_{nk}\,\theta_k \;+\; \text{noise}, \qquad \sum_k \alpha_{nk} = 1,\; \alpha_{nk} \ge 0$$

For the two-component case explored across every notebook so far ($K=2$, profile A and profile B, mixing proportion $\alpha_n$ = fraction of A in sample $n$):

$$y_{ng} \;=\; \alpha_n\,\theta^A_g + (1-\alpha_n)\,\theta^B_g \;+\; \text{noise}_{ng}$$

where $g$ indexes the feature (gene, protein, metabolite, taxon) and $\theta^A, \theta^B$ are reference profiles on the probability simplex ($\sum_g \theta_g = 1$). The unknown of interest is $\alpha_n \in (0,1)$, one value per sample.

This is structurally the same object as a polygenic score's weighted sum (see [`PolygenicScores/01_fundamentals/`](https://github.com/andrebolerbarros/PolygenicScores/blob/main/01_fundamentals/01_fundamentals.md)) in one sense — a linear combination of known building blocks — but the estimation target is inverted: PGS estimates fixed weights from data and applies them; deconvolution treats the "weights" ($\alpha$) as the per-sample unknown and the profiles as (mostly) fixed.

## 2. Why "relative-frequency" framing makes this data-type-agnostic

`rnaseq_deconvolution_brms.qmd` makes the framing explicit: once counts/intensities are converted to relative frequencies (feature value / sample total), the *same* linear-mixture model applies regardless of what produced the numbers:

| Data type | Raw signal | Normalisation | Reference profile |
|---|---|---|---|
| RNA-seq | Read counts | `counts / sum(counts)` | DESeq2 group means |
| Proteomics | LFQ/iBAQ intensities | `intensity / sum(intensity)` | Group mean intensities |
| Metabolomics | Peak areas | `area / sum(area)` | Group mean areas |
| Microbiome | OTU/ASV counts | `counts / sum(counts)` | Mean relative abundances |

The practical upside is real: one Stan/brms model serves four assay types. The practical cost, not yet paid down in this series, is that **each data type has a different natural noise model** — Poisson/NB for counts, log-normal for intensities, compositional (Dirichlet) for anything that sums to 1 by construction — and a single Gaussian likelihood on relative frequencies (used in `rnaseq_deconvolution_brms.qmd` and both semi-blind notebooks) is a simplification common to all four, not a correct model for any of them. See `../03_model_families_and_computation/` for what each notebook actually assumes and where that assumption is weakest.

## 3. Two estimation regimes explored so far

- **Full deconvolution (both profiles known).** `rnaseq_deconvolution_bayes.qmd`, `rnaseq_deconvolution_brms.qmd`, `dirichlet_deconvolution_brms.qmd` — $\theta^A$ and $\theta^B$ are treated as fixed, estimated in advance (here, from a DESeq2 simulation standing in for a real signature matrix). Only $\alpha_n$ is estimated.
- **Semi-blind deconvolution (one profile unknown).** `semibind_deconv_r_pymc.qmd`, `semibind_deconvolution_brms.qmd` — $\theta^A$ is known, $\theta^B$ is *also* estimated jointly with $\alpha_n$. This is the harder, more realistic problem: real applications rarely have a clean reference for every component in the mixture.

The frequentist baseline used throughout is Non-Negative Least Squares (NNLS):

$$\hat{c} = \arg\min_{c \ge 0} \lVert y - Rc \rVert_2^2, \qquad R = [\theta^A \; \theta^B], \qquad \hat\alpha = \frac{\hat{c}_A}{\hat{c}_A + \hat{c}_B}$$

NNLS gives a fast point estimate with **no uncertainty quantification** — it is the comparator every notebook benchmarks the Bayesian fit against (RMSE, MAE, bias; see `../04_evaluation_and_diagnostics/`), not a competing production method.

## 4. What the Bayesian framing actually buys you here

Concretely, across the five notebooks:

- **A posterior distribution over $\alpha_n$**, not a point estimate — 95% and 50% credible intervals per sample, plotted against ground truth in every recovery figure.
- **Empirical coverage as a model-checking tool** — the fraction of samples whose true $\alpha$ falls inside its 95% CrI should be ≈95%; every notebook computes this and it is the single most useful sanity check in the series (see `../04_evaluation_and_diagnostics/` §3).
- **A natural way to enforce constraints** — Beta priors on $\alpha \in (0,1)$, Dirichlet priors on a K-simplex, logit-scale regression with `inv_logit()` — that a least-squares fit has to bolt on post-hoc (NNLS's non-negativity constraint, followed by manual normalisation to get a proportion).
- **A route to joint estimation** (semi-blind case) that NNLS has no natural analogue for — jointly inferring $\alpha_n$ and an unknown profile $\theta^B$ in one coherent model rather than an iterative two-step heuristic.

What it does **not** yet buy you, honestly: none of this has been checked against real data, a real signature matrix, or a published deconvolution benchmark. The Bayesian machinery is real and correctly implemented in the notebooks; the *validation* that would tell you whether it's worth the added complexity over NNLS on your actual data has not been done.

---

## Sources

Stan reference manual — https://mc-stan.org/docs/reference-manual/ · brms nonlinear-model vignette — https://paulbuerkner.com/brms/articles/brms_nonlinear.html · PyMC documentation — https://www.pymc.io/ · DESeq2 — Love, Huber & Anders 2014, *Genome Biol* — https://genomebiology.biomedcentral.com/articles/10.1186/s13059-014-0550-8

**Verification note:** this file summarises internal working notebooks, not a literature review. No external deconvolution-method papers (MuSiC, BayesPrism, SCDC, CIBERSORTx) have been read for this series yet — they are named for context in `../06_extensions_and_cross_domain_applications/` but not verified against. Do not cite claims about *how those tools work* from this series.
