# Bayesian Deconvolution — Evaluation & Diagnostics

*Compiled 18 Aug 2026. This is the most consistent chapter in the series — every notebook implements essentially the same evaluation battery, which is a genuine strength worth preserving as the project moves toward real data.*

---

## 1. Convergence diagnostics (before trusting any result)

Applied identically across the NB-Stan, brms, and PyMC models:

- **$\hat{R}$ (R-hat)** — threshold $< 1.01$ used consistently. Computed per-parameter (`alpha`, `theta_B`) and reported as a range across all parameters, not just a worst-case or average.
- **Effective sample size (ESS)** — bulk and tail ESS reported separately in the brms/PyMC notebooks; threshold implicitly $>400$ per parameter (stated in `rnaseq_deconvolution_bayes.qmd`).
- **Divergent transitions and max-treedepth hits** — checked explicitly in the Stan notebook (`rstan::get_divergent_iterations()`, `get_max_treedepth_iterations()`); target zero divergences. `adapt_delta = 0.9`, `max_treedepth = 12` are set above Stan defaults as a precaution.
- **Trace plots** for a representative spread of parameters (low/mid/high true α) — used as a visual check, not just the numeric summaries.

None of these are deconvolution-specific — they're standard MCMC hygiene — but the discipline of checking all four every time, in every notebook, is worth keeping as a hard requirement once real data enters the pipeline, not just a simulation habit.

## 2. Posterior predictive checks (PPC)

Every notebook overlays the observed distribution against posterior-predictive replicates (`bayesplot::ppc_dens_overlay()` in Stan/brms notebooks, `az.plot_ppc()` in the PyMC notebook), typically 50–100 draws. This checks whether the chosen likelihood (NB, Gaussian, Gaussian-with-Dirichlet-noise) actually reproduces the shape of the data it's meant to explain — a distinct question from whether $\alpha$ recovery is accurate. A model can recover $\alpha$ well on simulated data (because the simulator matches the fitted likelihood by construction) while still failing PPC on real data with a different noise structure. **This is the diagnostic most likely to fail first once real data is used**, precisely because every notebook's simulator and fitted likelihood are drawn from the same family — the current PPCs are not a stress test, they're closer to a self-consistency check.

## 3. Recovery metrics

The standard set, computed identically across notebooks:

$$\text{RMSE} = \sqrt{\frac{1}{N}\sum_n(\hat\alpha_n - \alpha_n)^2}, \qquad \text{MAE} = \frac{1}{N}\sum_n|\hat\alpha_n - \alpha_n|, \qquad \text{Bias} = \frac{1}{N}\sum_n(\hat\alpha_n - \alpha_n)$$

Reported side by side for the Bayesian posterior mean vs. NNLS, in a single table per notebook. This is the right comparator (a real baseline, not a strawman) and the right set of metrics (bias separated from RMSE/MAE catches systematic over/under-estimation that a single aggregate number would hide).

## 4. Credible-interval coverage — the most informative single check in the series

$$\text{Coverage}_{95} = \frac{1}{N}\sum_n \mathbb{1}\!\left[\alpha_n \in [\hat\alpha_n^{2.5\%}, \hat\alpha_n^{97.5\%}]\right]$$

A well-calibrated 95% CrI should contain the truth in ≈95% of samples. This is computed in every full-deconvolution notebook and is the sharpest available signal on whether the *uncertainty*, not just the point estimate, is trustworthy — under-coverage means overconfident posteriors (often from model misspecification, e.g. the fixed-dispersion / fixed-reference simplifications flagged in `../02_reference_profiles_and_signature_matrices/` §4), over-coverage means unnecessarily conservative ones.

**Gap worth naming directly:** coverage is checked for $\alpha$ in the full-deconvolution notebooks, but **not computed for $\theta^B$** in either semi-blind notebook, even though both report credible intervals on $\theta^B$ in their recovery plots. An interval that's never checked for calibration is decoration until it's checked — this should be the first thing added before the semi-blind models are trusted for anything.

## 5. Residual structure by true α

Every recovery analysis plots (estimated − true) as a function of the true mixing proportion, faceted by method. The consistent finding across notebooks: **error is not uniform across the [0,1] range** — extremes (α near 0 or 1) show different error/uncertainty behaviour than the middle, attributed in the notebooks to regression-to-the-mean effects and reduced profile contrast. This is checked but not yet formally characterised (no notebook fits a model of error-vs-α or tests whether it's a real boundary effect vs. an artefact of the specific priors used). Before trusting a real-data estimate near the extremes of the mixing range, re-run this check on the actual data rather than assuming the simulation-derived pattern transfers.

## 6. What's missing from the evaluation battery

Stated plainly, because a battery that looks complete can create false confidence:

- **No cross-validation or held-out gene/feature check** — all evaluation is in-sample against the same features used to fit the model. Whether the deconvolution generalises to features not used in fitting (relevant if the 200-feature subsetting in `../02_reference_profiles_and_signature_matrices/` §2 is ever revisited) is untested.
- **No sensitivity analysis on priors** — Beta(1.5,1.5) vs. a flatter or tighter prior is never compared; the notebooks assert weak informativeness rather than demonstrating it via a prior-sensitivity sweep.
- **No comparison against a published/dedicated deconvolution tool** on the same simulated data (MuSiC, BayesPrism, SCDC, CIBERSORTx) — NNLS is a reasonable minimal baseline but not a ceiling; without a comparison to a purpose-built tool, "the Bayesian model beats NNLS" doesn't establish it's competitive with the state of the art.

---

## Sources

`bayesplot` — https://mc-stan.org/bayesplot/ · ArviZ (`az.plot_ppc`, `az.summary`) — https://python.arviz.org/ · Stan diagnostics guidance ($\hat{R}$, ESS, divergences) — https://mc-stan.org/misc/warnings.html
