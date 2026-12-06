# Bayesian Deconvolution — Identifiability, Priors & Limitations

*Compiled 18 Aug 2026. This chapter consolidates every "Notes and Extensions" / limitations section scattered across the five notebooks into one place, in the spirit of the equivalent consolidation in [`PolygenicScores/07_swot_and_critical_appraisal/`](https://github.com/andrebolerbarros/PolygenicScores/blob/main/07_swot_and_critical_appraisal/07_swot_and_critical_appraisal.md) §5.*

---

## 1. What silently assumed "known" actually means

Every full-deconvolution notebook assumes $\theta^A$, $\theta^B$ are fixed and known. This is stated as a limitation in each notebook individually, but its consequences deserve to be spelled out together:

- Posterior credible intervals on $\alpha$ reflect only the sampling noise in the *mixed* sample, not any uncertainty in the reference profiles themselves. On real data, where references come from a finite (often small) set of purified or single-cell reference samples, this means **reported uncertainty on α is a lower bound, not an honest interval**.
- No notebook propagates reference uncertainty forward, even though the fix (place priors on $\theta^A$, $\theta^B$ informed by their own estimation data, propagate jointly) is conceptually straightforward within the same Stan/PyMC framework already in use — see `../02_reference_profiles_and_signature_matrices/` §4.
- The gap matters more as the reference gets less well-powered. The DESeq2 simulation here uses 6 replicates per condition, which is already generous relative to many real single-cell reference panels for rare cell types.

## 2. Semi-blind identifiability is a genuinely harder problem

Estimating $\alpha_n$ and $\theta^B$ jointly (`../03_model_families_and_computation/` §4) is not just "one more parameter" — it changes the identification structure:

- With $\theta^A$ known and $\theta^B$ free, the model can in principle trade off a smaller/larger implied $\alpha$ against a compensating shift in $\theta^B$ that produces a similar mixture mean. The priors (`Normal(0, 0.5)` lower-bounded on `thetaB` in brms; `Dirichlet(1,...,1)` in PyMC) are doing real identifying work here, not just regularising — remove or loosen them and identifiability likely degrades, but this has not been tested with a prior-sensitivity sweep.
- Neither semi-blind notebook checks $\theta^B$ credible-interval coverage (flagged in `../04_evaluation_and_diagnostics/` §4) — so the current evidence that $\theta^B$ is being recovered *correctly*, rather than just plausibly, is weaker than the α-recovery evidence.
- The brms bilinear formulation's unnormalised-then-rescaled $\theta^B$ (`../03_model_families_and_computation/` §4) is a second, distinct identifiability wrinkle on top of the general semi-blind problem — worth not conflating the two when debugging a poor semi-blind fit.

## 3. Boundary behaviour near α → 0 or α → 1

Flagged as an observed pattern (elevated or altered uncertainty near the extremes of the mixing range) in `../04_evaluation_and_diagnostics/` §5, but never mechanistically explained in any notebook. Two plausible, untested explanations:

- **Genuine reduced identifiability** — near α=0 or 1, the mixed sample looks almost identical to a pure profile, so the *other* profile's contribution is estimated from a small residual signal, which is intrinsically noisier.
- **Prior artefact** — the Beta(1.5,1.5) / Normal(0,2)-on-logit priors both put some mass pulling away from the boundary, which could itself distort estimates specifically near the boundary rather than reflecting a property of the data.

Distinguishing these requires a targeted simulation (vary the prior strength at fixed true α near 0/1 and see if the pattern changes) that has not been run. Treat any real-data result near the extremes of a mixing/proportion estimate from this pipeline with proportionally more scepticism until that's done.

## 4. Prior choices are inconsistent across notebooks, not yet unified

A concrete list, because "the priors are weakly informative" is asserted repeatedly but the actual choices differ notebook to notebook without a stated reason:

| Notebook | α-related prior | Residual/noise prior |
|---|---|---|
| `rnaseq_deconvolution_bayes.qmd` (Stan, NB) | Beta(1.5, 1.5) | N/A (dispersion fixed) |
| `rnaseq_deconvolution_brms.qmd` (brms, Gaussian) | Normal(0,2) on logit(α) | Normal(0, 5×10⁻³) on σ |
| `dirichlet_deconvolution_brms.qmd` (brms, Gaussian) | Normal(0,2) on logit(α) | Exponential(100) on σ |
| `semibind_deconvolution_brms.qmd` (brms, Gaussian) | Normal(0,2) on logit(α) | Exponential(100) on σ |
| `semibind_deconv_r_pymc.qmd` (PyMC, Gaussian) | Beta(2,2) on α | HalfNormal(0.01) on σ |

None of these were derived from a real noise model; each was picked to look reasonable against that notebook's own simulated data scale. Before any real-data run, this needs a principled pass: derive the noise-prior scale from an actual estimate of measurement noise (technical replicate variance, or a Poisson/NB-implied variance at the relevant count depth), rather than carrying forward a number tuned to one simulation's arbitrary scale.

## 5. No hierarchical structure anywhere in the series

Every model treats samples as fully independent (`la ~ 0 + sample_id`, no pooling). Flagged as a future extension in every RNA-seq notebook's "Notes and Extensions" but not implemented anywhere. This matters if real data ever has natural grouping (same patient across timepoints, same batch, technical replicates of the same true α) — partial pooling would both improve estimates and provide a natural test of whether the model's implied noise is consistent with observed between-replicate variance. See `../06_extensions_and_cross_domain_applications/` §2 for the concrete brms syntax already sketched (`la ~ 1 + (1 | patient_id)`).

---

## Sources

None external — this chapter is a synthesis of limitations self-identified across the five archived notebooks, cross-checked against standard Bayesian identifiability concepts (weakly informative priors, boundary effects in constrained parameters). No published deconvolution-identifiability literature has been reviewed for this series.
