# Bayesian Deconvolution — Model Families & Computation

*Compiled 18 Aug 2026. Four distinct model implementations exist across the five archived notebooks; this chapter catalogues them side by side rather than repeating each notebook's code inline (full code: `../99_others/00_notebooks_archive/`).*

---

## 1. Model comparison table

| Model | Notebook | Likelihood | Tool | Estimates | Identifiability aid |
|---|---|---|---|---|---|
| NB mixture (counts) | `rnaseq_deconvolution_bayes.qmd` | Negative Binomial, fixed gene-wise dispersion $\phi_g$ | Stan (`rstan`, hand-written) | $\alpha_n$ only | Beta(1.5, 1.5) prior |
| Gaussian mixture (relative freq.) | `rnaseq_deconvolution_brms.qmd` | Gaussian on $[0,1]$-scale relative frequencies | brms (nonlinear formula) | $\alpha_n$ only | Normal(0,2) on logit(α) |
| Gaussian mixture (Dirichlet-simulated) | `dirichlet_deconvolution_brms.qmd` | Gaussian, same structure, data simulated from a Dirichlet | brms | $\alpha_n$ only | Normal(0,2) on logit(α) |
| Semi-blind bilinear | `semibind_deconvolution_brms.qmd` | Gaussian | brms (two nonlinear parameter classes) | $\alpha_n$ **and** $\theta^B$ (unnormalised) | Normal(0,2) on logit(α); Normal(0,0.5) lower-bounded on θ_B |
| Semi-blind, proper simplex prior | `semibind_deconv_r_pymc.qmd` | Gaussian | PyMC (via `reticulate`), R↔Python | $\alpha_n$ **and** $\theta^B$ (Dirichlet-constrained) | Beta(2,2) on α; Dirichlet(1,...,1) on θ_B |

The throughline: every model reduces to the same mixture mean $\mu_n = \alpha_n \theta^A + (1-\alpha_n)\theta^B$ (or its bilinear rearrangement); what differs is the likelihood wrapped around it and how the constraint $\alpha \in (0,1)$ / $\theta_B$-on-simplex is enforced.

## 2. NB mixture in raw Stan (count-native)

The only model in the series that works directly on **counts**, not relative frequencies:

$$y_{ng} \sim \text{NB}(\mu_{ng}, \phi_g), \qquad \mu_{ng} = L_n\big[\alpha_n\theta^A_g + (1-\alpha_n)\theta^B_g\big]$$

$L_n$ is the sample's library size; $\phi_g$ is passed in as *fixed data* (from DESeq2), not estimated — a deliberate simplification justified in the notebook because the reference dataset is "well-powered," though as noted in `../02_reference_profiles_and_signature_matrices/` §4, that estimation step's own uncertainty is not propagated. `alpha ~ beta(1.5, 1.5)` is the prior: symmetric, weakly pulling away from the 0/1 boundary. A `generated quantities` block produces posterior-predictive replicate counts for model checking (`../04_evaluation_and_diagnostics/` §2).

**Why raw Stan here and not brms:** brms cannot express an NB likelihood with a nonlinear, fixed-dispersion-per-gene structure inside its formula interface as directly as hand-written Stan — this is the one case in the series where dropping to Stan directly was the more natural choice, not a performance decision.

## 3. Gaussian/relative-frequency mixture in brms (cross-omics)

The workhorse model, reused with only cosmetic changes in `rnaseq_deconvolution_brms.qmd` and `dirichlet_deconvolution_brms.qmd`:

```r
bform <- bf(
  rel_freq ~ ref_A * inv_logit(la) + ref_B * (1 - inv_logit(la)),
  la ~ 0 + sample_id,
  nl = TRUE
)
```

- `la ~ 0 + sample_id` gives one independent logit-scale $\alpha$ per sample — fixed effects, **no partial pooling**, appropriate only because the simulated samples span the full [0,1] range with no shared grouping structure.
- `inv_logit(la)` maps $\mathbb{R} \to (0,1)$ without needing a box-constrained sampler.
- `Normal(0,2)` prior on `la`: $\text{logit}^{-1}(\pm2) \approx (0.12, 0.88)$ — weakly informative, mild pull away from the extremes.
- The residual-noise prior (`sigma`) is calibrated by hand to the expected Dirichlet-noise scale in each notebook (`Normal(0, 5e-3)` in one, `Exponential(100)` in another) — **not estimated from first principles**, and inconsistent across notebooks. If these models are ever run on real data, this prior needs a principled derivation from the actual measurement noise, not a number that happened to work on one simulation.

The Gaussian likelihood on a bounded [0,1] quantity is explicitly flagged as a simplification in the notebook itself (`rnaseq_deconvolution_brms.qmd` §Overview) — variance in reality scales with the mean (Poisson/NB for counts, log-normal for intensities), which a constant $\sigma$ cannot capture. Two concrete brms-compatible alternatives are sketched but not implemented:

1. **Log-normal likelihood** — `bf(log(rel_freq) ~ log(ref_A * inv_logit(la) + ref_B * (1 - inv_logit(la))), la ~ 0 + sample_id, nl = TRUE)`. Note the model correctly logs the *combination*, not the individual references (log of a convex combination ≠ convex combination of logs).
2. **Dirichlet-multinomial or logistic-normal** — respects the compositional (sum-to-1) constraint properly. brms has no native support for either; would require hand-written Stan via `brms::stancode()` as a starting template.

## 4. Semi-blind estimation: two implementations of the same problem

Both notebooks solve "$\theta^A$ known, $\theta^B$ and $\alpha$ both unknown" but make different engineering trade-offs:

**brms (`semibind_deconvolution_brms.qmd`)** uses a bilinear reparametrisation to avoid needing an explicit `ref_B` term:

$$y_{ng} = \theta^B_g + (\theta^A_g - \theta^B_g)\,\alpha_n + \varepsilon_{ng}$$

```r
bform <- bf(
  rel_freq ~ (ref_A - thetaB) * inv_logit(la) + thetaB,
  la     ~ 0 + sample_id,
  thetaB ~ 0 + feature,
  nl = TRUE
)
```

Two nonlinear parameter classes are estimated jointly — `la` indexed by sample, `thetaB` indexed by feature. **`thetaB` has no simplex constraint** in this formulation; brms can't express "these K parameters sum to 1" directly, so the posterior for $\theta^B$ comes out on an unnormalised scale and is renormalised *post-hoc* for comparison against ground truth (`mean_norm = mean / sum(mean)`). This means the reported credible intervals on $\theta^B$ are intervals on the unnormalised parameter divided by a single point estimate of the sum — not a properly propagated interval on the normalised quantity. Understate this as a bug at your peril; it's a real gap between what's plotted and what's rigorously correct.

**PyMC via reticulate (`semibind_deconv_r_pymc.qmd`)** solves the same problem with a proper Dirichlet prior:

```python
theta_B = pm.Dirichlet("theta_B", a=np.ones(K))
alpha   = pm.Beta("alpha", alpha=2, beta=2, shape=N)
mu      = alpha[:, None] * theta_A[None, :] + (1 - alpha[:, None]) * theta_B[None, :]
y_      = pm.Normal("y_obs", mu=mu, sigma=sigma, observed=y_obs)
```

`pm.Dirichlet` guarantees $\sum_g \theta^B_g = 1$ **in every posterior draw**, no post-hoc normalisation needed — this is the one clear technical advantage of the PyMC route over brms recorded in this series, stated explicitly in the notebook itself. The R↔Python handoff uses `reticulate`: R simulates data and prepares matrices, Python/PyMC fits the model, results are pulled back into R via `py$object_name` for plotting. This works but adds a real dependency (a configured Python environment with PyMC ≥4, not the legacy PyMC3) and a language-boundary failure mode (matrix orientation — the notebook explicitly transposes to N×K before handoff to match PyMC's broadcasting convention, a detail that silently breaks results if missed).

**Practical recommendation, stated plainly:** if the unknown-profile case is ever needed on real data, use the PyMC/Dirichlet formulation, not the brms bilinear one — it is the statistically correct answer to the same question, and the brms version's unnormalised-then-rescaled `thetaB` should not be trusted for anything beyond a quick simulation check.

## 5. Tooling summary

| Tool | Strength here | Weakness here |
|---|---|---|
| Stan (hand-written) | Full control — needed for the NB likelihood with per-gene fixed dispersion | Most code to write and maintain |
| brms | Fast to prototype nonlinear regressions; readable formulas | No native simplex/compositional likelihoods; awkward for multi-parameter-class models (semi-blind) |
| PyMC | Native Dirichlet/simplex priors; clean multi-parameter models | Requires a working R↔Python bridge (`reticulate`) if the rest of the pipeline is R-based |

---

## Sources

Stan reference manual — https://mc-stan.org/docs/reference-manual/ · brms nonlinear vignette — https://paulbuerkner.com/brms/articles/brms_nonlinear.html · `brms::stancode()` — https://paulbuerkner.com/brms/reference/stancode.brmsfit.html · PyMC — https://www.pymc.io/ · `reticulate` — https://rstudio.github.io/reticulate/
