# Bayesian Deconvolution — Reference Profiles & Signature Matrices

*Compiled 18 Aug 2026 from the notebooks archived under `../99_others/00_notebooks_archive/`.*

Everything in `../01_fundamentals/` assumes $\theta^A$, $\theta^B$ exist. This chapter covers how they were built in the notebooks so far (all simulated) and what that leaves unaddressed for real data.

---

## 1. How the reference profiles were built (simulation stand-in)

In the RNA-seq notebooks (`rnaseq_deconvolution_bayes.qmd`, `rnaseq_deconvolution_brms.qmd`), profiles are not measured — they are simulated via `DESeq2::makeExampleDESeqDataSet()`:

- A two-condition dataset (`n = 500` genes, 6 replicates/condition) is drawn from DESeq2's built-in Negative Binomial simulator.
- `betaSD = 1.5` sets the spread of true log2 fold changes between conditions — this single parameter controls how easy the deconvolution problem is (larger `betaSD` → more separated profiles → easier recovery). `dirichlet_deconvolution_brms.qmd` and the semi-blind notebooks use an analogous knob (`sd` of the log-normal concentration draw).
- The full DESeq2 pipeline (`DESeq()`) is run so that estimated group means and dispersions — not the true simulation parameters — serve as the reference. This is a deliberate realism choice: it means the "known" profile already carries estimation noise, the same way a real signature matrix built from sorted reference samples would.
- Means are normalised to the probability simplex: $\theta_g = \mu_g / \sum_g \mu_g$.

**What this stands in for in a real project:** a signature matrix from FACS-sorted bulk RNA-seq, single-cell reference atlases (pseudobulked by cell type), or any purified-population reference. None of that exists in this project yet — see the SWOT gap in `../07_swot_and_critical_appraisal/`.

## 2. Feature selection

Running the full feature set through Stan/brms is feasible but slow for interactive iteration, so every notebook subsets to the most "informative" features before fitting:

- Rank features by $|\text{LFC}|$ between the two profiles: $\text{LFC}_g = \log_2\!\big(\theta^B_g / \theta^A_g\big)$.
- Take the top 200 (RNA-seq notebooks) — features that best separate the two profiles concentrate the deconvolution signal and materially speed up sampling.
- Re-normalise the subset back onto the simplex ($\sum_g \theta_g = 1$ within the selected features) so the simplex interpretation still holds after subsetting.

This is a reasonable engineering shortcut for simulation, but it quietly answers a question that matters a lot on real data and hasn't been tested here: **how much does deconvolution accuracy degrade as you shrink the feature set**, and is |LFC| ranking even the right criterion (vs. e.g. minimising cross-profile correlation, or using a curated marker-gene panel as real single-cell deconvolution tools do)? Not benchmarked in this series.

## 3. Two known-profile regimes

- **Both profiles known** (full deconvolution) — the default across the RNA-seq and Dirichlet notebooks. $\theta^A$, $\theta^B$ enter as fixed data.
- **One profile known, one unknown** (semi-blind, `semibind_*` notebooks) — only $\theta^A$ is supplied; $\theta^B$ is a free parameter estimated jointly with $\alpha$. See `../03_model_families_and_computation/` §4 for the model mechanics and `../05_identifiability_priors_and_limitations/` for why this is a materially harder identification problem.

## 4. What's not modelled: reference uncertainty

Every notebook's "Notes and Extensions" section flags the same limitation independently, which is worth taking seriously precisely because it recurs: **the reference profiles are treated as fixed and known**, when in practice they are themselves estimates from a finite number of replicates (here, 6 per condition). That estimation uncertainty is not propagated into the deconvolution posterior — so posterior credible intervals on $\alpha$ are almost certainly too narrow relative to a fully honest model.

A fully Bayesian treatment would place priors on the reference means themselves (e.g. a hierarchical structure where per-condition replicate counts inform $\theta^A$, $\theta^B$ with their own uncertainty, propagated through to $\alpha$) rather than plugging in DESeq2 point estimates. This has not been implemented in any notebook. If the eventual goal is a defensible uncertainty estimate on real data — not just a point estimate with decorative error bars — this is the highest-priority gap to close, ahead of any model-family refinement in `../03_model_families_and_computation/`.

---

## Sources

DESeq2 — Love, Huber & Anders 2014, *Genome Biol* — https://genomebiology.biomedcentral.com/articles/10.1186/s13059-014-0550-8 · `makeExampleDESeqDataSet` documentation — https://rdrr.io/bioc/DESeq2/man/makeExampleObject.html

**Verification note:** no real signature-matrix construction method (sorted-population RNA-seq, single-cell reference atlas pseudobulking) has been implemented or reviewed in this project. This chapter describes only what the simulation notebooks did.
