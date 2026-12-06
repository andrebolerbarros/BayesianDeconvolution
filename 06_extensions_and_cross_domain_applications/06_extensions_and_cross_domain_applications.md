# Bayesian Deconvolution — Extensions & Cross-Domain Applications

*Compiled 18 Aug 2026. Every item in this chapter is either an explicitly sketched-but-unimplemented extension from a notebook, or an external comparison point named for context — neither category has been executed or verified. Treat this as a roadmap, not a results section.*

---

## 1. K > 2 components (the realistic case for cell-type deconvolution)

Every two-component model in the series generalises the same way, sketched in `rnaseq_deconvolution_bayes.qmd` §6:

- Stan: replace the `Beta(1.5, 1.5)` prior on scalar `alpha` with a Dirichlet prior on a K-simplex — `alpha ~ dirichlet(rep_vector(1.5, K))`, and replace the two-term convex combination with a sum over $k=1,\ldots,K$ reference profiles.
- brms cannot natively express a K-simplex constraint (same limitation noted for $\theta^B$ in the semi-blind case, `../03_model_families_and_computation/` §4) — a K>2 extension realistically means writing raw Stan or moving to PyMC, using the pattern already proven in `semibind_deconv_r_pymc.qmd` (`pm.Dirichlet`).

This is the extension that actually matters for real cell-type deconvolution — almost no real bulk tissue is a two-population mixture. Two components is a reasonable scope for validating the modelling approach; it is not the target application. **This is arguably the single largest gap between what exists and what "Bayesian deconvolution" is normally used for in practice** (bulk RNA-seq deconvolved into 5–20+ cell types), and it hasn't been started.

## 2. Partial pooling across samples

Sketched in `rnaseq_deconvolution_brms.qmd` §6 but not implemented in any notebook:

```r
la ~ 1 + (1 | patient_id)        # random intercept per patient
la ~ time + (time | patient_id)  # random slope over time
```

Relevant once real samples have grouping structure (repeated measures on the same patient, batches, technical replicates at the same nominal α). See `../05_identifiability_priors_and_limitations/` §5 for why this also functions as a model-checking tool, not just an efficiency gain.

## 3. Likelihood alternatives already scoped but not built

From `../03_model_families_and_computation/` §3 — log-normal (mean-variance relationship) and Dirichlet-multinomial/logistic-normal (compositional constraint) likelihoods. Both are named as the "correct next step" past the current Gaussian-on-relative-frequency approximation, in the notebook's own words, but neither has been implemented in any archived notebook.

## 4. Cross-domain reuse (proteomics, metabolomics, microbiome)

The relative-frequency framing (`../01_fundamentals/` §2) is designed to make this a data-substitution exercise rather than a re-derivation: swap the DESeq2 simulation block for a real data source, keep the brms model unchanged. This has not been tested with any real proteomics, metabolomics, or microbiome dataset — the claim that "no code changes needed downstream" is a design intention stated in the notebook, not something that has been verified against a second data type. Before relying on it, run at least one real (or realistically simulated) proteomics or microbiome dataset through the pipeline unmodified and confirm nothing breaks — log-normal intensity data in particular is likely to stress the Gaussian-on-relative-frequency assumption differently than NB-derived RNA-seq counts do.

## 5. Comparison against dedicated deconvolution tools — not yet done

Named for context, not benchmarked: **MuSiC**, **BayesPrism**, **SCDC** (all cited in `rnaseq_deconvolution_bayes.qmd` §6 as "potential extensions — comparison with dedicated deconvolution tools"), and **CIBERSORTx** (not mentioned in the notebooks but the standard reference-based deconvolution tool in the field, added here for completeness). None of these have been read, run, or compared against in this project. Two honest points worth stating directly:

- This series' contribution so far is a from-scratch reimplementation of a two-component mixture model with full posterior uncertainty — a reasonable learning/prototyping exercise, but it is not yet clear it does anything a well-established, single-cell-informed tool like BayesPrism doesn't already do better on real bulk RNA-seq, since those tools were built specifically to handle K>2, real reference atlases, and platform-specific noise.
- The genuine differentiator of this series so far — a from-scratch, fully custom Bayesian posterior with explicit priors on both mixing proportions and unknown profiles — is most defensible for the **semi-blind** case (§1 of `../02_reference_profiles_and_signature_matrices/`), where most established tools assume all reference profiles are known. If there's a reason to keep building this rather than adopting an existing tool, that's it — not the full-deconvolution case, where the field already has mature, validated options.

---

## Sources

brms partial-pooling / multilevel-model documentation — https://paulbuerkner.com/brms/articles/brms_multilevel.html · MuSiC, BayesPrism, SCDC, CIBERSORTx are named from the notebooks' own "potential extensions" lists and general field knowledge — **none of these tools' papers have been read or verified for this series; do not cite specific claims about them from this file.**
