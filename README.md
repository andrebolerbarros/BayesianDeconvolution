# Bayesian Deconvolution

A topic-organised reference library on Bayesian mixture-model deconvolution: mixture theory applied to recovering per-sample proportions from mixed bulk signal (RNA-seq, and by design proteomics/metabolomics/microbiome). This is a reference library rather than a software project — there is no data/results/workflow pipeline here, only reference notes, threaded throughout with the five working notebooks this library was compiled from.

> **Status:** work in progress. Everything is **simulation-only** — no real bulk RNA-seq, signature matrix or second omics data type has been run through the models yet (see chapter 7). The notes were compiled with AI assistance from the notebooks; check claims against the primary literature before relying on them.

**Scope note:** the Dirichlet-mixture / EM machinery underlying the models discussed here is general mixture-model theory (finite mixtures, model selection, label switching, Dirichlet process). A standalone note on that theory is planned but not yet published; it is not duplicated here, only applied to the deconvolution problem.

## Structure

```
BayesianDeconvolution/
├── 01_fundamentals/
├── 02_reference_profiles_and_signature_matrices/
├── 03_model_families_and_computation/
├── 04_evaluation_and_diagnostics/
├── 05_identifiability_priors_and_limitations/
├── 06_extensions_and_cross_domain_applications/
├── 07_swot_and_critical_appraisal/
└── 99_others/                                         # archive + open gaps
    ├── 00_notebooks_archive/                          # the 5 original .qmd notebooks (source material) + setup notes
    └── 00_open_gaps.md                                # flat index of every gap flagged across the chapters
```

Each chapter folder holds a markdown file repeating the chapter's name (e.g. `01_fundamentals/01_fundamentals.md`) — this keeps note titles unambiguous in note-taking apps such as Obsidian, and matches the layout of the companion [PolygenicScores](https://github.com/andrebolerbarros/PolygenicScores) library.

## Chapters

1. **[Fundamentals](./01_fundamentals/01_fundamentals.md)** — deconvolution as a mixture problem, the relative-frequency framing that makes it data-type-agnostic, full vs. semi-blind estimation regimes, what Bayesian actually buys over NNLS.
2. **[Reference Profiles & Signature Matrices](./02_reference_profiles_and_signature_matrices/02_reference_profiles_and_signature_matrices.md)** — how reference profiles were built (simulated, not yet real), feature selection, the unpropagated reference-uncertainty gap.
3. **[Model Families & Computation](./03_model_families_and_computation/03_model_families_and_computation.md)** — the four implementations (NB-Stan, Gaussian-brms, semi-blind brms, semi-blind PyMC) compared side by side, with tooling trade-offs.
4. **[Evaluation & Diagnostics](./04_evaluation_and_diagnostics/04_evaluation_and_diagnostics.md)** — convergence checks, PPCs, recovery metrics, credible-interval coverage, and what's missing from the current battery.
5. **[Identifiability, Priors & Limitations](./05_identifiability_priors_and_limitations/05_identifiability_priors_and_limitations.md)** — consolidated limitations across all five notebooks: known-profile assumption, semi-blind identifiability, boundary behaviour, inconsistent priors.
6. **[Extensions & Cross-Domain Applications](./06_extensions_and_cross_domain_applications/06_extensions_and_cross_domain_applications.md)** — K>2, partial pooling, likelihood alternatives, cross-omics reuse, and an honest comparison point against established deconvolution tools (not yet benchmarked).
7. **[SWOT & Critical Appraisal](./07_swot_and_critical_appraisal/07_swot_and_critical_appraisal.md)** — consolidated SWOT of the project as it stands, the one-paragraph honest summary, verification status.

## 99_others

Holds material that isn't part of the reference library proper: `00_notebooks_archive/` contains the five original working notebooks (`rnaseq_deconvolution_bayes.qmd`, `rnaseq_deconvolution_brms.qmd`, `dirichlet_deconvolution_brms.qmd`, `semibind_deconv_r_pymc.qmd`, `semibind_deconvolution_brms.qmd`) this library was compiled from on 18 Aug 2026, preserved as the actual runnable code referenced throughout the chapters above. See [`00_notebooks_archive/README.md`](./99_others/00_notebooks_archive/README.md) for the R/Python packages they need. [`00_open_gaps.md`](./99_others/00_open_gaps.md) lists every gap flagged across the chapters.

## License

MIT — see [`LICENSE`](./LICENSE).
