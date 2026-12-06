# Open Gaps

*Compiled 18 Aug 2026. A flat index of every gap or limitation flagged across the seven chapters, for anyone who wants the punch list without reading all seven files. Each item is explained in more detail, with citations, in its source chapter; this file is an index, not a replacement.*

| Gap | Severity | Source chapter |
|---|---|---|
| Everything is simulation-only — no real bulk RNA-seq, signature matrix, or non-RNA-seq dataset has been run through the pipeline | High — this is the project's central limitation | `07_swot_and_critical_appraisal` §1 |
| Reference-profile uncertainty (θ_A, θ_B) is never propagated into the α posterior — reported credible intervals are a lower bound, not honest | High | `02_reference_profiles_and_signature_matrices` §4, `05_identifiability_priors_and_limitations` §1 |
| brms semi-blind model's θ_B posterior is reported on an unnormalised scale, rescaled post-hoc — the plotted credible intervals are not rigorously correct | High — closer to a correctness bug than a caveat | `03_model_families_and_computation` §4 |
| Only K=2 implemented; real cell-type deconvolution is essentially never a two-population problem | High for the project's ultimate goal | `06_extensions_and_cross_domain_applications` §1 |
| θ_B credible-interval coverage never checked in either semi-blind notebook (only α coverage is checked) | Medium-high | `04_evaluation_and_diagnostics` §4 |
| No comparison against any established deconvolution tool (MuSiC, BayesPrism, SCDC, CIBERSORTx) | Medium — unclear if the custom approach adds value over existing tools for the full-deconvolution case | `06_extensions_and_cross_domain_applications` §5 |
| Priors (residual noise scale especially) are inconsistent across notebooks and were tuned to each simulation's arbitrary scale, not derived from a real noise model | Medium | `05_identifiability_priors_and_limitations` §4 |
| Cross-omics reusability (proteomics/metabolomics/microbiome) is a stated design goal, not demonstrated on any real second data type | Medium | `01_fundamentals` §2, `06_extensions_and_cross_domain_applications` §4 |
| Boundary behaviour near α→0/1 observed but not mechanistically explained (genuine identifiability vs. prior artefact) | Medium | `05_identifiability_priors_and_limitations` §3 |
| No hierarchical/partial-pooling structure implemented anywhere, despite being sketched in notebook comments | Low-medium | `05_identifiability_priors_and_limitations` §5, `06_extensions_and_cross_domain_applications` §2 |
| No cross-validation or held-out-feature check; no prior-sensitivity sweep | Low-medium | `04_evaluation_and_diagnostics` §6 |
| Feature-selection criterion (top-200 by \|LFC\|) untested against alternatives (marker panels, correlation-based selection) | Low | `02_reference_profiles_and_signature_matrices` §2 |


**If you're deciding what to work on next, in priority order implied by the table above:** get one real dataset through the pipeline before adding any new model variant; fix the brms θ_B normalisation issue if that model is still in use; and decide whether the semi-blind case (the one genuinely differentiated piece of this work, per `07_swot_and_critical_appraisal` §1) or K>2 (the one needed for real applicability) is the actual priority — they pull in different directions and doing both half-heartedly is the scope-creep risk already flagged in `07_swot_and_critical_appraisal` §1.
