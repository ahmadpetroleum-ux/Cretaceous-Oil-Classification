# Molecular oil classification — reconstructed research code
Manuscript: Integrated Molecular Fingerprinting of Cretaceous Oils: Classification Stability and Membership Uncertainty in the Abadan Plain, SW Iran.

**Status: validation candidate, not a publication-ready repository.** The original complete code was unavailable. The scripts here reconstruct the methods from manuscript version (9). Legacy scripts are preserved separately and may contain absolute paths or unverified group labels. No external repository has been created.

## Setup
Python 3; install `python -m pip install -r requirements.txt` in a virtual environment. Run from this directory. For deterministic single-thread execution set OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1.

## Execution
- `python classical.py` — PCA, GMM (tied covariance, 40 initializations, regularization 1e-4), spectral QR, recovery and sample consensus.
- `python classical.py --loo --weights` — additionally run all primary GMM/spectral LOO and fixed-K weighting sensitivity. This full command has not completed validation here.
- `python bayesian.py --smoke` — short sampler execution test only; never use smoke outputs for publication.
- `python bayesian.py` — full 15-setting collapsed MFM Gibbs analysis (4 chains, 10600 iterations, 600 burn-in, thinning 2), diagnostic estimates. Full run not validated. Uses sample PC variance (ddof=1), seed 1000–1003, single-cluster initialization and random scan; original implementation details not available.
- `python repeatability.py PATH_TO_REPLICATE_CSV` — calculate RSD and refit integrated models after excluding ratios with RSD >10%. Requires actual replicate data, not supplied.
- `python extract.py PATH_TO_MANUSCRIPT_DOCX` — regenerate input CSVs from exact version (9) table layout. Not needed for normal runs.

## Data
`data/biomarkers.csv` and `data/hrgc_raw.csv`: 24 samples, 15 and 87 variables, respectively, transcribed programmatically from manuscript Tables 1a/b and 2. HRGC ratios are raw positive ratios and log transformed once during execution. `reported_table_3.csv` through `reported_table_7.csv` are manuscript reference tables, not new computed results. Confirm permission to redistribute before public upload.

## Validation and limitations
Classical full-data run completed; all 12 reference spectral recovery counts reproduced. All six selected GMM partitions match manuscript groups. Biomarker 3-PC K=2 BIC differs (294.52 vs reported 320.23); selected K unchanged. Seed 42 and full PCA solver are reconstruction choices. Primary integrated matrix uses sum of two unit-total-variance blocks; sensitivity grid uses sqrt(w) and sqrt(1-w), as specified in manuscript. Bayesian smoke run completed, but posterior probabilities and diagnostics are not verified. Replicate injection measurements unavailable. Reservoir assignment of Kazhdumi vs light Gadvan requires confirmation; no new reservoir-level figure is certified. Original figures and all reported tables are not fully reproduced. Do not represent this package as fully validated or submit it as final until outstanding checks are resolved.

## Outputs
`results/` contains full-data classical outputs and smoke Bayesian outputs (prefix smoke_). The latter are test artifacts only. The empty LOO CSV is not evidence of completed LOO analysis. Legacy scripts are provided for provenance, not as the supported execution entry point.

## Independent data audit and reconstructed plotting
`python audit_data.py PATH_TO_MANUSCRIPT_DOCX` compares every input value by sample and variable name using decimal arithmetic. Version (9): 360 biomarker and 2088 HRGC values, zero mismatches. This verifies transcription, not laboratory accuracy.
`python parameters.py` exports log ratios, standardized variables, descriptive statistics and pairwise GMM ARI.
`python plot_results.py` reconstructs selected plots from classical outputs. These are not exact original artwork; local component labels in membership plots are not aligned across partitions. Missing LOO results are explicitly marked. Figure 7, 10, 11 and reservoir-level Figure 12 are not yet fully reconstructed. Raw peak intensities and replicate injections are unavailable, so upstream laboratory ratio calculation cannot be independently verified. Plot execution was interrupted during this validation pass; inspect outputs before use.

## Validation update (v3)
Integrated primary LOO: all 48 omissions completed with 40 starts per candidate, seed 42, BIC reselection. Mean ARI 0.982863 (2 PCs) and 0.750784 (3 PCs), versus reported 0.983 and 0.747. Minimum ARI 0.768012 and 0.473408. `results/integrated_loo_verified.csv` contains individual omissions; `python plot_loo_verified.py` plots them. `python validate_loo.py` implements all primary GMM LOO and fixed-K weighting sensitivity; full execution timed out before completion. Other outstanding checks remain as above. Not publication-ready.

## Validation update (v4)
Resumable fixed-K weight grid: 38/42 configurations (912/1008 omissions) completed before execution timeout. Run `python validate_weight_grid.py` to resume; `python plot_weight_grid.py` plots only completed configurations, with missing weights shown as gaps. Four worker processes, seed 42, 40 initializations. Equal-weight results:
```
 weight  PC  K       BIC  mean_ARI  min_ARI  n
    0.5   2  4 50.023950  1.000000 1.000000 24
    0.5   3  4 79.640224  0.773796 0.473408 24
```
Not a final Figure 11 or publication-ready package.

## Validation update (v5)
Completed the remaining 96 omissions using the unchanged v4 reconstruction protocol. All 42 configurations and 1008 unique (weight, PC, omitted sample) records are present. See `results/weight_grid_complete.csv`, `results/weight_grid_summary.csv` and `results/weight_grid_complete.png` (reconstructed panels b/c, not final Figure 11). The two-PC model changes from K=4 to K=3 between 80% and 85%; three-PC K=4 throughout. At 80% the three-PC mean ARI exceeds the two-PC mean ARI. The manuscript's universal two-PC superiority claim is not reproduced. The v4 checkpoint was reused, not independently rerun. No manuscript numbers have been changed. Original random seed and full software environment remain unknown; differences cannot yet be attributed to a specific cause. Bayesian full validation and other outstanding tasks remain pending.

## Bayesian validation checkpoint (V6)
Run `python validate_bayesian.py --all --workers 4` to resume all 60 chains; without `--all` only Biomarker PC3 c=0.5 is run. Existing complete chain files are reused. Seeds 1000–1003 are reconstruction choices, not recovered original seeds. Four chains for Biomarker PC3 c=0.5 completed; other 56 chains remain pending. Results are in `results/bayesian_verified.csv` and `results/bayesian_diagnostics_verified.csv`. Exact recovery for S14–S17 is 78.875% versus reported 79.345%; S6–S7 is 87.91% versus 88.36%. This is a partial validation, not a release-ready repository. The sampler uses the conventional NIW mean covariance Sigma/kappa; the manuscript equation as extracted reads Sigma kappa, which requires author confirmation before claiming exact model equivalence. No manuscript values were changed.

## Validation checkpoint V7
Completed four additional chains for Biomarker, 3 PCs, c=1, and one chain for c=2. Nine of sixty chains are saved; two complete settings are summarized. The c=2 setting is not summarized until all four chains exist. Parallel execution reached the time limit. Seeds and model are unchanged from V6. Resume with `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python validate_bayesian.py --all --workers 1`. This remains a validation candidate, not a publication-ready release.

### Version 9
Completed four HRGC three-PC chains at c=0.5 using seeds 1000–1003, unchanged sampler and 10,600 sweeps per chain. Sixteen of sixty chains are now present. Diagnostics currently cover occupied components and S6–S7 events; heavy Gadvan event diagnostics are additionally provided in `results/hrgc_heavy_diagnostics.csv`. This is a validation candidate, not a final release.

## V10
Completed HRGC 3-PC c=1, four chains; remaining settings pending.

### V11 validation update
Completed HRGC 3-PC c=2, four chains, seeds 1000–1003, 5000 retained draws each. Run `python resume_hrgc.py` to reproduce or resume this setting. 24/60 chains now present. Remaining settings and prior discrepancies are unresolved; not a final release.

## V12 checkpoint
Integrated PC3 c=0.5: four saved chains, 20,000 retained draws. Pairwise matrix and group events independently checked against saved draws. 28/60 chains present. Remaining 32 chains and earlier discrepancies unresolved. Not release-ready.

## V13 checkpoint
Integrated PC3 c=1: four additional chains completed and summarized; c=2 did not finish within execution limit. 32/60 chains saved. Resume with `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python resume_integrated.py`. Earlier discrepancies remain unresolved; not release-ready.

## V14 checkpoint support
Gibbs sampler saves iteration, partition, retained draws and RNG state every 500 sweeps. Resume with `python resume_integrated.py`. Load only trusted local checkpoint files (pickle). Short deterministic test passed; full validation pending.

Integrated 3-PC c=2: four chains completed and summarized; 36/60 chains now available.

## V15
Completed Biomarker 2 PCs, c=0.5, four chains. Run `python resume_biomarker2.py 1` or `python resume_biomarker2.py 2` for remaining scales.

V16: Completed four Biomarker 2-PC chains at c=1, using unchanged sampler and seeds. Summaries regenerated.

V17: Completed Biomarker 2-PC c=2 four chains, resumed from sweep 9500 using checkpoints. Total 48/60 chains, 240000 retained draws.

V18: Completed HRGC 2-PC c=0.5 four chains using checkpoint resume; 52 of 60 chains complete. Run remaining settings with python resume_hrgc2.py 1 or 2.

V20: completed HRGC 2-PC c=2 using checkpoint resume; all 60 chains stored (5000 x 24 each). Recomputed posterior summaries and diagnostics.

## V21: posterior audit
`python audit_posterior.py` checks all 60 chain shapes and 15 saved co-membership matrices and compares all 72 Table 5 cells. Mean absolute difference 0.383681 percentage points; maximum 1.775. Ten differences exceed twice the rerun MCSE (not a formal two-run test); one constant indicator has undefined diagnostics. Original manuscript unchanged. Group diagnostics are exported separately; these do not establish convergence of every posterior quantity.

## V22 classical audit
Audits stored 24 BIC values, 48 integrated primary LOO refits and 1008 fixed-K weighting refits. No new fits in this version. Weighting discrepancies remain unresolved; do not claim exact reproduction. Other primary LOO inputs remain to be verified.

## V23 primary GMM leave-one-out completion
Run `python complete_primary_loo.py` to recompute 96 Biomarker/HRGC omissions using the existing reconstructed seed 42, tied covariance, 40 starts, and BIC selection K=1..4. The script combines these with the existing 48 Integrated omissions. Outputs: `results/biomarker_hrgc_loo_verified.csv`, `results/primary_loo_verified.csv`, `results/primary_loo_summary.csv`. These are reconstructed results; manuscript reconciliation and weight-grid discrepancy remain pending.

## V24: Spectral LOO verification
Run `python verify_spectral_loo.py` and `python plot_spectral_verified.py`. All 60 full-data partitions match saved assignments (ARI=1); 1440 LOO refits completed. Figure 6 is regenerated; original plotted LOO values have not been independently digitized. Weight sensitivity discrepancies remain unresolved.

### V25: controlled weight-protocol probe
Run `python probe_weight_protocol.py` with BLAS threads limited to one. 18 configurations, 432 LOO refits, 72 full-data candidate fits. Covariance alternatives are diagnostic only; original covariance type is not established by this experiment. No manuscript changes.

V27: Figure 12 recomputed from 66 stored partitions. Reservoir mapping Kazhdumi vs light Gadvan remains provisional pending source confirmation. Figure 11 discrepancy deferred by user; no covariance change.

V28: audit_pca.py independently verifies PCA variance, eigenvectors, correlation loadings, group medians, eta squared and signed PC3 score contrasts. Figure 11 remains deferred.

## V30 — Remaining table audit
Run `python audit_remaining_tables.py /path/to/manuscript.docx` to compare Tables 4, 6 and 7. Table 4 recovery counts and reference sample memberships match; Table 6 exact recovery counts match after 24 new refits. Table 7 has small numerical differences (maximum 1.06 percentage points). The source manuscript duplicates the Table 6 caption number for Table 7. Figure 11 discrepancy remains deferred; reservoir labels remain provisional. No manuscript edits made.
