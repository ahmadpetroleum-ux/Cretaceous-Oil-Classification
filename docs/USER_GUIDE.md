# Research code — Computational workflow guide

Version 1.0.0 | Research reproducibility documentation | Reconstructed implementation

## 1. Purpose and scope
These research scripts accompany *Integrated Molecular Fingerprinting of Cretaceous Oils: Classification Stability and Membership Uncertainty in the Abadan Plain, SW Iran*. It supports molecular oil population classification using biomarker and high-resolution gas chromatography (HRGC) inputs, principal component analysis (PCA), Gaussian mixture models (GMM), spectral clustering, leave-one-out (LOO) stability, Bayesian membership uncertainty and consensus analysis. The implementation is reconstructed rather than recovered original source code. This guide describes the scripts and reference outputs accompanying the manuscript.

## 2. Installation and first use
Extract the complete ZIP into a writable directory. Open a terminal in the directory containing `run_all.py`. Keep an untouched copy of the archive. The README specifies Python 3.13.5 and pinned dependencies in `requirements.txt`.

```sh
python --version
python -m venv .venv
```
Activate the environment on Linux/macOS with `source .venv/bin/activate`, or in Windows PowerShell with `.venv\Scripts\Activate.ps1`. Then run:

```sh
python -m pip install -r requirements.txt
python run_all.py --help
python run_all.py --mode check
```
Clean installation on each listed operating system has not yet been tested. If dependency installation fails, retain the error log and report the Python version and platform rather than silently changing dependency versions.

## 3. Input data and layout
| Path | Purpose |
|---|---|
| `data/biomarkers.csv` | 24 samples × 15 biomarker indices |
| `data/hrgc_raw.csv` | 24 samples × 87 positive, unlogged peak ratios |
| `data/hrgc_intervals.csv` | HRGC interval metadata |
| `data/reservoir_mapping.csv` | Reservoir labels; not clustering features |
| `data/reported_table_*.csv` | Historical reference values, not revised authoritative outputs |
| `src/core/` | Classical and Bayesian computation and parameter extraction |
| `src/validation/` | Numerical audits and table generation |
| `src/plotting/` | Figure generation |
| `results/` | Saved numerical results and posterior chains |
| `tables/`, `figures/` | Manuscript outputs |
| `validation/`, `tests/` | Audit evidence and automated checks |
| `archive/` | Historical scripts; not supported entry points |
| `docs/` | Methods, limitations, output map and complete code PDF |

Input CSV files use the first column as sample identifiers. The two matrices must have matching row order and finite values. HRGC ratios must be positive because the implementation applies a natural logarithm internally. Do not supply already logged values. Reservoir metadata should preserve S11 as light Gadvan and S20 as Kazhdumi. The current workflow and artifact checks are specific to the 24-oil dataset; arbitrary new datasets require adaptation and validation.

## 4. Execution modes
| Mode | Actual behavior | Validation status |
|---|---|---|
| `check` | Checks bundled data, partitions, LOO records, chains and matrices | Bundled artifact checks previously passed |
| `final-outputs` | Regenerates Tables 1–7 and Figures 7, 11 and 12 in place from saved results | Previously tested; not a new model fit |
| `refresh` | Copies saved results into a new workspace and runs Bayesian validation and downstream scripts | Full workflow rerun not yet verified |
| `refit` | Creates a new workspace and runs classical, LOO, Bayesian and downstream analyses | Full workflow rerun not yet verified |

```sh
python run_all.py --mode check
python run_all.py --mode final-outputs
python run_all.py --mode refresh --work-dir work/refresh_01 --workers 2
python run_all.py --mode refit --work-dir work/refit_01 --workers 2
```
The last two commands provide routes for computational reproduction; their complete execution has not yet been verified. All modes first run the bundled artifact checks. Workspace directories must not already exist. The default worker count is four; two above is a conservative example, not a benchmarked optimum. The driver limits BLAS/OpenMP threads to one and selects the noninteractive Agg plotting backend. `final-outputs` modifies the package in place, so use a disposable copy. The refresh route is not guaranteed to be a purely plotting operation: it calls the Bayesian validation driver with `--all`.

## 5. Computational workflow
The classical implementation standardizes biomarker variables and natural-log-transformed HRGC ratios. HRGC is scaled by the inverse square root of its feature count; integrated inputs also scale the biomarker block by its inverse square-root feature count. Weight sensitivity applies square-root block weights. PCA uses two or three components with the full solver. GMM uses tied covariance, 40 initializations, regularization 0.0001, seed 42 and BIC selection among one to four components. Spectral clustering uses squared Euclidean distances, a median-distance RBF scale multiplied by factors 0.25, 0.5, 1, 2 and 4, QR label assignment and three or four clusters.

Primary GMM LOO refits preprocessing and PCA and reselects K; weight sensitivity fixes K at the full-data BIC-selected value for each weight. The 21 weights span 0–100% in 5% increments. Spectral LOO covers 60 configurations. ARI measures partition agreement independently of numeric cluster labels.

The Bayesian model uses a uniform prior on K=1–5, symmetric Dirichlet parameter 1, normal-inverse-Wishart prior with kappa=0.25, nu=d+4 and scale=(nu-d-1)*c*diag(sample PC variances). Randomized collapsed Gibbs sampling uses seeds 1000–1003, 10,600 sweeps per chain, 600 burn-in sweeps and thinning by two. The 15 settings cover biomarker and HRGC with two and three PCs and integrated inputs with three PCs, each at c=0.5, 1 and 2. Each setting contains four chains of 5,000 retained draws. Together means all specified oils share a component; exact recovery additionally excludes every other oil. A zero observed frequency is not proof of zero theoretical probability.

Consensus gives equal weight to GMM and spectral methods within each input, and equal weight to the three inputs overall. Reservoir-level diagonal averages exclude self-pairs. See `docs/METHODS.md` for the method summary.

## 6. Reading outputs
| Output | Interpretation |
|---|---|
| `results/assignments.csv` | 24 rows and 66 partition columns; labels are arbitrary identifiers |
| `results/bic.csv` | Candidate-model BIC; lower values preferred within a setting |
| `results/*_PC*_scores.csv` | PCA coordinates |
| `results/*_PC*_membership.csv` | GMM membership probabilities |
| `results/primary_loo_verified.csv` | 144 primary GMM refits |
| `results/spectral_loo_verified.csv` | 1,440 spectral refits |
| `results/weight_grid_complete.csv` | 1,008 weighting refits |
| `results/*_chain*.npy` | 60 posterior arrays, each 5,000 × 24 |
| `results/*_co.npy` | Posterior co-membership matrices |
| `results/consensus.npy` | Three input-level consensus matrices |
| `tables/table3.csv` | Revised BIC values |
| `tables/table5.csv`, `tables/table7.csv` | Bayesian recovery summaries |
| `figures/Figure7_corrected.png` | Posterior co-membership |
| `figures/Figure11_final_600dpi.png` | LOO stability and weight sensitivity |
| `figures/Figure12_final_600dpi.png` | Consensus heatmaps |

See `docs/OUTPUT_MAP.md` for the complete manuscript mapping. Figures 4–6 and 8–10 are bundled artwork whose separate plotting routes need additional validation; Figures 1–3 are outside the computational reproduction scope.

## 7. Numerical verification
The check mode verifies input shapes, finite values, positive HRGC ratios, matching sample order, 66 partitions, unique LOO records with ARI in [-1,1], 60 chain shapes, recomputed posterior co-membership and three consensus matrices. The expected final message is:

```text
PASS: input matrices, 66 partitions, 2592 LOO records, 60 chains, 15 posterior matrices, 3 consensus matrices
```
This is an artifact consistency test, not a full independent refit or a validation of laboratory measurements. The targeted Bayesian audit covers 19 of 60 chains across all 15 settings; the remaining 41 were not independently rerun. Consult `validation/Bayesian_targeted_validation.csv` and `docs/REPRODUCIBILITY.md`. Constant posterior indicators may have undefined convergence diagnostics.

## 8. Troubleshooting and scope of reproduction
- Missing modules: activate the intended environment and install the pinned requirements.
- Missing input files: extract the entire archive and preserve its directory structure.
- Existing workspace error: choose a new `--work-dir`; do not overwrite a prior run.
- Slow refit: reduce workers if memory is constrained; retain logs. Hardware requirements and total runtime have not been benchmarked.
- Assertion failure: compare against a pristine archive and investigate the named check before interpreting results.
- Different cluster labels: compare ARI or co-membership rather than numeric labels alone.
- Historical scripts may contain machine-specific paths; do not use them as supported entry points.

The reconstructed workflow uses the documented settings; some original historical settings are unavailable. Raw chromatographic peak intensities and the replicate injection dataset for the 87 HRGC ratios are unavailable. The final edited manuscript must be reconciled with revised numerical outputs. See `docs/OPEN_ISSUES.md`.

## 9. Citation, support and redistribution
Corresponding author: Ali Shekarifard, University of Tehran, Iran (ashekary@ut.ac.ir). Author metadata, legal copyright holders and data redistribution permission require confirmation. MIT is selected for code only, pending ownership confirmation. No public repository URL or DOI has yet been assigned. Consult `DATA_AVAILABILITY.md` and `CITATION_PENDING.md`. When reporting a problem, include the research-code version, OS, Python version, command, full error message and whether the pristine archive passes check mode.
