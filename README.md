# Integrated Molecular Fingerprinting of Cretaceous Oils: Classification Stability and Membership Uncertainty in the Abadan Plain, SW Iran

**Research code and computational reproducibility materials — version 1.0.0**

## 1. Overview

This repository accompanies the manuscript named above. It provides the research scripts, numerical input matrices, reference results and plotting routines for molecular oil population classification using biomarker and high-resolution gas chromatography (HRGC) data. The workflow evaluates classification stability and membership uncertainty across individual and integrated molecular inputs. The scripts constitute a reconstructed research implementation rather than recovered original historical source code.

## 2. Research data

The dataset comprises 24 Cretaceous oils (S1–S24), represented by 15 biomarker indices and 87 HRGC peak ratios. The integrated representation contains 102 variables. Input ratios were extracted from manuscript tables; raw chromatograms and peak intensities are not included.

| File | Description |
|---|---|
| `data/biomarkers.csv` | 24 × 15 biomarker matrix |
| `data/hrgc_raw.csv` | 24 × 87 positive, unlogged HRGC ratios |
| `data/hrgc_intervals.csv` | HRGC interval metadata |
| `data/reservoir_mapping.csv` | Reservoir labels used for interpretation, not as clustering features |
| `data/reported_table_*.csv` | Historical reference values, distinct from revised numerical outputs |

The first column identifies samples. Input matrices must have matching sample order, finite values and positive HRGC ratios. The natural logarithm is applied internally; do not log-transform the supplied HRGC matrix again. No imputation is used. The workflow and checks are specific to this dataset.

## 3. Repository organization

| Path | Contents |
|---|---|
| `run_all.py` | Main execution driver |
| `src/core/` | Classical and Bayesian calculations and parameter extraction |
| `src/validation/` | Numerical verification and table generation |
| `src/plotting/` | Figure generation scripts |
| `data/` | Input matrices and metadata |
| `results/` | Reference numerical outputs and posterior draws |
| `tables/`, `figures/` | Manuscript tables and figures |
| `tests/`, `validation/` | Automated checks and numerical audit records |
| `docs/` | Methods, output mapping and reproducibility notes |
| `archive/` | Historical scripts and artwork; not required entry points |

## 4. Computational environment

The reference environment specifies Python 3.13.5. Exact direct dependency versions are listed in `requirements.txt`: NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, scikit-learn 1.8.0, Matplotlib 3.10.8, python-docx 1.2.0, ArviZ 1.1.0 and threadpoolctl 3.6.0. A Conda environment specification is also supplied. Clean installation on each operating system has not yet been tested.

Open a terminal in the directory containing `run_all.py`:

```sh
python --version
python -m venv .venv
```

Activate the environment on Linux/macOS:

```sh
source .venv/bin/activate
```

Or on Windows PowerShell:

```powershell
.venv\Scripts\Activate.ps1
```

Then install dependencies and check the bundled results:

```sh
python -m pip install -r requirements.txt
python run_all.py --help
python run_all.py --mode check
```

## 5. Computational workflow

1. Standardize biomarker variables and natural-log-transformed HRGC ratios. Scale HRGC by the inverse square root of its feature count; in the integrated representation, scale each block by the inverse square root of its feature count. Weight sensitivity additionally applies square-root block weights.
2. Perform PCA using two or three components and the full solver.
3. Fit Gaussian mixture models with tied covariance, 40 initializations, regularization of 0.0001 and seed 42. Select one to four components using BIC.
4. Perform spectral clustering with median-distance RBF scaling, factors 0.25, 0.5, 1, 2 and 4, QR label assignment and three or four clusters.
5. Evaluate leave-one-out (LOO) stability using adjusted Rand index (ARI). Primary GMM LOO reselects K; weighting sensitivity fixes K at the full-data BIC-selected value for each of 21 weights (0–100%, increments of 5%).
6. Evaluate Bayesian membership uncertainty using a finite mixture with uniform prior on K=1–5, symmetric Dirichlet parameter 1 and normal-inverse-Wishart prior (kappa=0.25, nu=d+4, scale=(nu-d-1)*c*diag(sample PC variances)). Use randomized collapsed Gibbs sampling with seeds 1000–1003, 10,600 sweeps, 600 burn-in sweeps and thinning by two. Each setting has four chains of 5,000 retained draws. The 15 settings cover biomarker and HRGC inputs with two and three PCs, and integrated inputs with three PCs, at c=0.5, 1 and 2.
7. Compute consensus co-clustering with equal method weights within each input and equal input weights overall. Reservoir-level within-group averages exclude self-pairs.

See [method details](docs/METHODS.md) for additional information. Numeric cluster labels are arbitrary; compare partitions using ARI or co-membership rather than label identity alone.

## 6. Running the research scripts

| Mode | Purpose |
|---|---|
| `check` | Verify bundled input and output artifacts without fitting models |
| `final-outputs` | Regenerate Tables 1–7 and Figures 7, 11 and 12 from saved results, in place |
| `refresh` | Stage a new workspace with saved results and invoke Bayesian validation and downstream scripts |
| `refit` | Stage a new workspace and invoke classical, LOO, Bayesian and downstream calculations |

```sh
python run_all.py --mode check
python run_all.py --mode final-outputs
python run_all.py --mode refresh --work-dir work/refresh_01 --workers 2
python run_all.py --mode refit --work-dir work/refit_01 --workers 2
```

Use a disposable copy for `final-outputs` and a new, nonexistent workspace directory for `refresh` and `refit`. All modes first check the bundled artifacts. The driver defaults to four workers and limits BLAS/OpenMP threads to one. The refresh route invokes Bayesian validation with `--all`; it is not merely a plotting command. Complete execution of the refresh and refit routes in a clean environment remains to be verified. No total runtime or minimum hardware specification has been benchmarked.

## 7. Manuscript outputs

| Manuscript item | Reference output |
|---|---|
| Tables 1–2 | `tables/table1_input_matrix.csv`, `tables/table2_input_matrix.csv` |
| Table 3 | `tables/table3.csv` (BIC) |
| Table 4 | `tables/table4.csv` (spectral recovery) |
| Tables 5 and 7 | `tables/table5.csv`, `tables/table7.csv` (posterior recovery) |
| Table 6 | `tables/table6.csv` (GMM recovery) |
| Figure 7 | `figures/Figure7_corrected.png` |
| Figure 11 | `figures/Figure11_final_600dpi.png` |
| Figure 12 | `figures/Figure12_final_600dpi.png` |

The `final-outputs` route regenerates the items listed above. Figures 4–6 and 8–10 are also supplied, but their separate plotting routes require further verification. Figures 1–3 are outside the computational reproduction scope. See [output map](docs/OUTPUT_MAP.md). A [complete source-code PDF](docs/Oil_Classification_V1.0.0_All_38_Python_Codes.pdf) is provided for convenient inspection; the Python files are the executable sources.

## 8. Numerical verification and reproducibility

The bundled checks cover 24 oils, 2,448 input values, 66 clustering partitions, 2,592 LOO records (144 primary GMM, 1,440 spectral and 1,008 weighting refits), 60 stored Bayesian chains (300,000 retained draws), 15 posterior co-membership matrices and three input-level consensus matrices.

The targeted Bayesian audit records exact agreement for 19 rerun chains spanning all 15 settings (95,000 retained draws). The remaining 41 chains were not independently rerun. These results concern computational consistency, not independent laboratory validation. See [Bayesian audit](validation/Bayesian_targeted_validation.csv) and [reproducibility notes](docs/REPRODUCIBILITY.md).

Expected check-mode message:

```text
PASS: input matrices, 66 partitions, 2592 LOO records, 60 chains, 15 posterior matrices, 3 consensus matrices
```

Historical settings are not fully recovered. The revised numerical results, captions and table numbering must be reconciled with the final edited manuscript. Raw chromatographic peak intensities and replicate injection records for the 87 HRGC ratios are unavailable for independent laboratory repeatability assessment. See [remaining publication checks](docs/OPEN_ISSUES.md).

## 9. Citation and data availability

Cite the accompanying manuscript and the version of the research-code repository used. Full author metadata, public repository URL and DOI will be added when confirmed; no identifier has yet been assigned. See [data availability](DATA_AVAILABILITY.md) and [citation metadata](CITATION_PENDING.md).

## 10. License and Contact

The Python research codes are released under the MIT License. Data availability and redistribution are governed separately, as described in the Data Availability section.

For inquiries regarding the computational methodology and reproducibility of the reported results, please contact the corresponding author:

**Ali Shekarifard**  
University of Tehran, Iran  
Email: ashekary@ut.ac.ir
