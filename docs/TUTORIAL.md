# Step-by-step tutorial — Oil Classification V1.0.0

## Objective
Reproduce selected manuscript outputs from the bundled 24-oil dataset, inspect the stored model results and distinguish artifact verification from independent model refitting. This is a dataset-specific workflow, not a general-purpose classifier.

## Step 1 — Install and verify
Follow INSTALLATION.md and QUICK_START.md. Run `python run_all.py --mode check` from the package root. A nonzero exit status is a failure; retain the traceback. Work on a copy of the archive.

## Step 2 — Inspect inputs
Open `data/biomarkers.csv` and `data/hrgc_raw.csv`. Rows represent the same 24 oils. HRGC ratios are positive and unlogged; the code applies the logarithm internally. Reservoir labels in `data/reservoir_mapping.csv` are metadata rather than clustering features.

## Step 3 — Inspect classical classification
Open `results/assignments.csv` (24 rows, 66 partition columns). GMM and spectral columns identify the molecular input and PC count. Numeric cluster labels are arbitrary; compare membership rather than label magnitude. Open `tables/table3.csv` for BIC values; smaller BIC is preferred within a given input and PC count. Open `results/primary_loo_verified.csv`, `results/spectral_loo_verified.csv` and `results/weight_grid_complete.csv` for stability records. Primary GMM LOO reselects K; weight sensitivity holds K fixed within each full-data weight setting. ARI measures agreement, not geological correctness.

## Step 4 — Inspect Bayesian membership
The following example reads four stored chains for Biomarker, three PCs, c=0.5. Run in Python from the package root:

```python
import numpy as np
from pathlib import Path
r = Path('results')
z = np.concatenate([np.load(r / f'Biomarker_3_0.5_chain{j}.npy', allow_pickle=False) for j in range(4)])
assert z.shape == (20000, 24)
co = (z[:, :, None] == z[:, None, :]).mean(axis=0)
np.testing.assert_allclose(co, np.load(r / 'Biomarker_3_0.5_co.npy'), atol=1e-12, rtol=0)
print(z.shape, co.shape)
```

Expected shapes: `(20000, 24)` and `(24, 24)`. The calculation is invariant to component label permutations. It verifies saved posterior draws, not a new sampler run. Tables 5 and 7 report together and exact recovery probabilities; exact recovery also excludes nonmembers. Zero observed frequency is not proof of zero theoretical probability.

## Step 5 — Regenerate selected tables and figures
In a disposable copy run `python run_all.py --mode final-outputs`. Inspect Tables 1–7 and Figures 7, 11 and 12 in the tables and figures directories. Figure 7 displays posterior co-membership, Figure 11 LOO stability and weight sensitivity, and Figure 12 consensus. Consult docs/OUTPUT_MAP.md for other figures. Figures 1–3 are outside the computational reproduction scope.

## Step 6 — Refresh and model refitting
```sh
python run_all.py --mode refresh --work-dir work/refresh_01 --workers 2
python run_all.py --mode refit --work-dir work/refit_01 --workers 2
```
Use new, nonexistent workspace directories. Refresh copies stored results and runs downstream scripts, including Bayesian validation, which skips existing chains with the expected shape. Refit starts with an empty results directory and reruns the classical, LOO and Bayesian workflows. Two workers is a conservative example, not a benchmark. Complete end-to-end execution of these two routes has not yet been verified; record any errors and distinguish partial output from a completed run. The original package is preserved by these workspace modes.

## Step 7 — Document verification
Record the platform, Python version, dependency versions, command, exit status and any warnings. Compare results with the reference package using label-invariant metrics where appropriate. Nineteen of sixty Bayesian chains were independently rerun in the previous targeted audit; the other forty-one were not. Raw replicate HRGC measurements are not bundled. The example verifies stored posterior results; it does not constitute a new model refit.
