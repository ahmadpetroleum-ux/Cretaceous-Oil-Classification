# Quick start for reviewers — V1.0.0

1. Extract the complete package into a writable directory and keep the original archive unchanged.
2. Follow INSTALLATION.md. Activate the environment or substitute its interpreter for `python` below.
3. From the directory containing `run_all.py`, execute:

```sh
python run_all.py --help
python run_all.py --mode check
```

Expected final line (from tests/check_artifacts.py):

```text
PASS: input matrices, 66 partitions, 2592 LOO records, 60 chains, 15 posterior matrices, 3 consensus matrices
```

The test checks 24 × 15 biomarker and 24 × 87 HRGC matrices, 144 primary LOO, 1440 spectral LOO and 1008 weight LOO records, and recomputes posterior and consensus co-membership matrices from stored assignments. It does not refit models.

4. In a disposable extracted copy, regenerate selected manuscript outputs:

```sh
python run_all.py --mode final-outputs
```

Inspect `tables/table3.csv`, `tables/table5.csv`, `figures/Figure7_corrected.png`, `figures/Figure11_final_600dpi.png` and `figures/Figure12_final_600dpi.png`. This mode writes in place and regenerates Tables 1–7 and Figures 7, 11 and 12; it does not regenerate every manuscript figure or rerun Gibbs sampling.

See TUTORIAL.md for interpretation and model-refitting commands. Clean installation and a complete refit remain to be tested. No public repository URL has been assigned.
