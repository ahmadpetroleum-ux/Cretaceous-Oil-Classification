# Reproducibility protocol

1. Install pinned dependencies in a fresh virtual environment.
2. Run `python run_all.py --mode check` to validate bundled artifacts.
3. Preserve a pristine copy, then run `python run_all.py --mode final-outputs` to regenerate Tables 1–7 and Figures 7, 11, 12 from saved artifacts. This mode writes into the repository.
4. For independent refitting, use `python run_all.py --mode refit --work-dir work/independent --workers 4`. This is an expensive, not yet end-to-end validated route. Do not interpret an incomplete run as successful reproduction.
5. Compare numerical results using label-invariant partitions, numerical tolerances and Monte Carlo uncertainty rather than arbitrary cluster labels or image byte equality.

The saved-artifact checks and the stage-7 output log do not demonstrate clean-environment refitting. Raw peak intensities and replicate injections are unavailable. See OPEN_ISSUES.md.
