# RC2 verification report

- Python 3.13.5 and all eight pinned direct dependencies matched the installed runtime. No fresh dependency installation was tested.
- Artifact tests passed: 24 samples, 66 partitions, 2592 LOO records, 60 chains, 15 posterior matrices and three consensus matrices.
- Refresh in a new workspace completed posterior summarization, parameter/PCA audits and table audits. Tables 3–7 matched RC1 exactly as parsed CSV dataframes.
- Plotting was attempted but the execution time limit interrupted the full refresh; no claim of completed end-to-end refresh or fresh refit is made. Bundled reference artwork remains unchanged.
- Figure 11, reservoir labels, manuscript alignment, licensing and author metadata remain open.
- Source layout is categorized; the runner stages active modules into a flat workspace for compatibility. Historical scripts are not part of the supported runner.
