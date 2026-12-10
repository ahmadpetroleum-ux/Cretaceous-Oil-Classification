# Computational methods

The reconstructed workflow uses 24 samples, 15 biomarker indices and 87 positive HRGC ratios. HRGC ratios are natural-log transformed once; each feature is standardized. Integrated blocks are scaled by the inverse square root of their feature count. Weight sensitivity uses square-root weights for the two blocks. PCA uses two or three components. GMM uses tied covariance, 40 initializations, regularization 1e-4 and seed 42; BIC selects K from 1–4. Spectral clustering uses RBF affinities with bandwidth factors 0.25, 0.5, 1, 2 and 4, cluster QR and K=3 or 4.

Primary GMM leave-one-out (LOO) recomputes preprocessing and PCA and reselects K; weighting LOO retains the full-data selected K for each weight (0–100%, increments of 5%). Spectral LOO covers 60 configurations. Saved record counts are 144, 1008 and 1440 respectively.

The Bayesian model is a finite mixture with uniform prior on K=1–5, symmetric Dirichlet parameter 1 and normal-inverse-Wishart prior (kappa=0.25, nu=d+4, scale=(nu-d-1)*c*diag(sample PC variances)). Collapsed Gibbs sampling uses randomized scan order and seeds 1000–1003. Each chain has 10,600 sweeps, burn-in 600 and thinning 2. Fifteen settings contain 60 chains and 300,000 retained draws. Posterior co-membership is label invariant; exact recovery additionally excludes all non-group members.

Consensus weights GMM and spectral methods equally within each input and weights the three inputs equally in the overall matrix. Reservoir diagonals exclude self-pairs. Reservoir labels are metadata, not clustering inputs.

These settings describe the reconstructed implementation; original historical settings have not all been recovered.
