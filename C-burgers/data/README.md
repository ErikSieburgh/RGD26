# Base-case data

Files `base_noise1pct_r0.csv` … `base_noise1pct_r4.csv`, columns `t,x,u`.

- 2,000 points, uniformly random in x ∈ [−1, 1], t ∈ [0, 1] (the same points in all 5 files)
- Gaussian noise with σ = 1% of the standard deviation of u (σ ≈ 0.0062); a different noise realisation in each file
- True viscosity ν = 0.01/π ≈ 0.0031831
- Generated from the exact (Cole–Hopf) solution, cross-checked against a fine finite-difference solution

Details in `meta.json`. Twist data (with model error) go in this folder too, with a
`README` note on how they were generated.
