# Simulation

Code for the simulation study (Section 5 and Supplementary Section S4): 5
confounding mechanisms × 2 outcome models, 1000 datasets of n = 1000 each. The
data-generating process is described at the top of `funcs.R`.

IV-TPS and IV-GL use the sequential stability rule with a max-t critical value
(α = 0.20, τ = 0.5) and report the ensemble estimator (nonnegative GLS weights
over the accepted set; `../R/basis_selection.R`). 

Run every command from `simulation/`.

| Step | Command | Output |
|---|---|---|
| **1. Fixed inputs** (spatial surfaces) | `Rscript preprocessing.R` | `sim.rds` |
| **2. Simulation** | `bash submit_jobs.sh final 1000 linear,tanh 0.5 noniv,ivtps,ivgl LS,MS,twoU,coordnoise,stateJump 250` | `results_final/` |
| **3. Sensitivity runs** (Mechanism 1, linear outcome: cross-fitting, τ = 0.25 and 0.75) | `bash submit_sensitivity.sh` | `results_sens_xfit/`, `results_sens_tau0.25/`, `results_sens_tau0.75/` |
| **4. Tables** | `Rscript make_manuscript_tables.R` | `tables/manuscript_main_rmse.tex` (Table 2), `tables/manuscript_bias_rmse.tex` (Table S5), `tables/manuscript_coverage_width.tex` (Table S6), `tables/manuscript_iv_variants.tex` (Table S7), `tables/manuscript_summary.csv` |
| **5. Sensitivity tables** | `Rscript make_sensitivity_tables.R` | `tables/manuscript_sens_tau.tex` (Table S8), `tables/manuscript_sens_xfit.tex` (Table S9) |
| **6. Estimates as k varies** | `Rscript plot_trajectories.R main` and `Rscript plot_trajectories.R supp` | `images/sensitivity_selection_main_print.pdf` (Figure 2), `images/sensitivity_selection_print.pdf` (Figure S3) |
| **7. Ensemble weights** | `Rscript plot_weights.R` | `images/nngls_weights_print.pdf` (Figure S4) |
| **8. Maps of the confounding mechanisms** | `Rscript make_decomp.R` | `images/all-decomp.jpeg` (Figure S2) |
