# An Instrumental Variables-Like Framework to Unite Spatial Confounding Methods

Code for the simulation study and data application of the paper.

```
R/                  shared functions
  basis_construction.R   thin plate spline and graph Laplacian spatial bases
  basis_selection.R      sequential stability rule (max-t) and ensemble estimator
  truncated_effect.R     doubly robust estimator of the truncated exposure effect
                         (adapted from npcausal::ctseff, Kennedy et al. 2017),
                         with a cross-fitted version
simulation/         simulation study (Section 5 and Supplementary Section S4)
data_application/   PM2.5 and mortality application (Section 6 and Supplementary Section S5)
```

See `simulation/README.md` for how to reproduce the simulation results, tables
and figures, and `data_application/README.md` for the data application. The
Medicare data used in the data application are not publicly available. The
analysis was run in Harvard University's Regulated Data Environment (ReD).

## Paper figures and tables

Numbering follows the arXiv version (supplement numbered S1, S2, ...).

| In the paper | Script | Output |
|---|---|---|
| Table 2 (RMSE) | `simulation/make_manuscript_tables.R` | `simulation/tables/manuscript_main_rmse.tex` |
| Figure 2 (estimates vs k, Mechanisms 1-2) | `simulation/plot_trajectories.R main` | `simulation/images/sensitivity_selection_main_print.pdf` |
| Figure 3 (exposure decomposition maps) | `data_application/4_make_maps.R` | `data_application/images/exposure_decomposition_maps_print.pdf` |
| Figure 4 (data application estimates) | `data_application/3_make_figures.R` | `data_application/images/da_estimates_across_cutoffs.pdf` |
| Figure S2 (confounding mechanisms) | `simulation/make_decomp.R` | `simulation/images/all-decomp.jpeg` |
| Tables S5-S7 (bias, RMSE, coverage, width; IV estimator variants) | `simulation/make_manuscript_tables.R` | `simulation/tables/manuscript_{bias_rmse,coverage_width,iv_variants}.tex` |
| Figure S3 (estimates vs k, all mechanisms) | `simulation/plot_trajectories.R supp` | `simulation/images/sensitivity_selection_print.pdf` |
| Figure S4 (ensemble weights) | `simulation/plot_weights.R` | `simulation/images/nngls_weights_print.pdf` |
| Tables S8-S9 (sensitivity to τ and cross-fitting) | `simulation/make_sensitivity_tables.R` | `simulation/tables/manuscript_sens_{tau,xfit}.tex` |
| Figure S5 (estimates vs k, data application) | `data_application/3_make_figures.R` | `data_application/images/da_trajectory_all_cutoffs.pdf` |

## R packages

sf, dplyr, ggplot2, mgcv, RSpectra, Matrix, SuperLearner (with gam and earth),
nnls, KernSmooth and RANN. The figures also use RColorBrewer, scales and ggh4x,
and the data application also uses readr, stringr, xtable, here and gridExtra.

## Citation

```bibtex
@article{woodward2024instrumental,
  title   = {An Instrumental Variables Framework to Unite Spatial Confounding Methods},
  author  = {Woodward, Sophie M. and Tec, Mauricio and Dominici, Francesca},
  journal = {arXiv preprint arXiv:2411.10381},
  year    = {2024},
  url     = {https://arxiv.org/abs/2411.10381}
}
```

### Acknowledgements
The computations in this paper were run on the FASRC Cannon cluster, supported by the FAS Division of Science Research Computing Group at Harvard University, as well as the Regulated Data (ReD) Environment, operated by Harvard University Information Technology and supported by the Office of the Vice Provost for Research at Harvard University.

The exposure, confounders, and mortality data used in the data application were adapted from:
[X. Wu, D. Braun, J. Schwartz, M. A. Kioumourtzoglou, F. Dominici, Evaluating the impact of long-term exposure to fine particulate matter on mortality among the elderly. Sci. Adv. 6, eaba5692 (2020).](https://www.science.org/doi/full/10.1126/sciadv.aba5692). We would like to thank the authors for sharing the data.

### Contact us
If you have any questions, please contact us at [swoodward@g.harvard.edu](mailto:swoodward@g.harvard.edu) or [fdominic@hsph.harvard.edu](mailto:fdominic@hsph.harvard.edu).
