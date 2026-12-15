# Data application: PM2.5 and all-cause mortality

The exposure is the 2001-2010 average of fine particulate matter (PM2.5) at the
ZIP code level, and the outcome is the all-cause mortality rate among Medicare
enrollees aged 65+ over 2011-2016 (n = 33,254 ZIP codes; adapted from Wu et
al., 2020). The Medicare data are not publicly available. The analysis was run
in Harvard University's Regulated Data Environment (ReD).

Run from `data_application/`:

1. `0_preprocessing.R`: merges exposure, confounders and outcomes and builds
   the thin plate spline and graph Laplacian bases.
2. `1_fit_nuisance.R`: fits the nuisance models for every method and cutoff.
3. `2_estimate.R`: estimates, sequential stability rule and ensemble estimator
   from the saved fits.
4. `3_make_figures.R`: estimates across cutoffs and estimates as k varies.
5. `4_make_maps.R`: maps of the exposure and its estimated instrumental and
   non-instrumental variation.
