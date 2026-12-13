# Result files

One row per fit (or per data set, mask or fold), as the scripts in code/ write them. Errors are
relative squared errors (`error`, `err`, `rse_hidden`, `rse`, `obs_rse`) or mean squared errors of the
standardized concentrations (`test_smse`, `smse`); `eff_rank` counts the components above 1% of the
largest amplitude and `selected_rank` the components that backward deletion kept; times are seconds.

- sim_main.csv (code/sim_main.R): every fit of the simulation of Section 4. ELBO, the score of the
  model without components (`null_elbo`, deletion rows) and the share of the three smallest
  amplitudes (`tail3`) are empty where they are not available. EVB3_FILL, EVB6_FILL and
  AUTO_FILL are the refilling updates with missing entries.
- sim_search.csv (code/sim_search.R): deletion against the searches over ranks, paired by data set,
  at the end of each round and within shares of the time budget.
- sim_time.csv (code/sim_time.R): seconds per iteration and per fit against the size of the data.
- amino_fixed.csv, amino_auto.csv, amino_rank10_loadings.csv (code/app_amino.R): fixed ranks 1-10,
  deletion from working ranks 10, 20 and 30, and the loadings of the rank-10 fits.
- hematology.csv, hematology_cv.csv, hematology_del.csv, hematology_cap.csv (code/app_hematology.R):
  errors on the hidden entries of each fit (never the measurements themselves), with their sums of
  squares so that the fits of a pattern can be pooled: the fixed ranks 1-20, the baselines and
  deletion from 20; the ranks chosen from 1-20 by inner folds (`partition` 1, and 2-5 for four other
  partitions of the training visits); deletion from 10; ALS-EM at ranks 2-12 and deletion from 20
  with a cap of 30000 iterations.
- kinetic_fit.csv, kinetic_cv.csv, kinetic_auto.csv, kinetic_npls.csv, kinetic_comp.csv,
  kinetic_components_loadings.csv (code/app_kinetic.R): the fixed ranks, the inner folds, deletion,
  N-PLS, and the components of the fits to all 49 measurements.
- numbers.csv (code/CollectResults.R): every number of the article.
