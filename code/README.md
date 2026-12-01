# Code for the article

Scripts for the simulations and applications of Zhang and Lock, "Empirical Variational Bayes for
Tensor Regression, Factorization, and Imputation". They call the R package at the top of this
repository: install it first (`R CMD INSTALL .` from the top folder), then run the scripts from there.

- `functions.R`: data generators and methods shared by the simulation scripts.
- `sim_main.R`: every method on the simulated data sets of Section 4 (settings R1, R2, R3, F, M and
  MF, eight SNRs, 100 replicates).
- `sim_search.R`: backward deletion against a search over ranks 1 to 6 (online Appendix C.3).
- `sim_time.R`: computing time against the size of the data (online Appendix B.2).
- `prepare_data.R`: the data sets of the applications, made from the downloaded public files.
- `app_functions.R`: functions shared by the application scripts.
- `app_hematology.R`, `app_kinetic.R`, `app_amino.R`: the hematology data (Section 5.1), the kinetic
  catecholamine regression (Section 5.2), and the amino-acid data (online Appendix D.3).
- `CollectResults.R`: every number of the article from the result files, with a check for each
  claim made in words, and the rows of the tables.
- `figures.R`: the figures.

The simulation and application scripts run one task at a time, `Rscript code/sim_main.R <task> <out
dir>`, and `Rscript code/sim_main.R merge <out dir>` combines the task files; the number of tasks is
in the first lines of each script. A task takes seconds to a few hours, so the full runs need a
cluster, for example with Slurm:

```
sbatch --array=1-6400 --wrap 'Rscript code/sim_main.R $SLURM_ARRAY_TASK_ID out'
```

`CollectResults.R` and `figures.R` read the merged files from `results/` (or the folder named by
`EVBTOT_RESULTS`) and take about a minute. The simulation scripts generate their own data. The
application scripts read the data files that `prepare_data.R` writes to `data/` (or to the folder
named by `EVBTOT_DATA`): the amino-acid data of Bro (1997) and the kinetic catecholamine data of
Nikolajsen et al. (2003), both distributed by the chemometrics group of the University of
Copenhagen, and the hematology data of Rao et al. (2026). Its first lines give the files it needs.
Result and data files are not part of this repository.
