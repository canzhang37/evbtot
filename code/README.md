# Reproducing the article

Scripts for Zhang and Lock, "Empirical Variational Bayes for Tensor Regression, Factorization, and
Imputation". Install the package first (`R CMD INSTALL .` from the top folder, or
`remotes::install_github("canzhang37/evbtot")`), then run every script from the top folder.

## Every number and figure, from the stored results (about a minute)

```
Rscript code/CollectResults.R   # every number of the article, with a check for each claim in words
Rscript code/figures.R          # the figures, written to figures/
```

## Rerunning the studies

Each script runs one task at a time. Run all tasks, then merge them into the result files:

```
Rscript code/sim_main.R 1 out        # task 1, written to out/
Rscript code/sim_main.R merge out    # after all tasks
```

| Script | Tasks | Result files | In the article |
|---|---|---|---|
| `sim_main.R` | 6400 | `sim_main.csv` | Section 4 |
| `sim_search.R` | 800 | `sim_search.csv` | online Appendix C.3 |
| `sim_time.R` | 60 | `sim_time.csv` | online Appendix B.2 |
| `app_hematology.R` | 155 | `hematology*.csv` | Section 5.1, online Appendix D.1 |
| `app_kinetic.R` | 650 | `kinetic*.csv` | Section 5.2, online Appendix D.2 |
| `app_amino.R` | 25 | `amino*.csv` | online Appendix D.3 |

Run the `cv` tasks of `app_kinetic.R` before its `ridge` tasks, and `Rscript code/app_amino.R
reference` before the amino-acid tasks. A task takes seconds to a few hours, so the full runs need a
cluster, for example with Slurm:

```
sbatch --array=1-6400 --wrap 'Rscript code/sim_main.R $SLURM_ARRAY_TASK_ID out'
```

The files in `results/` were computed on the cluster of the Minnesota Supercomputing Institute
(R 4.4.2, one core per task).

## Data

The simulations generate their own data. The applications read the three files in `data/`, whose
sources, terms and contents are in `data/README.md`. `code/prepare_data.R` makes them again from the
public downloads.

## Functions

The scripts call `evbtot_auto()` (backward deletion from a working rank), `evbtot()` (a fixed rank)
and `tournament_start()` (the initialization), and the comparison methods `tot_ls()`, `tot_ridge()`,
`cp_als()` and `cp_als_em()`. For your own data, start with the README at the top of the repository.
