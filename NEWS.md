# evbtot 0.4.0

- Provides `evbtot()` for CP tensor-on-tensor regression, factorization, and imputation at a fixed working rank, with empirical-Bayes prior scales for every component and closed-form updates.
- `evbtot()` uses the settings of the article by default, as `evbtot_auto()` does: at most 5000 iterations, `tol = 1e-6`, the scales held fixed for the first 5 iterations, and the masked updates for factorization with missing entries.
- Provides `evbtot_auto()`, which selects the rank by backward deletion from a generous working rank.
- Imputes missing entries with masked updates on the observed entries, after a short refilling stage.
- Starts every fit from a tournament search (`tournament_start()`); the fast engines give the same fit as the reference engine.
- Collects the algorithm settings in `evbtot_control()`.
- Adds the comparison methods `tot_ls()`, `tot_ridge()`, `cp_als()`, `als_em()`, and `cp_als_em()`.
