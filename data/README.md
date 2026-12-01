# Application data

This folder holds the three R files that the application scripts read (the scripts look here, or
in the folder named by the environment variable EVBTOT_DATA). They were made from the public files
below by

```
Rscript code/prepare_data.R <folder with amino.mat> <folder with X60t.mat and y64s.mat> <Sysmex .xlsx>
```

which needs the R packages R.matlab and readxl and writes the same three files again.

**Amino-acid fluorescence** (`amino.rds`). Five samples of tryptophan, tyrosine and phenylalanine
by emission (260 to 450 nm) by excitation (250 to 300 nm), a 5 x 191 x 51 array `Y` divided by the
root mean square of its observed entries, with the entries of Rayleigh scatter (emission below
excitation plus 10 nm) missing (`NA`, and `FALSE` in `mask`); the known concentrations `conc` and
the wavelengths `emission` and `excitation` (online Appendix D.3). The component matching of
Appendix D.3 also needs a three-component reference fit, which `Rscript code/app_amino.R reference`
writes to `results/amino_reference.rds`.
Source: "Amino acid fluorescence", https://ucphchemometrics.com/datasets/ (chemometrics group,
University of Copenhagen). Reference: Bro, R. (1997), PARAFAC. Tutorial and applications,
Chemometrics and Intelligent Laboratory Systems, 38, 149-171.

**Kinetic catecholamines** (`kinetic.rds`). The 49 measurements that remain after the 15
exclusions of the original study, as a 49 x 12 x 10 x 60 array `X` (emission, excitation, time),
the adrenaline and noradrenaline concentrations `Y` (umol/l), the solution of each measurement
`solution` (27 solutions) and its number `id` among the 64 measurements (online Appendix D.2).
Source: "Kinetic fluorescence", https://ucphchemometrics.com/datasets/ (files X60t.mat and
y64s.mat). Reference: Nikolajsen, R. P. H., Booksh, K. S., Hansen, A. M. and Bro, R. (2003),
Quantifying catecholamines using multi-way kinetic modelling, Analytica Chimica Acta, 475, 137-150.

**Hematology** (`hematology.rds`). 18 erythrocyte indices of the 51 infant rhesus monkeys of Rao
et al. (2026) at 2 weeks and 2, 4 and 6 months, a 51 x 4 x 18 array with missed visits and missing
values as `NA` (497 of 3672 entries; Section 5.1).
Source: the table `Sysmex Data (2-14-24) (1).xlsx` in `Code_and_data.zip` of Kang, Z., Rao, R. B.
and Lock, E. F. (2026), Multiple Linked Tensor Factorization, supplementary material,
https://doi.org/10.6084/m9.figshare.32608795, licensed under CC BY 4.0
(https://creativecommons.org/licenses/by/4.0/). Changes: only the infants of the cohort, the visits
up to 6 months and the 18 indices are kept, and one mistyped ID, one visit label and three repeated
measurements are resolved as described in code/prepare_data.R. Reference: Rao, R. B. et al. (2026),
Journal of Nutrition, 156, 101642.
