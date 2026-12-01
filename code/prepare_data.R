## the data sets of the applications, from the downloaded public files (data/README.md): the
## amino-acid and kinetic data of the chemometrics group of the University of Copenhagen, and the
## Sysmex table in the supplement of Kang, Rao and Lock (2026)
## run from the top folder:
##   Rscript code/prepare_data.R <folder with amino.mat> <folder with X60t.mat and y64s.mat> <Sysmex .xlsx>
## writes data/amino.rds, data/kinetic.rds and data/hematology.rds (or into EVBTOT_DATA);
## needs the packages R.matlab and readxl

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: Rscript code/prepare_data.R <amino folder> <kinetic folder> <Sysmex xlsx>")
OUT <- Sys.getenv("EVBTOT_DATA", "data")
dir.create(OUT, showWarnings = FALSE)
mat <- function(dir, f) R.matlab::readMat(file.path(dir, f))

## amino acids: 5 samples by 201 emission by 61 excitation wavelengths
a <- mat(args[1], "amino.mat")
Y <- array(a$X, dim = as.integer(a$DimX))
em <- as.vector(a$EmAx); ex <- as.vector(a$ExAx)
# excitation from 250 nm, as in Bro (1997)
Y <- Y[, , ex >= 250, drop = FALSE]; ex <- ex[ex >= 250]
# emission below excitation + 10 nm is Rayleigh scatter, so missing
mask <- array(rep(outer(em, ex, function(e, x) e >= x + 10), each = dim(Y)[1]), dim(Y))
rows <- apply(mask, 2, any)    # drops 250-259 nm, then fully missing
Y <- Y[, rows, , drop = FALSE]; mask <- mask[, rows, , drop = FALSE]
Y <- Y / sqrt(mean(Y[mask]^2)); Y[!mask] <- NA
conc <- a$y
dimnames(conc) <- list(paste0("sample_", 1:5), c("Tryptophan", "Tyrosine", "Phenylalanine"))
saveRDS(list(Y = Y, mask = mask, conc = conc, emission = em[rows], excitation = ex), file.path(OUT, "amino.rds"))

## kinetic catecholamines: 64 measurements by 12 emission by 10 excitation by 60 times,
## with the adrenaline and noradrenaline concentrations (umol/l)
X <- mat(args[2], "X60t.mat")$X60t
y <- mat(args[2], "y64s.mat")$y64s
dimnames(y) <- list(NULL, c("Adrenaline", "Noradrenaline"))
# the 15 measurements left out in Nikolajsen et al. (2003), listed with the data
keep <- setdiff(seq_len(nrow(y)), c(7, 8, 11, 12, 28, 31, 35, 36, 45, 46, 50, 52, 55, 56, 64))
# the replicates of a solution have the same concentrations
sol <- match(paste(y[, 1], y[, 2]), unique(paste(y[, 1], y[, 2])))
saveRDS(list(X = X[keep, , , , drop = FALSE], Y = y[keep, , drop = FALSE], solution = sol[keep], id = keep),
        file.path(OUT, "kinetic.rds"))

## hematology: 18 erythrocyte indices of the 51 infant monkeys of Rao et al. (2026)
## at 2 weeks and 2, 4 and 6 months; the table also holds mothers, later ages and
## five infants measured once who are not in that cohort
ids <- c("BO21", "BO24", "BO32", "BO53", "BO66", "BO72", "BO74", "BO99", "BP03", "BP05", "BP11", "BP12",
         "BO17", "BO29", "BO30", "BO35", "BO39", "BO41", "BO44", "BO45", "BO51", "BO52", "BO54", "BO65",
         "BO68", "BO70", "BO71", "BO78", "BO79", "BO84", "BO91", "BO95", "BP02", "BP10", "BP14", "BP19",
         "BP20", "BP28", "BP30", "BP32", "BP33", "BP34", "BO10", "BP35", "BN96", "BN98", "BO04", "BO06",
         "BN91", "BN93", "BN94")
idx <- c("RBC(10^6/uL)", "HGB(g/dL)", "HCT(%)", "MCV(fL)", "MCH(pg)", "MCHC(g/dL)", "RDW-CV(%)", "RET%(%)",
         "RET#(10^6/uL)", "IRF(%)", "RET-He(pg)", "[MicroR(%)]", "[MacroR(%)]", "[RBC-He(pg)]",
         "[Delta-He(pg)]", "[HYPO-He(%)]", "[HYPER-He(%)]", "[RPI]")
h <- as.data.frame(readxl::read_excel(args[3], sheet = "Sheet1", col_types = "text"))
h <- h[h[["Infant/mom"]] == "INFANT", ]
h$id <- sub("`$", "", h[["ID#"]])                     # one ID has a stray backquote
# BO91's 2-week visit is labeled 3W
h$months <- c("3W" = 0.5, "0.5M" = 0.5, "2M" = 2, "4M" = 4, "6M" = 6, "6m" = 6)[h$age]
h <- h[h$id %in% ids & !is.na(h$months), ]
# three visits were measured more than once: the cohort data take the first record,
# except for BO95 at 2 weeks, where they take the one of 2020-06-11 (Excel day 43993)
h <- h[!(h$id == "BO95" & h$months == 0.5 & h$Date != "43993"), ]
h <- h[!duplicated(paste(h$id, h$months)), ]
ages <- c(0.5, 2, 4, 6)
Y <- array(NA_real_, c(length(ids), length(ages), length(idx)),
           list(monkey = ids, age_months = as.character(ages), hematology_index = make.names(idx)))
for (r in seq_len(nrow(h)))
  Y[h$id[r], match(h$months[r], ages), ] <- suppressWarnings(as.numeric(unlist(h[r, idx])))   # "----" is missing
saveRDS(Y, file.path(OUT, "hematology.rds"))
cat("wrote amino.rds, kinetic.rds and hematology.rds into", OUT, "\n")
