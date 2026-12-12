## ============================================================================
## jia_faketest.R -- end-to-end test of the primary analysis on synthetic
## data (no registry data are needed). The synthetic analytic file is built
## from the column names and treatment levels of jia_config.R, so the test
## follows the configuration.
##   Usage: Rscript jia_faketest.R      (in a folder without real data files)
## ============================================================================
if (file.exists("jia_d.rds") && !isTRUE(readRDS("jia_d.rds")$fake))
  stop("a REAL jia_d.rds is in this folder -- move it away before the fake test")

source("jia_config.R")
set.seed(424242)
n <- 400L; len <- JIA$int_months; Mj <- as.integer(JIA$M)
expit0 <- function(x) 1 / (1 + exp(-x))
lev_on  <- JIA$treat_levels_one                          # A = 1 (still on drug)
lev_off <- JIA$treat_levels_zero                         # A = 0 (stopped)
p_lev   <- c(rep(.80 / length(lev_on), length(lev_on)), rep(.20 / length(lev_off), length(lev_off)))

tvc <- JIA$tv_cols
colfields <- unique(as.character(unlist(JIA[grepl("col", names(JIA))], use.names = FALSE)))
core <- c(JIA$id_col, JIA$time_col, JIA$treat_col, JIA$flare_col, JIA$lastfu_col)

rows <- list(); flare_m <- rep(NA_real_, n); lastfu_m <- rep(NA_real_, n)
v0base <- rexp(n, 1 / 36)                                # months of disease duration
for (i in 1:n) {
  on <- 1L                                               # entry state: on drug
  tv <- stats::setNames(pmax(0, rnorm(length(tvc), 2, 1)), tvc)
  fl <- NA_real_; lfu <- Mj * len
  for (k in 0:(Mj - 1)) {
    skip <- (k > 0) && (runif(1) < .05)                  # no record in this window
    if (!skip) {
      dec <- if (on == 1L) sample(c(lev_on, lev_off), 1, prob = p_lev) else lev_off[1]   # stop is absorbing
      r <- stats::setNames(list(i, k * len + runif(1, 0, 1.5), dec), core[1:3])
      for (z in tvc) r[[z]] <- tv[[z]]
      rows[[length(rows) + 1]] <- as.data.frame(r, check.names = FALSE)
      on <- as.integer(dec %in% lev_on)
    }
    ## interval (k, k+1]: flare, then drop-out (failure precedes drop-out)
    lamT <- expit0(-2.9 + 0.12 * tv[[1]] + 1.1 * (on == 0L))
    if (runif(1) < lamT) { fl <- k * len + runif(1, .5, len - .5); break }
    if (runif(1) < expit0(-2.7 + 0.05 * tv[[1]])) { lfu <- k * len + runif(1, .5, len - .5); break }
    for (z in tvc) tv[[z]] <- pmax(0, 0.8 * tv[[z]] + (if (on == 1L) 0 else .5) + rnorm(1, 0, .4))
  }
  flare_m[i] <- fl; lastfu_m[i] <- if (is.na(fl)) lfu else max(lfu, fl)
}
fake <- do.call(rbind, rows)
fake[[JIA$flare_col]]  <- flare_m[fake[[JIA$id_col]]]
fake[[JIA$lastfu_col]] <- lastfu_m[fake[[JIA$id_col]]]
fake[[JIA$v0_col]]     <- v0base[fake[[JIA$id_col]]]
for (z in setdiff(colfields, names(fake))) fake[[z]] <- round(abs(rnorm(nrow(fake), 10, 4)), 1)
saveRDS(fake, "jia_fake_analytic.rds")
cat(sprintf("fake analytic file: %d subjects, %d visit rows, %d flares, %d dropouts\n",
            n, nrow(fake), sum(!is.na(flare_m)), sum(is.na(flare_m) & lastfu_m < Mj * len)))

## ---- drive prepare + analysis with the overridden config -----------------------
JIA$input_file <- "jia_fake_analytic.rds"
JIA$S <- 25L
JIA_OVERRIDE <- TRUE
source("jia_prepare.R")
d <- readRDS("jia_d.rds"); d$fake <- TRUE; saveRDS(d, "jia_d.rds")

JIA_ARGS <- c("jia_d.rds", "faketest")
JIA_OVERRIDE <- TRUE
source("jia_analysis.R")

res <- readRDS("jia_results_faketest.rds")
stopifnot(all(is.finite(res$point$psi)), all(is.finite(res$point$tau)), res$nfail <= 2)
cat("\n================ FAKETEST PASSED ================\n")
cat(sprintf("tau-hat(M) = %.4f  (sanity direction: expected NEGATIVE here; with n=400,\n", res$point$tau[M]))
cat("S=25 this is a direction check only). Files produced: jia_d.rds (FAKE),\n")
cat("jia_audit.txt, jia_results_faketest.{rds,txt}.\n")
cat("DELETE jia_d.rds and jia_fake_analytic.rds before preparing the real data,\n")
cat("and start a FRESH R process (Rscript) for every real run.\n")
rm(JIA, JIA_ARGS); if (exists("JIA_OVERRIDE")) rm(JIA_OVERRIDE)
