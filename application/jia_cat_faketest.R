## ============================================================================
## jia_cat_faketest.R -- end-to-end test of the three-level analysis on
## synthetic data (no registry data are needed).
##   Usage: Rscript jia_cat_faketest.R
## ============================================================================
if (file.exists("jia_d.rds") && !isTRUE(readRDS("jia_d.rds")$fake))
  stop("a REAL jia_d.rds is in this folder -- move it away before the fake test")
if (file.exists("jia_cat_d.rds") && !isTRUE(readRDS("jia_cat_d.rds")$fake))
  stop("a REAL jia_cat_d.rds is in this folder -- move it away before the fake test")

source("jia_config.R")
set.seed(626262)
n <- 400L; len <- JIA$int_months; Mj <- as.integer(JIA$M)
expit0 <- function(x) 1 / (1 + exp(-x))
FK_LEV <- list(continue = "continue", taper = "taper",
               stop_tap = "stop_taper", stop_no = "stop_no_taper")


tvc <- JIA$tv_cols
colfields <- unique(as.character(unlist(JIA[grepl("col", names(JIA))], use.names = FALSE)))
core <- c(JIA$id_col, JIA$time_col, JIA$treat_col, JIA$flare_col, JIA$lastfu_col)

rows <- list(); flare_m <- rep(NA_real_, n); lastfu_m <- rep(NA_real_, n)
v0base <- rexp(n, 1 / 36)                               # months of disease duration
for (i in 1:n) {
  st <- 2L; stroute <- 0L                               # entry state: continue
  tv <- stats::setNames(pmax(0, rnorm(length(tvc), 2, 1)), tvc)
  fl <- NA_real_; lfu <- Mj * len
  for (k in 0:(Mj - 1)) {
    skip <- (k > 0) && (runif(1) < .05)
    if (!skip) {
      dec <- if (st == 2L)      sample(c("c", "t", "s"), 1, prob = c(.62, .23, .15))
             else if (st == 1L) sample(c("t", "c", "s"), 1, prob = c(.60, .12, .28))
             else "s"                                   # stop is absorbing
      decs <- switch(dec, c = FK_LEV$continue, t = FK_LEV$taper,
                     s = if (st == 1L || (st == 0L && stroute == 1L)) FK_LEV$stop_tap else FK_LEV$stop_no)
      if (dec == "s" && st > 0L) stroute <- st          
      r <- stats::setNames(list(i, k * len + runif(1, 0, 1.5), decs), core[1:3])
      for (z in tvc) r[[z]] <- tv[[z]]
      rows[[length(rows) + 1]] <- as.data.frame(r, check.names = FALSE)
      st <- switch(dec, c = 2L, t = 1L, s = 0L)
    }
    ## interval (k, k+1]: flare, then drop-out (failure precedes drop-out)
    lamT <- expit0(-2.9 + 0.12 * tv[[1]] + c(1.1, 0.45, 0)[st + 1])
    if (runif(1) < lamT) { fl <- k * len + runif(1, .5, len - .5); break }
    if (runif(1) < expit0(-2.7 + 0.05 * tv[[1]])) { lfu <- k * len + runif(1, .5, len - .5); break }
    for (z in tvc) tv[[z]] <- pmax(0, 0.8 * tv[[z]] + c(.5, .2, 0)[st + 1] + rnorm(1, 0, .4))
  }
  flare_m[i] <- fl; lastfu_m[i] <- if (is.na(fl)) lfu else max(lfu, fl)
}
fake <- do.call(rbind, rows)
fake[[JIA$flare_col]]  <- flare_m[fake[[JIA$id_col]]]
fake[[JIA$lastfu_col]] <- lastfu_m[fake[[JIA$id_col]]]
fake[[JIA$v0_col]]     <- v0base[fake[[JIA$id_col]]]

for (z in setdiff(colfields, names(fake))) fake[[z]] <- round(abs(rnorm(nrow(fake), 10, 4)), 1)
saveRDS(fake, "jia_cat_fake_analytic.rds")
cat(sprintf("fake analytic file: %d subjects, %d visit rows, %d flares; levels: %s\n",
            n, nrow(fake), sum(!is.na(flare_m)),
            paste(names(table(fake[[JIA$treat_col]])), collapse = ", ")))


JIA$input_file <- "jia_cat_fake_analytic.rds"
JIA$S <- 25L
JIA$treat_levels_one  <- c(FK_LEV$continue, FK_LEV$taper)
JIA$treat_levels_zero <- c(FK_LEV$stop_no, FK_LEV$stop_tap)
JIA_OVERRIDE <- TRUE                                     # jia_prepare.R then uses the JIA object set above
source("jia_prepare.R")                                  
d <- readRDS("jia_d.rds"); d$fake <- TRUE; saveRDS(d, "jia_d.rds")

if (exists("JIA_CAT")) rm(JIA_CAT)
source("jia_cat_config.R")                            
JIA_CAT$S <- 25L
source("jia_cat_prepare.R")                            
dc <- readRDS("jia_cat_d.rds"); dc$fake <- TRUE; saveRDS(dc, "jia_cat_d.rds")

JIA_CAT_ARGS <- c("jia_cat_d.rds", "faketest")
source("jia_cat_analysis.R")

res <- readRDS("jia_cat_results_faketest.rds")
stopifnot(all(is.finite(res$point$psi)), all(is.finite(res$point$tau)), res$nfail <= 2)
cat("\n================ JIA-CAT FAKETEST PASSED ================\n")
cat(sprintf("tau_1(M) = %.4f, tau_2(M) = %.4f  (sanity direction: both NEGATIVE,\n",
            res$point$tau[1, M], res$point$tau[2, M]))
cat("|tau_2| > |tau_1| expected here; n=400, S=25 -> direction check only).\n")
cat("The consistency checks in jia_cat_prepare.R passed against jia_prepare.R.\n")
cat("DELETE jia_d.rds, jia_cat_d.rds and jia_cat_fake_analytic.rds before the real run.\n")

