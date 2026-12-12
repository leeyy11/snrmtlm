## ============================================================================
## jia_run.R -- local driver for the primary analysis: runs jia_prepare.R and
## jia_analysis.R in fresh R processes (and jia_build_analytic.R first when
## called with the argument "build").
##   Usage: Rscript jia_run.R [build]
## ============================================================================
args  <- commandArgs(trailingOnly = TRUE)
build <- isTRUE(get0("BUILD", ifnotfound = FALSE)) || (length(args) && args[1] == "build")
need  <- c("obs_pipeline.R", "jia_config.R", "jia_prepare.R", "jia_adapter.R", "jia_analysis.R")
miss  <- need[!file.exists(need)]
if (length(miss)) stop("not in the JIA folder? missing: ", paste(miss, collapse = ", "),
                       "\n  (RStudio: Session > Set Working Directory > To Source File Location)")
rs  <- file.path(R.home("bin"), "Rscript")              
run <- function(script) {
  cat(sprintf("\n>>> %s  [fresh R process]\n", script))
  st <- system2(rs, script)
  if (st != 0) stop("step failed: ", script, " (exit ", st, ") -- see the messages above")
}
if (build) run("jia_build_analytic.R")
run("jia_prepare.R")
writeLines('d <- readRDS("jia_d.rds"); cat(sprintf("d check: M=%d x %d mo | n=%d | built %s\\n", d$M, d$int_months, d$n, format(d$made)))',
           "jia_dcheck_tmp.R")
run("jia_dcheck_tmp.R"); unlink("jia_dcheck_tmp.R")
run("jia_analysis.R")
cat("\nprimary run complete: jia_results.txt / jia_results.rds\n")
