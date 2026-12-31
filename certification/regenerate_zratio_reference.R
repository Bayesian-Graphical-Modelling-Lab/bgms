# tests/testthat/fixtures/zratio_reference.rds is the reference of the engine
# tests in tests/testthat/test-zratio-engine.R. For four prior settings it
# holds the tables the engine reads (addc6, psi0, tg, ihat, ghat, wt), four
# graphs, and in `evals` the log ratios the engine returns for every pair of
# variables of every graph.
#
# The tables are input to the engine and this script does not change them.
# They come from the calculation of the constants the package had up to commit
# 0df30d6e, on its fixed frequency grid of 801 points. At that commit
# zratio_constants() returns the tables of cells 1 and 4 exactly; cells 2 and
# 3 have an interaction scale of 2 and are not in the standardized frame of
# zratio_constants(). The current zratio_constants() uses another frequency
# grid and does not return these tables. The engine tests do not depend on
# that: they pass the stored tables to the engine and expect the stored log
# ratios.
#
# Usage, from the repo root:
#   Rscript certification/regenerate_zratio_reference.R --check
#   Rscript certification/regenerate_zratio_reference.R --write
#
# --check evaluates the engine on the stored tables and reports the largest
# difference from the stored log ratios. --write also stores the log ratios of
# the current engine, for use after a deliberate change to the engine.
#
# To rebuild the tables of cells 1 and 4 with the earlier calculation, check
# out commit 0df30d6e and run the version of this script at that commit.

suppressMessages(devtools::load_all(".", quiet = TRUE))

fixture_path = "tests/testthat/fixtures/zratio_reference.rds"

args = commandArgs(trailingOnly = TRUE)
do_write = "--write" %in% args
if(!do_write && !("--check" %in% args)) {
  stop("pass --check or --write", call. = FALSE)
}

fx = readRDS(fixture_path)
for(i in seq_along(fx)) {
  cl = fx[[i]]
  # The engine reads the first six constants. The engine test also passes the
  # two longer vectors and expects the same log ratios.
  addc13 = c(cl$addc6, cl$fc_coef, 1)
  addc23 = c(addc13, cl$hull)
  worst = 0
  for(gn in names(cl$graphs)) {
    g = cl$graphs[[gn]]
    eu = which(upper.tri(g), arr.ind = TRUE)
    edges = cbind(eu[, 1], eu[, 2])
    for(variant in c("base", "direct", "clamp")) {
      addc = switch(variant,
        base = cl$addc6,
        direct = addc13,
        clamp = addc23
      )
      res = bgms:::test_zratio_eval(
        g, edges, addc, cl$tg, cl$ihat, cl$ghat, cl$wt, cl$psi0
      )
      # As in the engine test, every variant is compared with the stored log
      # ratios of the six constants.
      ref = cl$evals[[paste(gn, "base", sep = "_")]]
      worst = max(worst, abs(as.numeric(res$log_zratio) - as.numeric(ref)))
      fx[[i]]$evals[[paste(gn, variant, sep = "_")]] = as.numeric(res$log_zratio)
    }
  }
  cat(sprintf(
    "cell %d (delta = %.6g, sigma = %g, beta = %g): largest difference %.3g\n",
    i, cl$delta, cl$sigma, cl$beta, worst
  ))
}

if(do_write) {
  saveRDS(fx, fixture_path, version = 2)
  cat("log ratios written to", fixture_path, "\n")
}
