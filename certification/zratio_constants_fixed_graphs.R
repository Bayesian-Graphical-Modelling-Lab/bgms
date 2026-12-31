# Checks of the approximated ratio of normalizing constants at Gamma shape 1
# that do not go through the constants one by one:
#   graphs  the approximated log ratio for the pair (1, 2) of five small
#           graphs against a Monte Carlo reference that uses nothing from the
#           package
#   draws   the mean edge indicator in draws from the prior with 12 variables,
#           which is 0.3 under the Bernoulli(0.3) edge prior when the ratio is
#           exact, and the seconds of the first call, which builds the
#           constants
# The results are stored under a label in
# certification/zratio_constants_fixed_graphs.rds, so that runs with builds of
# two commits sit side by side. The stored labels are the commits of the two
# builds: "0df30d6e", with the constants on fixed grids, and "9aad4242" of pull
# request #243, with the numerical integration of R/zratio_tables.R.
#
# Usage, from the repo root:
#   Rscript certification/zratio_constants_fixed_graphs.R --label=<commit> \
#     [--lib=<library with the build>]
#
# Reference. In the standardized frame Z(G) = E[det(K)^delta 1(K positive
# definite)], with the diagonal of K independent Gamma(shape, eta), the entries
# on the edges of G independent draws from the interaction prior with scale 1,
# and zeros elsewhere. The ratio for the pair (1, 2) is Z(G without the edge) /
# Z(G with the edge). Both are means over the same draws; the standard error
# comes from 40 batches.

opt = function(name, default) {
  a = grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE)
  if(length(a) == 0L) default else sub(paste0("^--", name, "="), "", a[1])
}
label = opt("label", NULL)
if(is.null(label)) stop("pass --label=<name of the build>", call. = FALSE)
suppressMessages(library(bgms, lib.loc = opt("lib", NULL)))
options(
  bgms.verbose = FALSE, bgms.correction_table_cache = FALSE,
  bgms.prior_normalizing_ratio_cores = 1, width = 150
)

# det(K)^delta for positive definite K, 0 otherwise; K is an n x p x p array.
tilt = function(k, delta) {
  p = dim(k)[2]
  ok = rep(TRUE, dim(k)[1])
  log_det = 0
  for(a in seq_len(p)) {
    piv = k[, a, a]
    ok = ok & piv > 0
    piv[!ok] = 1
    log_det = log_det + log(piv)
    for(b in seq_len(p)[-seq_len(a)]) {
      f = k[, b, a] / piv
      for(cc in b:p) {
        k[, b, cc] = k[, b, cc] - f * k[, a, cc]
        k[, cc, b] = k[, b, cc]
      }
    }
  }
  ifelse(ok, exp(delta * log_det), 0)
}

reference = function(g, delta, eta, slab, shape = 1, n = 2e5, batches = 40) {
  p = nrow(g)
  edges = which(upper.tri(g) & g == 1, arr.ind = TRUE)
  edges = edges[!(edges[, 1] == 1 & edges[, 2] == 2), , drop = FALSE]
  out = t(vapply(seq_len(batches), function(b) {
    k = array(0, c(n, p, p))
    for(a in seq_len(p)) k[, a, a] = rgamma(n, shape, eta)
    for(e in seq_len(nrow(edges))) {
      v = if(slab == "cauchy") rcauchy(n) else rnorm(n)
      k[, edges[e, 1], edges[e, 2]] = v
      k[, edges[e, 2], edges[e, 1]] = v
    }
    absent = mean(tilt(k, delta))
    v = if(slab == "cauchy") rcauchy(n) else rnorm(n)
    k[, 1, 2] = v
    k[, 2, 1] = v
    c(absent, mean(tilt(k, delta)))
  }, numeric(2)))
  m = colMeans(out)
  # Delta method for the log of a ratio of two means, with their covariance.
  rel = out / rep(m, each = batches)
  c(log(m[1] / m[2]), sd(rel[, 1] - rel[, 2]) / sqrt(batches))
}

graph = function(p, edges) {
  g = matrix(0L, p, p)
  diag(g) = 1L
  for(e in edges) {
    g[e[1], e[2]] = 1L
    g[e[2], e[1]] = 1L
  }
  g
}
graphs = list(
  "no neighbours" = graph(2, list()),
  "one shared neighbour" = graph(3, list(c(1, 3), c(2, 3))),
  "two shared neighbours" = graph(4, list(c(1, 3), c(2, 3), c(1, 4), c(2, 4))),
  "two connected shared neighbours" =
    graph(4, list(c(1, 3), c(2, 3), c(1, 4), c(2, 4), c(3, 4))),
  "bridge" = graph(4, list(c(1, 3), c(3, 4), c(2, 4)))
)

set.seed(20261230)
delta = 0.5 * log(6)
rows = list()
for(slab in c("normal", "cauchy")) {
  for(eta in c(1, 0.25)) {
    zc = suppressWarnings(bgms:::zratio_constants(delta, eta, slab = slab))
    for(name in names(graphs)) {
      g = graphs[[name]]
      ref = reference(g, delta, eta, slab)
      got = bgms:::test_zratio_eval(
        g, matrix(c(1L, 2L), 1), zc$addc, zc$tg, zc$ihat, zc$ghat, zc$wt,
        zc$psi0
      )$log_zratio
      rows[[length(rows) + 1]] = data.frame(
        graph = name, slab = slab, eta = eta, reference = ref[1], se = ref[2],
        package = got, difference = got - ref[1]
      )
    }
  }
}
graphs_result = do.call(rbind, rows)
print(graphs_result, digits = 4, row.names = FALSE)

p = 12L
rows = list()
for(slab in c("normal", "cauchy")) {
  for(eta in c(1, 0.25)) {
    # eta = scale of the interaction prior times the rate of the Gamma prior.
    scale = if(eta == 1) 0.5 else 0.25
    interaction = if(slab == "normal") {
      normal_prior(scale = scale)
    } else {
      cauchy_prior(scale = scale)
    }
    seconds = numeric(4)
    means = vapply(1:4, function(seed) {
      seconds[seed] <<- system.time({
        d = suppressWarnings(sample_ggm_prior(
          p = p, n_samples = 6000L, n_warmup = 1500L,
          interaction_prior = interaction,
          precision_scale_prior = gamma_prior(shape = 1, rate = eta / scale),
          spec = "hierarchical", edge_inclusion_prob = 0.3,
          update_method = "gibbs", delta = 0.5 * log(p), seed = seed,
          verbose = FALSE, prior_normalizing_ratio_accuracy = FALSE
        ))
      })[3]
      mean(d$edge_indicators)
    }, numeric(1))
    rows[[length(rows) + 1]] = data.frame(
      slab = slab, eta = eta, mean_edge_indicator = mean(means),
      se = sd(means) / 2, seconds_first_call = seconds[1]
    )
  }
}
draws_result = do.call(rbind, rows)
print(draws_result, digits = 4, row.names = FALSE)

path = "certification/zratio_constants_fixed_graphs.rds"
stored = if(file.exists(path)) readRDS(path) else list()
stored[[label]] = list(graphs = graphs_result, draws = draws_result)
saveRDS(stored, path)
