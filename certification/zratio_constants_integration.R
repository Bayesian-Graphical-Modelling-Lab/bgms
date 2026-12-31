# Checks of the numerical integration in R/zratio_tables.R against references
# that use nothing from the package:
#   psi0        psi0 against adaptive integration
#   block       the six constants for the neighbours of a pair against
#               importance sampling with independent draws
#   transform   the closed form of the transform at shape 1 against a
#               numerical cosine transform
#   frequency   the log ratio read from the frequency grid against adaptive
#               integration, also for the fixed grid of 801 points that the
#               package used up to commit 0df30d6e
#   leg         the mean over the scale of a Cauchy leg against adaptive
#               integration
#   grid        over a grid of prior settings, the relative change of psi0 and
#               of the six constants between successive grids, and the seconds
#               of the two evaluations a fit starts with
# The results are written to certification/zratio_constants_integration.rds
# as a list of data frames with these names.
#
# Notation: interaction prior with scale 1, Gamma prior on the precision
# diagonal with shape alpha and rate eta, determinant power delta, and
# nu = alpha + delta.
#
# Usage, from the repo root (installed build):
#   Rscript certification/zratio_constants_integration.R --cores=10

opt = function(name, default) {
  a = grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE)
  if(length(a) == 0L) default else sub(paste0("^--", name, "="), "", a[1])
}
suppressMessages(library(bgms, lib.loc = opt("lib", NULL)))
cores = as.integer(opt("cores", "10"))
out = list()
prior = function(slab) if(slab == "cauchy") dcauchy else dnorm

# Integral of f over (lower, upper) in pieces that start at the given breaks.
pieces = function(f, breaks, ...) {
  sum(vapply(seq_len(length(breaks) - 1), function(i) {
    integrate(f, breaks[i], breaks[i + 1], ...)$value
  }, 0))
}

# --- psi0 --------------------------------------------------------------------
# 1 / psi0 = E[g(W)], where W has the density
# 4 eta^(2 nu) w^(2 nu - 1) K_0(2 eta w) / Gamma(nu)^2 and g(w) is the integral
# of f(k) (1 - k^2 / w^2)^delta over (-w, w). Both integrals are adaptive, the
# outer one over s = log(w).
psi0_reference = function(delta, eta, slab, alpha) {
  nu = alpha + delta
  f = prior(slab)
  g = function(w) {
    vapply(w, function(wi) {
      2 * integrate(
        function(u) wi * f(wi * u) * (1 - u^2)^delta, 0, 1,
        rel.tol = 1e-11
      )$value
    }, 0)
  }
  density_g = function(s) {
    w = exp(s)
    exp(
      log(4) + 2 * nu * log(eta) - 2 * lgamma(nu) + 2 * nu * s +
        log(besselK(2 * eta * w, 0, expon.scaled = TRUE)) - 2 * eta * w
    ) * g(w)
  }
  mid = log(max(nu, 0.5) / eta)
  upper = log((nu + 40 + 9 * sqrt(nu)) / eta)
  breaks = c(mid - c(120, 40, 20, 10, 5, 2, 0), upper)
  breaks = sort(unique(c(breaks, seq(mid, upper, length.out = 5))))
  1 / pieces(density_g, breaks, rel.tol = 1e-11, subdivisions = 500L)
}
cells = expand.grid(
  alpha = c(0.05, 0.3, 1, 2, 20, 200), eta = c(0.1, 0.25, 1, 4),
  delta = c(0, 0.5 * log(12)), slab = c("normal", "cauchy"),
  stringsAsFactors = FALSE
)
cells$psi0 = cells$reference = NA_real_
for(r in seq_len(nrow(cells))) {
  cells$psi0[r] = with(cells[r, ], bgms:::zratio_psi0(delta, eta, slab, alpha))
  cells$reference[r] = with(cells[r, ], psi0_reference(delta, eta, slab, alpha))
}
cells$relative_difference = cells$psi0 / cells$reference - 1
out$psi0 = cells
cat(
  "psi0: largest relative difference from adaptive integration",
  format(max(abs(cells$relative_difference)), digits = 3), "over", nrow(cells),
  "settings\n"
)

# --- block -------------------------------------------------------------------
# The six constants as weighted means over independent draws, in 20 batches.
# Diagonal elements are drawn from Gamma(nu, eta), which holds the prior and
# the determinant power of the diagonal; the coupling of two neighbours is
# k = rho sqrt(y1 y2) with rho from a symmetric Beta(delta + 1, delta + 1) on
# (-1, 1), which holds the rest of the determinant power, and gets the weight
# sqrt(y1 y2) f(k). The scale of a Cauchy leg is 1 / z^2 with z standard
# normal.
block_reference = function(delta, eta, slab, alpha, n = 5e5, batches = 20) {
  nu = alpha + delta
  t2 = 2 * eta
  f = prior(slab)
  leg = function() if(slab == "cauchy") 1 / rnorm(n)^2 else rep(1, n)
  draws = vapply(seq_len(batches), function(batch) {
    # One shared neighbour.
    y = rgamma(n, nu, eta)
    oa = leg()
    ob = leg()
    da = y + t2 * oa
    db = y + t2 * ob
    node = c(
      mean(y * oa * ob * (da * db)^-1.5), mean(y * (oa * ob)^2 * (da * db)^-2.5)
    ) / mean(y * (da * db)^-0.5)
    y1 = rgamma(n, nu, eta)
    y2 = rgamma(n, nu, eta)
    k = (2 * rbeta(n, delta + 1, delta + 1) - 1) * sqrt(y1 * y2)
    wk = sqrt(y1 * y2) * f(k)
    d = y1 * y2 - k^2
    # Bridge.
    oa = leg()
    ob = leg()
    da = d + t2 * oa * y2
    db = d + t2 * ob * y1
    w = wk * d * (da * db)^-0.5
    p1 = oa * ob * k^2 / (da * db)
    bridge = c(sum(w * p1), sum(w * p1^2)) / sum(w)
    # Two connected shared neighbours: G = Omega (K + t2 Omega)^-1 per row.
    g = function() {
      o1 = leg()
      o2 = leg()
      dd = (y1 + t2 * o1) * (y2 + t2 * o2) - k^2
      list(
        w = dd^-0.5,
        g11 = o1 * (y2 + t2 * o2) / dd, g12 = -o1 * k / dd,
        g21 = -o2 * k / dd, g22 = o2 * (y1 + t2 * o1) / dd
      )
    }
    gi = g()
    gj = g()
    w = wk * d * gi$w * gj$w
    p11 = gi$g11 * gj$g11 + gi$g12 * gj$g21
    p12 = gi$g11 * gj$g12 + gi$g12 * gj$g22
    p21 = gi$g21 * gj$g11 + gi$g22 * gj$g21
    p22 = gi$g21 * gj$g12 + gi$g22 * gj$g22
    pair = c(
      sum(w * (p11 + p22)), sum(w * (p11^2 + 2 * p12 * p21 + p22^2))
    ) / sum(w)
    c(node, pair, bridge)
  }, numeric(6))
  rbind(rowMeans(draws), apply(draws, 1, sd) / sqrt(batches))
}
set.seed(20261231)
cells = expand.grid(
  setting = 1:5, slab = c("normal", "cauchy"),
  stringsAsFactors = FALSE
)
cells$alpha = c(1, 1, 2, 0.5, 20)[cells$setting]
cells$eta = c(1, 0.25, 1, 1, 0.25)[cells$setting]
cells$delta = 0.5 * log(12)
constant = c(
  "one neighbour, tr(P)", "one neighbour, tr(P^2)",
  "connected pair, tr(P)", "connected pair, tr(P^2)",
  "bridge, tr(P)", "bridge, tr(P^2)"
)
out$block = do.call(rbind, parallel::mclapply(seq_len(nrow(cells)), function(r) {
  set.seed(20261231 + r)
  ref = with(cells[r, ], block_reference(delta, eta, slab, alpha))
  value = with(cells[r, ], bgms:::zratio_block_constants(delta, eta, slab, alpha))
  data.frame(
    cells[r, c("alpha", "eta", "delta", "slab")],
    constant = constant,
    value = value, reference = ref[1, ], se = ref[2, ],
    z = (value - ref[1, ]) / ref[2, ], row.names = NULL
  )
}, mc.cores = cores))
cat(
  "block: largest |value - reference| in standard errors",
  format(max(abs(out$block$z)), digits = 3), "over", nrow(out$block),
  "constants; largest relative standard error",
  format(max(out$block$se / out$block$reference), digits = 2), "\n"
)

# --- transform ---------------------------------------------------------------
# At shape 1, h(c) = 2 (eta c)^nu K_nu(2 eta c) / Gamma(nu), and its cosine
# transform is sqrt(pi) Gamma(nu + 1/2) / (eta Gamma(nu)) times
# (1 + t^2 / (4 eta^2))^-(nu + 1/2).
cells = expand.grid(
  t = c(0, 0.1, 0.5, 2, 7), eta = c(0.25, 1),
  delta = c(0, 0.5 * log(12))
)
cells$numerical = cells$closed_form = NA_real_
for(r in seq_len(nrow(cells))) {
  eta = cells$eta[r]
  nu = 1 + cells$delta[r]
  h = function(x) {
    ifelse(x < 1e-12, 1, 2 * (eta * x)^nu * besselK(2 * eta * x, nu) / gamma(nu))
  }
  cells$numerical[r] = 2 * integrate(
    function(x) cos(cells$t[r] * x) * h(x), 0, Inf,
    subdivisions = 2000L, rel.tol = 1e-10
  )$value
  cells$closed_form[r] = sqrt(pi) * gamma(nu + 0.5) / (eta * gamma(nu)) *
    (1 + (cells$t[r] / (2 * eta))^2)^(-nu - 0.5)
}
cells$relative_difference = cells$numerical / cells$closed_form - 1
out$transform = cells
cat(
  "transform: largest relative difference",
  format(max(abs(cells$relative_difference)), digits = 3), "\n"
)

# --- frequency ---------------------------------------------------------------
# The log ratio is log(int ihat phi / int ihat fhat phi) over t > 0, with
# phi(t) = (1 + (s2 / s1) t^2)^(-s1^2 / (2 s2)) for the moments (s1, s2) of the
# indirect connection and fhat the transform of the interaction prior.
cells = expand.grid(
  moments = 1:4, eta = c(0.1, 0.25, 1, 4), slab = c("normal", "cauchy"),
  stringsAsFactors = FALSE
)
cells$s1 = c(0.1, 1e-4, 5, 0.5)[cells$moments]
cells$s2 = c(0.01, 1e-9, 20, 0.001)[cells$moments]
cells$moments = NULL
cells$delta = 0.5 * log(12)
cells$reference = cells$package = cells$fixed_grid = NA_real_
for(r in seq_len(nrow(cells))) {
  eta = cells$eta[r]
  s1 = cells$s1[r]
  s2 = cells$s2[r]
  nu = 1 + cells$delta[r]
  phi = function(t) (1 + s2 / s1 * t^2)^(-s1^2 / (2 * s2))
  fhat = if(cells$slab[r] == "cauchy") {
    function(t) exp(-t)
  } else {
    function(t) exp(-t^2 / 2)
  }
  ihat = function(t) (1 + (t / (2 * eta))^2)^(-nu - 0.5)
  breaks = sort(unique(
    c(0, 2 * eta, 1, 20 * eta, 10, sqrt(s1 / s2), 1 / sqrt(s1), Inf)
  ))
  area = function(f) pieces(f, breaks, rel.tol = 1e-12, subdivisions = 500L)
  cells$reference[r] = log(
    area(function(t) ihat(t) * phi(t)) /
      area(function(t) ihat(t) * phi(t) * fhat(t))
  )
  zc = bgms:::zratio_constants(cells$delta[r], eta, slab = cells$slab[r])
  cells$package[r] = log(
    sum(zc$wt * zc$ihat * phi(zc$tg)) / sum(zc$wt * zc$ghat * phi(zc$tg))
  )
  tg = seq(0, 160, length.out = 801)
  wt = rep(tg[2], 801)
  wt[c(1, 801)] = tg[2] / 2
  cells$fixed_grid[r] = log(
    sum(wt * ihat(tg) * phi(tg)) / sum(wt * ihat(tg) * phi(tg) * fhat(tg))
  )
}
out$frequency = cells
cat(
  "frequency: largest |log ratio - reference|, package",
  format(max(abs(cells$package - cells$reference)), digits = 3),
  " fixed grid of 801 points",
  format(max(abs(cells$fixed_grid - cells$reference)), digits = 3), "\n"
)

# --- leg ---------------------------------------------------------------------
# E[omega^k (a + b omega)^-p] for omega inverse Gamma(1/2, 1/2), written with
# t = 1 / (2 omega) and integrated over log(t).
leg_reference = function(k, p, a, b) {
  f = function(s) {
    t = exp(s)
    exp((p - k) * log(2 * t) - p * log(2 * t * a + b) + 0.5 * s - t) / sqrt(pi)
  }
  breaks = sort(unique(c(-Inf, min(log(b / (2 * a)), 4), 0, 5)))
  pieces(f, breaks, rel.tol = 1e-13, subdivisions = 400L)
}
a = 0.7
cells = data.frame(z = c(10^seq(-8, 3.5, by = 0.25), 30, 49, 51, 150))
cells$largest_relative_difference = vapply(cells$z, function(z) {
  b = 2 * a * z
  got = unlist(bgms:::zratio_leg_mixture(a, b, "cauchy"))
  ref = c(
    leg_reference(0, 0.5, a, b), leg_reference(0, 1.5, a, b),
    leg_reference(1, 1.5, a, b), leg_reference(0, 2.5, a, b),
    leg_reference(1, 2.5, a, b), leg_reference(2, 2.5, a, b)
  )
  max(abs(got / ref - 1))
}, 0)
out$leg = cells
cat(
  "leg: largest relative difference",
  format(max(cells$largest_relative_difference), digits = 3), "\n"
)

# --- grid --------------------------------------------------------------------
# step 1 is the working grid; a step s has every spacing s times as wide and
# every range s times as short. A fit evaluates steps 1.25 and 1 and accepts
# the second when the two differ by less than 1e-3, relative. `seconds` is the
# time of those two evaluations. The settings in the last two blocks have a
# fixed prior mean of the diagonal (1 and 4) and extreme values.
shapes = c(0.3, 0.5, 1, 2, 5, 10, 20, 40, 70, 100, 200)
deltas = 0.5 * log(c(1, 5, 12, 100))
cells = rbind(
  expand.grid(
    alpha = shapes, eta = c(0.1, 0.25, 1, 4), delta = deltas,
    slab = c("normal", "cauchy"), stringsAsFactors = FALSE
  ),
  transform(
    expand.grid(
      alpha = shapes, eta = c(1, 4), delta = deltas[c(1, 3)],
      slab = c("normal", "cauchy"), stringsAsFactors = FALSE
    ),
    eta = alpha / eta
  ),
  expand.grid(
    alpha = c(0.05, 1, 1000), eta = c(0.01, 1, 100),
    delta = 0.5 * log(c(1, 12, 1000)), slab = c("normal", "cauchy"),
    stringsAsFactors = FALSE
  )
)
steps = c(1.25, 1, 0.8)
result = parallel::mclapply(seq_len(nrow(cells)), function(r) {
  delta = cells$delta[r]
  eta = cells$eta[r]
  slab = cells$slab[r]
  alpha = cells$alpha[r]
  seconds = 0
  value = vapply(steps, function(step) {
    elapsed = system.time({
      v = c(
        bgms:::zratio_psi0(delta, eta, slab, alpha, step),
        bgms:::zratio_block_constants(delta, eta, slab, alpha, step)
      )
    })[[3]]
    if(step >= 1) seconds <<- seconds + elapsed
    v
  }, numeric(7))
  change = abs(value[, 1:2] / value[, 2:3] - 1)
  c(
    finite = all(is.finite(value)), seconds = seconds,
    psi0_change_first = change[1, 1], psi0_change_second = change[1, 2],
    block_change_first = max(change[-1, 1]),
    block_change_second = max(change[-1, 2])
  )
}, mc.cores = cores, mc.preschedule = FALSE)
out$grid = cbind(cells, do.call(rbind, result))
with(out$grid, cat(
  "grid:", nrow(cells), "settings;", sum(finite != 1), "not finite;",
  sum(psi0_change_first >= 1e-3 | block_change_first >= 1e-3),
  "need a finer grid than the working one;",
  sum(psi0_change_second >= 1e-3 | block_change_second >= 1e-3),
  "need more than one refinement\n",
  "  largest change from step 1 to 0.8: psi0",
  format(max(psi0_change_second), digits = 3), " block",
  format(max(block_change_second), digits = 3), "\n",
  "  seconds, median and largest: normal",
  format(median(seconds[slab == "normal"]), digits = 2),
  format(max(seconds[slab == "normal"]), digits = 2), " Cauchy",
  format(median(seconds[slab == "cauchy"]), digits = 2),
  format(max(seconds[slab == "cauchy"]), digits = 2), "\n"
))

saveRDS(out, "certification/zratio_constants_integration.rds")
