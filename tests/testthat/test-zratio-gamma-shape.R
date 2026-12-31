# Constants of the approximation of the ratio of normalizing constants at a
# Gamma shape other than 1 (alpha != 1). Each constant is checked against a
# direct Monte Carlo of the same ratio of moments, and the alpha = 1 path
# against the closed forms it must reduce to.
#
# The direct-Monte-Carlo channel references are the n = 2e6 machinery and run
# in the weekly certification tier (T2, BGMS_RUN_CERTIFICATION); the quadrature
# rules and the alpha = 1 reductions are arithmetic and stay local (T0).

test_that("generalized Gauss-Laguerre rule reproduces gamma moments", {
  for(a in c(-0.5, 1, 2.5)) {
    q = bgms:::zratio_gauss_quad(48, "laguerre", glag_a = a)
    for(k in 0:4) {
      expect_lt(
        abs(sum(q$weights * q$nodes^k) / gamma(a + 1 + k) - 1),
        1e-12,
        label = paste0("a = ", a, ", moment ", k)
      )
    }
  }
  # a = 0 keeps the plain rule bit-exactly.
  q0 = bgms:::zratio_gauss_quad(48, "laguerre", glag_a = 0)
  qp = bgms:::zratio_gauss_quad(48, "laguerre")
  expect_identical(q0, qp)
})

test_that("generalized spike integral matches quadrature-free reference", {
  # The alpha != 1 Laguerre evaluation against stats::integrate on the
  # shifted w-form, and the alpha -> 1 limit against the closed Bessel form.
  delta = 0.5 * log(6)
  beta = 1.5
  cs = c(0.05, 0.5, 2, 8)
  for(alpha in c(0.5, 2)) {
    quad = bgms:::zratio_ispike(cs, delta, beta, alpha)
    ref = vapply(cs, function(cc) {
      4 * exp(-2 * beta * cc) * integrate(
        function(s) {
          w = cc + s
          w^(2 * alpha - 1) * (s * (s + 2 * cc))^delta *
            besselK(2 * beta * w, 0, expon.scaled = TRUE) *
            exp(-2 * beta * s)
        },
        0, Inf,
        rel.tol = 1e-12
      )$value
    }, 0.0)
    expect_lt(max(abs(quad / ref - 1)), 1e-8, label = paste("alpha", alpha))
  }
  near_one = bgms:::zratio_ispike(cs, delta, beta, 1 + 1e-9)
  closed = bgms:::zratio_ispike(cs, delta, beta, 1)
  expect_lt(max(abs(near_one / closed - 1)), 1e-6)
})

test_that("spike ratio at alpha != 1 matches direct Monte Carlo", {
  skip_on_cran()
  skip_unless_certification()
  delta = 0.5 * log(6)
  beta = 1
  for(alpha in c(0.5, 2)) {
    set.seed(404)
    n = 2e6
    s1 = rgamma(n, alpha, beta)
    s2 = rgamma(n, alpha, beta)
    for(cc in c(0.4, 1.2)) {
      ratio_mc = mean(pmax(s1 * s2 - cc^2, 0)^delta) / mean((s1 * s2)^delta)
      ratio_quad = bgms:::zratio_ispike(cc, delta, beta, alpha) /
        bgms:::zratio_ispike(0, delta, beta, alpha)
      expect_lt(
        abs(ratio_mc / ratio_quad - 1), 0.02,
        label = paste0("alpha = ", alpha, ", c = ", cc)
      )
    }
  }
})

test_that("isolated-edge ratio psi0 at alpha != 1 matches direct Monte Carlo", {
  skip_on_cran()
  skip_unless_certification()
  delta = 0.5 * log(6)
  # Shape and eta.
  for(cell in list(c(0.5, 1), c(2, 1), c(20, 0.25))) {
    alpha = cell[1]
    beta = cell[2]
    for(slab in c("normal", "cauchy")) {
      psi0 = bgms:::zratio_psi0(delta, beta, slab, alpha)
      set.seed(505)
      n = 2e6
      x1 = rgamma(n, alpha, beta)
      x2 = rgamma(n, alpha, beta)
      k = if(identical(slab, "cauchy")) rcauchy(n, 0, 1) else rnorm(n, 0, 1)
      i0 = mean((x1 * x2)^delta)
      g0 = mean(ifelse(k^2 < x1 * x2, (x1 * x2 - k^2)^delta, 0))
      expect_lt(
        abs((i0 / g0) / psi0 - 1), 0.02,
        label = paste0("alpha = ", alpha, ", eta = ", beta, ", ", slab)
      )
    }
  }
})

test_that("psi0 at a small shape matches adaptive integration", {
  # At delta = 0 under the normal interaction prior 1 / psi0 = E[2 pnorm(W) - 1],
  # where W has the density 4 eta^(2 nu) w^(2 nu - 1) K_0(2 eta w) / Gamma(nu)^2.
  # Here eta = 1 and the integral is over s = log(w).
  nu = 0.05
  mean_g = integrate(function(s) {
    w = exp(s)
    exp(log(4) - 2 * lgamma(nu) + 2 * nu * s) * besselK(2 * w, 0) *
      (2 * pnorm(w) - 1)
  }, -60, 4, rel.tol = 1e-10)$value
  expect_equal(
    bgms:::zratio_constants(0, 1, alpha = nu)$psi0, 1 / mean_g,
    tolerance = 1e-6
  )
})

test_that("node channel at alpha != 1 matches direct Monte Carlo", {
  skip_on_cran()
  skip_unless_certification()
  delta = 0.5 * log(6)
  sigma = 1
  beta = 1
  t2 = 2 * beta * sigma^2
  for(alpha in c(0.5, 2)) {
    w_quad = bgms:::zratio_block_constants(delta, beta, "normal", alpha)[1:2]
    set.seed(606)
    n = 2e6
    x = rgamma(n, delta + alpha + 1, rate = beta)
    den = mean((x + t2)^-1)
    w1 = sigma^4 * mean((x + t2)^-3) / den
    w2 = sigma^8 * mean((x + t2)^-5) / den
    expect_lt(abs(w1 / w_quad[1] - 1), 0.01, label = paste("alpha", alpha))
    expect_lt(abs(w2 / w_quad[2] - 1), 0.02, label = paste("alpha", alpha))
  }
})

test_that("bridge channel at alpha != 1 matches direct Monte Carlo", {
  skip_on_cran()
  skip_unless_certification()
  delta = 0.5 * log(6)
  sigma = 1
  beta = 1
  t2 = 2 * beta * sigma^2
  alpha = 2
  cb_quad = bgms:::zratio_block_constants(delta, beta, "normal", alpha)[5:6]
  set.seed(707)
  n = 2e6
  kaa = rgamma(n, alpha, beta)
  kbb = rgamma(n, alpha, beta)
  kab = rnorm(n, 0, sigma)
  d = kaa * kbb - kab^2
  pd = d > 0
  d = d[pd]
  da = d + t2 * kbb[pd]
  db = d + t2 * kaa[pd]
  w = d^delta * d / sqrt(da * db)
  den = mean(w)
  cb1 = mean(w * sigma^4 * kab[pd]^2 / (da * db)) / den
  cb2 = mean(w * sigma^8 * kab[pd]^4 / (da * db)^2) / den
  expect_lt(abs(cb1 / cb_quad[1] - 1), 0.02)
  expect_lt(abs(cb2 / cb_quad[2] - 1), 0.04)
})

test_that("clique-2 moments at alpha != 1 match an importance-sampled reference", {
  skip_on_cran()
  skip_unless_certification()
  delta = 0.5 * log(6)
  sigma = 1
  beta = 1
  t2 = 2 * beta * sigma^2
  alpha = 2
  e2 = bgms:::zratio_block_constants(delta, beta, "normal", alpha)[3:4]
  # Importance sampling from the untilted prior: k11, k22 ~ Gamma(alpha,
  # beta), k12 ~ N(0, sigma^2), tilt weight d^delta on the PD region, then
  # the same F-measure moments as the sweep.
  set.seed(808)
  n = 2e6
  k11 = rgamma(n, alpha, beta)
  k22 = rgamma(n, alpha, beta)
  k12 = rnorm(n, 0, sigma)
  d = k11 * k22 - k12^2
  pd = d > 0
  k11 = k11[pd]
  k22 = k22[pd]
  k12 = k12[pd]
  d = d[pd]
  tilt = d^delta
  d2 = (k11 + t2) * (k22 + t2) - k12^2
  w = d / d2
  # tr(Ri Ri) and tr((Ri Ri)^2) for Ri = (K + t2 I)^{-1} in closed 2x2 form.
  tr_ri2 = ((k22 + t2)^2 + (k11 + t2)^2 + 2 * k12^2) / d2^2
  m11 = ((k22 + t2)^2 + k12^2) / d2^2
  m22 = ((k11 + t2)^2 + k12^2) / d2^2
  m12 = -k12 * (k11 + k22 + 2 * t2) / d2^2
  tr_ri4 = m11^2 + m22^2 + 2 * m12^2
  sw = sum(tilt * w)
  p1_ref = sigma^4 * sum(tilt * w * tr_ri2) / sw
  p2_ref = sigma^8 * sum(tilt * w * tr_ri4) / sw
  expect_lt(abs(e2[1] / p1_ref - 1), 0.03)
  expect_lt(abs(e2[2] / p2_ref - 1), 0.05)
})

test_that("gamma-shape constants live in their own cache cell", {
  skip_on_cran()
  d = 0.5 * log(6)
  z1 = bgms:::zratio_cell_constants(d, 0.5, 2)
  z2 = bgms:::zratio_cell_constants(d, 0.5, 2, scale_shape = 2)
  expect_identical(z1$alpha, 1)
  expect_identical(z2$alpha, 2)
  expect_false(isTRUE(all.equal(z1$addc, z2$addc)))
  expect_false(isTRUE(all.equal(z1$psi0, z2$psi0)))
  # Standardized-cell invariance holds per shape: same eta, different
  # frames.
  z3 = bgms:::zratio_cell_constants(d, 0.25, 4, scale_shape = 2)
  expect_identical(z2, z3)
})
