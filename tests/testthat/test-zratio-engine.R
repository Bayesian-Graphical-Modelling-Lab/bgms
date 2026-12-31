# Tests for the hierarchical-spec per-edge Z-ratio engine: parity against a
# pre-generated exact-reference fixture (zratio_reference.rds), the frequency
# grid, and engine invariants.

skip_heavy_guard_on_cran() # CI-only on CRAN's clock; see helper-tiers.R

fixture_path = testthat::test_path("fixtures", "zratio_reference.rds")

test_that("engine reproduces the reference log Z-ratios (all cells/variants)", {
  skip_if_not(file.exists(fixture_path), "fixtures/zratio_reference.rds not in this build (the tarball excludes tests/testthat/fixtures/); see certification/regenerate_zratio_reference.R")
  fx = readRDS(fixture_path)
  for(cell in fx) {
    addc13 = c(cell$addc6, cell$fc_coef, 1)
    addc23 = c(addc13, cell$hull)
    for(gn in names(cell$graphs)) {
      g = cell$graphs[[gn]]
      eu = which(upper.tri(g), arr.ind = TRUE)
      edges = cbind(eu[, 1], eu[, 2])
      for(variant in c("base", "direct", "clamp")) {
        addc = switch(variant,
          base = cell$addc6,
          direct = addc13,
          clamp = addc23
        )
        res = test_zratio_eval(
          g, edges, addc, cell$tg, cell$ihat, cell$ghat, cell$wt, cell$psi0
        )
        # The OLS correction slots (addc[6..22]) are inert: the engine reads
        # only the 6 additive constants, so passing the extended blocks
        # (direct/clamp) yields the same additive saddle as the base block.
        ref = cell$evals[[paste(gn, "base", sep = "_")]]
        expect_equal(
          as.numeric(res$log_zratio), unname(ref),
          tolerance = 1e-12,
          label = sprintf(
            "delta=%.3f sigma=%g beta=%g %s %s",
            cell$delta, cell$sigma, cell$beta, gn, variant
          )
        )
      }
    }
  }
})

test_that("the ratio read from the frequency grid matches adaptive integration", {
  # At shape 1 the transform of h is (1 + t^2 / (4 eta^2))^-(nu + 1/2), and
  # that of the interaction prior is exp(-t^2 / 2) or exp(-|t|).
  delta = 0.5 * log(12)
  s1 = 0.1
  s2 = 0.01
  for(eta in c(0.25, 4)) {
    for(slab in c("normal", "cauchy")) {
      zc = bgms:::zratio_constants(delta, eta, slab = slab)
      area = function(with_prior) {
        integrate(function(t) {
          prior = if(slab == "cauchy") exp(-t) else exp(-t^2 / 2)
          (1 + (t / (2 * eta))^2)^(-delta - 1.5) *
            (1 + s2 / s1 * t^2)^(-s1^2 / (2 * s2)) *
            if(with_prior) prior else 1
        }, 0, Inf, rel.tol = 1e-11)$value
      }
      got = bgms:::test_zratio_saddle(
        s1, s2, zc$addc, zc$tg, zc$ihat, zc$ghat, zc$wt, zc$psi0
      )
      expect_equal(
        log(got), log(area(FALSE) / area(TRUE)),
        tolerance = 1e-6, label = paste("eta", eta, slab)
      )
    }
  }
})

test_that("the constants come from a finer grid, or an error when no two grids agree", {
  # At eta = 0.01 the second bridge constant on the working grid differs by
  # more than 1e-3 from its value on finer grids.
  zc = bgms:::zratio_constants(0, 0.01)
  fine = bgms:::zratio_block_constants(0, 0.01, "normal", 1, step = 0.5)
  expect_equal(zc$addc[5:6], fine[5:6], tolerance = 1e-4)

  # A value that is proportional to the grid spacing differs by a quarter
  # between successive grids.
  local_mocked_bindings(
    zratio_psi0 = function(delta, eta, slab, alpha, step) step,
    .package = "bgms"
  )
  expect_error(
    bgms:::zratio_constants(0, 0.011),
    paste0(
      "did not converge for the ratio for a pair of variables without ",
      "neighbours (shape = 1, eta = 0.011, delta = 0, interaction prior = ",
      "normal)"
    ),
    fixed = TRUE
  )
})

test_that("Gauss quadrature nodes integrate known moments exactly", {
  gl = bgms:::zratio_gauss_quad(24, "laguerre")
  expect_equal(sum(gl$weights), 1, tolerance = 1e-12) # int e^-x
  expect_equal(sum(gl$weights * gl$nodes^3), 6, tolerance = 1e-9) # Gamma(4)
  gh = bgms:::zratio_gauss_quad(24, "hermite")
  expect_equal(sum(gh$weights), sqrt(pi), tolerance = 1e-12)
  expect_equal(sum(gh$weights * gh$nodes^2), sqrt(pi) / 2, tolerance = 1e-9)
  lg = bgms:::zratio_gauss_quad(24, "legendre")
  expect_equal(sum(lg$weights), 2, tolerance = 1e-12)
  expect_equal(sum(lg$weights * lg$nodes^2), 2 / 3, tolerance = 1e-12)
})

test_that("I_spike matches its delta = 0 Bessel identity", {
  cg = seq(0.2, 8, length.out = 12)
  # At delta = 0, beta = 0.5: I_spike(c) = 4 c K_1(c).
  expect_equal(
    bgms:::zratio_ispike(cg, delta = 0, beta = 0.5),
    4 * cg * besselK(cg, 1),
    tolerance = 1e-10
  )
})

test_that("engine invariants: state-invariance, isolated edge, precompute", {
  skip_if_not(file.exists(fixture_path), "fixtures/zratio_reference.rds not in this build (the tarball excludes tests/testthat/fixtures/); see certification/regenerate_zratio_reference.R")
  cell = readRDS(fixture_path)[[2]]
  g = cell$graphs$er3
  edges = cbind(1L, 2L)

  # The ratio is invariant to the toggled edge's own state.
  g_on = g
  g_on[1, 2] = g_on[2, 1] = 1L
  g_off = g
  g_off[1, 2] = g_off[2, 1] = 0L
  r_on = test_zratio_eval(
    g_on, edges, cell$addc6, cell$tg, cell$ihat, cell$ghat, cell$wt, cell$psi0
  )
  r_off = test_zratio_eval(
    g_off, edges, cell$addc6, cell$tg, cell$ihat, cell$ghat, cell$wt, cell$psi0
  )
  expect_identical(r_on$log_zratio, r_off$log_zratio)

  # No mediating structure: the isolated-edge ratio psi0.
  g_empty = diag(1L, 10)
  r_iso = test_zratio_eval(
    g_empty, edges, cell$addc6, cell$tg, cell$ihat, cell$ghat, cell$wt,
    cell$psi0
  )
  expect_equal(r_iso$log_zratio[1], log(cell$psi0), tolerance = 1e-14)

  # Preloading the count table removes every cache miss and preserves values.
  eu = which(upper.tri(g), arr.ind = TRUE)
  all_edges = cbind(eu[, 1], eu[, 2])
  lazy = test_zratio_eval(
    g, all_edges, cell$addc6, cell$tg, cell$ihat, cell$ghat, cell$wt,
    cell$psi0
  )
  pre = test_zratio_precompute(
    g, all_edges, cell$addc6, cell$tg, cell$ihat, cell$ghat, cell$wt,
    cell$psi0, 10L, 30L
  )
  expect_equal(as.numeric(pre$log_zratio), as.numeric(lazy$log_zratio), tolerance = 1e-14)
  expect_true(pre$n_miss == 0)
})
