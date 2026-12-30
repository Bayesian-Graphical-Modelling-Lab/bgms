# The spec route of the ratio of normalizing constants, and the count of edge
# decisions in which the additive path failed.
#
# CI-only on CRAN's clock (skip_heavy_guard_on_cran below; see helper-tiers.R).
#
# The probes go through test_zratio_spec_eval, which takes the same spec list
# the samplers take and builds the engine through the same reader.

skip_heavy_guard_on_cran()

DELTA = 0.5 * log(12)

zc_one = bgms:::zratio_constants(DELTA, 2, alpha = 1)

# CN block: `size` common neighbours of edge (1, 2), complete among themselves.
cn_block = function(size) {
  q = size + 2L
  G = matrix(0L, q, q)
  for(v in 3:q) G[1, v] = G[v, 1] = G[2, v] = G[v, 2] = 1L
  for(a in 3:(q - 1)) for(b in (a + 1):q) G[a, b] = G[b, a] = 1L
  G
}

test_that("the alpha = 1 spec route is bit-identical to the surface path", {
  # A synthetic surface (no anchor build) attached to a real alpha = 1 spec:
  # the spec route must reproduce the surface entry point exactly.
  mkfam = function(seed) {
    set.seed(seed)
    list(
      c1 = round(rnorm(9) * 0.1, 4),
      c2 = c(-4, round(rnorm(8) * 0.02, 4)),
      size_lo = 3, size_hi = 40, dens_lo = 0.1, dens_hi = 1.0,
      l1_lo = -10, l1_hi = 10, l2_lo = -10, l2_hi = 10, size_min = 3
    )
  }
  surf = list(cn = mkfam(11), bip = mkfam(22))
  spec = bgms:::zratio_spec_list(zc_one, gauge_sweeps = 0L)
  spec$surface = surf

  for(size in c(6, 20)) {
    G = cn_block(size)
    r_spec = bgms:::test_zratio_spec_eval(spec, G, matrix(c(1L, 2L), 1, 2))
    r_comp = bgms:::test_zratio_surface_eval(
      G, 1, 2, zc_one$addc, zc_one$tg, zc_one$ihat, zc_one$ghat, zc_one$wt,
      zc_one$psi0, surf, zc_one$delta, zc_one$eta, FALSE, 1
    )
    expect_identical(r_spec$log_zratio[1], r_comp$log_zratio)
    expect_true(r_spec$has_surface)
  }
})

test_that("the collapse counter counts exactly the guard hits, and nothing else", {
  # The additive path, which a spec without a surface takes. The contract is
  # the counter, not the discarded value: the value is used only as the
  # reference the counter is checked against.
  zc = suppressWarnings(bgms:::zratio_constants(DELTA, 1, alpha = 0.25))
  spec = bgms:::zratio_spec_list(zc, gauge_sweeps = 0L)

  collapsed = 0L
  for(size in 3:30) {
    r = bgms:::test_zratio_spec_eval(spec, cn_block(size), matrix(c(1L, 2L), 1, 2))
    hit = r$log_zratio[1] == 0
    collapsed = collapsed + as.integer(hit)
    expect_equal(
      r$n_collapsed, as.integer(hit),
      label = sprintf("collapse tally at CN block %d", size)
    )
    expect_equal(unname(r$n_add), 1)
    expect_equal(unname(r$n_pred), 0)
  }
  # The sweep must straddle the boundary, or the equality above is vacuous:
  # a run of all-zero tallies would pass it just as well.
  expect_gt(collapsed, 0)
  expect_lt(collapsed, 28)

  # The reported size is the common-neighbour count, the scale the documented
  # boundary is quoted in.
  big = bgms:::test_zratio_spec_eval(spec, cn_block(30), matrix(c(1L, 2L), 1, 2))
  expect_equal(unname(big$max_collapse_size), 30)
})

test_that("the surface route cannot contaminate the tally", {
  # The collapse belongs to the additive kernel alone. A cell served by the
  # surface must leave the counter at zero however large the block.
  mkfam = function(seed) {
    set.seed(seed)
    list(
      c1 = round(rnorm(9) * 0.1, 4),
      c2 = c(-4, round(rnorm(8) * 0.02, 4)),
      size_lo = 3, size_hi = 40, dens_lo = 0.1, dens_hi = 1.0,
      l1_lo = -10, l1_hi = 10, l2_lo = -10, l2_hi = 10, size_min = 3
    )
  }
  surfaced = bgms:::zratio_spec_list(zc_one, gauge_sweeps = 0L)
  surfaced$surface = list(cn = mkfam(11), bip = mkfam(22))
  r = bgms:::test_zratio_spec_eval(surfaced, cn_block(30), matrix(c(1L, 2L), 1, 2))
  expect_equal(unname(r$n_collapsed), 0)
  expect_equal(unname(r$max_collapse_size), 0)
})

test_that("the collapse notice fires on the counters and is silent otherwise", {
  said = function(chains) {
    out = character(0)
    withCallingHandlers(
      bgms:::zratio_collapse_notice(chains),
      message = function(m) {
        out <<- c(out, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    paste(out, collapse = " ")
  }
  hit = list(list(zratio = list(counters = list(
    n_collapsed = 1400, max_collapse_size = 26,
    n_collapsed_retained = 900, max_collapse_size_retained = 21, n_add = 5000
  ))))
  txt = said(hit)
  expect_match(txt, "900 edge decisions after warmup")
  expect_match(txt, "common neighbours involved was 21")
  expect_match(txt, "1,400 in the whole run")
  expect_match(txt, "made without the ratio")
  expect_match(txt, "summarize_prior_normalizing_ratio_accuracy")

  # Warmup-only: the sampler starts from a complete graph, so an oversized
  # block early on says nothing about the posterior. Reporting that as though
  # it described the stored draws would be a false alarm on every fit past the
  # boundary, which is why the tally is split by phase at the engine.
  warm = list(list(zratio = list(counters = list(
    n_collapsed = 1400, max_collapse_size = 26,
    n_collapsed_retained = 0, max_collapse_size_retained = 0, n_add = 5000
  ))))
  wtxt = said(warm)
  expect_match(wtxt, "1,400 edge decisions, all during warmup")
  expect_match(wtxt, "No decision after warmup was affected")
  expect_false(grepl("edge decisions after warmup", wtxt))

  # Silent where nothing collapsed, and on chain output that predates the
  # counter -- a missing tally is not a tally of zero to be reported.
  expect_identical(said(list(list(zratio = list(counters = list(
    n_collapsed = 0, n_add = 5000
  ))))), "")
  expect_identical(said(list(list(zratio = list(counters = list(n_add = 5000))))), "")
  expect_identical(said(list(list())), "")
})
