# Absolute-moment surfaces for the hierarchical-spec Z-ratio engine.
#
# One theta-independent smooth surface per family (common-neighbour cluster and
# bipartite bridge) predicts the absolute per-component log-S1 and log-S2 from
# (size, density), fit once per analysis at the deployment (eta, delta) to
# block-Gibbs anchors on synthetic components. The engine then decomposes each
# mediating block into disjoint components and sums the per-component surface
# moments (C++ log_zratio surface branch), replacing the online ridge-OLS
# correction. eta is a build parameter, not a switch: the surface is built at
# the analysis's own eta and used at every eta. For a Gamma shape outside
# [.zratio_surface_shape_lo, .zratio_surface_shape_hi] zratio_build_surfaces
# returns NULL. The engine then uses the additive path below the range and the
# isolated-edge ratio above it.
#
# Anchors are drawn from the sampler's own kernel via the C++ bare-component
# oracle (zratio_block_oracle_moments). Short chains suffice: the low-order fit
# denoises the Monte-Carlo noise across anchors.

# One CN-cluster anchor: a random connected graph at (size, density), all nodes
# common neighbours (adjacent to both endpoints), moments from the oracle,
# which samples at the cell's Gamma shape.
zratio_anchor_cn = function(n, dens, zc, sweeps, burn, seed) {
  e = max(n - 1, round(dens * choose(n, 2)))
  # A random connected graph on n nodes with e edges: a random spanning tree
  # (uniform attachment over a permutation) plus extra edges filled at random.
  set.seed(seed)
  adj = matrix(0L, n, n)
  perm = sample(n)
  for(i in seq_len(n)[-1]) {
    j = perm[if(i == 2) 1 else sample(i - 1, 1)]
    adj[perm[i], j] = adj[j, perm[i]] = 1L
  }
  extra = e - (n - 1)
  if(extra > 0) {
    avail = which(upper.tri(adj) & adj == 0)
    pick = if(length(avail) == 1) avail else sample(avail, min(extra, length(avail)))
    adj[pick] = 1L
    adj = pmax(adj, t(adj))
  }
  all_rows = 0:(n - 1)
  r = zratio_block_oracle_moments(
    adj, all_rows, all_rows, zc$addc, zc$tg, zc$ihat, zc$ghat, zc$wt, zc$psi0,
    zc$delta, zc$eta, as.integer(sweeps), as.integer(burn), seed,
    slab_cauchy = identical(zc$slab, "cauchy"), alpha = zc$alpha
  )
  if(!isTRUE(r$ok)) {
    return(NULL)
  }
  data.frame(
    size = n, dens = e / choose(n, 2), S1 = r$S1, S2 = r$S2,
    q_mean = r$q_mean, q_var = r$q_var
  )
}

# One bipartite-bridge anchor (near-balanced canonical split).
zratio_anchor_bip = function(n, dens, zc, sweeps, burn, seed) {
  na_ = max(2, floor(n / 2))
  nb_ = n - na_
  if(nb_ < 2) {
    return(NULL)
  }
  e = min(max(round(dens * na_ * nb_), n - 1), na_ * nb_)
  # A random connected bipartite graph (na_ x nb_) with e edges, as the full
  # (na_ + nb_) adjacency matrix.
  set.seed(seed)
  bip = matrix(0L, na_, nb_)
  conn_a = 1
  conn_b = 1
  bip[1, 1] = 1L
  rest = c(if(na_ > 1) paste0("a", 2:na_), if(nb_ > 1) paste0("b", 2:nb_))
  for(nd in sample(rest)) {
    if(startsWith(nd, "a")) {
      i = as.integer(substring(nd, 2))
      bip[i, sample(conn_b, 1)] = 1L
      conn_a = c(conn_a, i)
    } else {
      j = as.integer(substring(nd, 2))
      bip[sample(conn_a, 1), j] = 1L
      conn_b = c(conn_b, j)
    }
  }
  extra = e - sum(bip)
  if(extra > 0) {
    avail = which(bip == 0)
    pick = if(length(avail) == 1) avail else sample(avail, min(extra, length(avail)))
    bip[pick] = 1L
  }
  adj = rbind(
    cbind(matrix(0L, na_, na_), bip),
    cbind(t(bip), matrix(0L, nb_, nb_))
  )
  ee = sum(adj) / 2
  si = seq_len(na_) - 1
  sj = na_ + seq_len(nb_) - 1
  r = zratio_block_oracle_moments(
    adj, si, sj, zc$addc, zc$tg, zc$ihat, zc$ghat, zc$wt, zc$psi0,
    zc$delta, zc$eta, as.integer(sweeps), as.integer(burn), seed,
    slab_cauchy = identical(zc$slab, "cauchy"), alpha = zc$alpha
  )
  if(!isTRUE(r$ok)) {
    return(NULL)
  }
  data.frame(size = n, dens = ee / (na_ * nb_), S1 = r$S1, S2 = r$S2)
}

# Fit one family's log-S1 / log-S2 surface over the explicit raw monomial basis
# [1, L, L^2, d, d^2, L*d, L^2*d, L*d^2, L^2*d^2], L = log(size). Explicit
# columns fix the 9-coefficient order the C++ deploy evaluates and let a
# rank-deficient design (few unique sizes/densities at tiny q) drop terms
# gracefully: aliased coefficients come back NA and are zeroed. Returns the two
# coefficient vectors, the (size, density) hull, the log-moment ranges (the
# deploy clamps predictions to these +/- 0.1), and size_min (below which the
# engine uses the additive per-component moment). NULL if no usable anchors.
zratio_fit_surface_family = function(anchors) {
  train = anchors[is.finite(anchors$S1) & anchors$S1 > 0 &
    is.finite(anchors$S2) & anchors$S2 > 0, ]
  if(nrow(train) == 0) {
    return(NULL)
  }
  ll = log(train$size)
  dd = train$dens
  df = data.frame(
    y1 = log(train$S1), y2 = log(train$S2),
    m1 = ll, m2 = ll^2, m3 = dd, m4 = dd^2,
    m5 = ll * dd, m6 = ll^2 * dd, m7 = ll * dd^2, m8 = ll^2 * dd^2
  )
  rhs = "m1 + m2 + m3 + m4 + m5 + m6 + m7 + m8"
  fit1 = stats::lm(stats::as.formula(paste("y1 ~", rhs)), data = df)
  fit2 = stats::lm(stats::as.formula(paste("y2 ~", rhs)), data = df)
  coef9 = function(fit) {
    v = unname(stats::coef(fit)) # [Intercept, m1..m8] in the deploy order
    v[!is.finite(v)] = 0
    v
  }
  list(
    c1 = coef9(fit1), c2 = coef9(fit2),
    size_lo = min(train$size), size_hi = max(train$size),
    dens_lo = min(train$dens), dens_hi = max(train$dens),
    l1_lo = min(df$y1), l1_hi = max(df$y1),
    l2_lo = min(df$y2), l2_hi = max(df$y2),
    size_min = min(train$size)
  )
}

# Session cache for the one-time surface build. The surface depends only on the
# fit cell (delta, eta, alpha, slab) and the size cap, never on the data, so it
# is built once per cell and reused. Backed by disk (same directory and toggle
# convention as the edge-selection correction tables) so the build is also
# skipped across sessions.
.zratio_surface_cache = new.env(parent = emptyenv())

# ------------------------------------------------------------------------------
# zratio_cap_tier
# ------------------------------------------------------------------------------
# Adds an anchor tier at the size cap when the surviving grid stops short of it.
# The grid filter keeps tiers at or below the cap, so a cap that lands between
# two tiers trains the hull at the lower one and every larger block is
# extrapolated: at 40 variables the cap of 40 dropped the size-42 tier and left
# a hull of 36. A tier within two sizes of the cap needs no top-up, because a
# mediating block excludes the edge's own two endpoints and so never exceeds
# cap - 2.
#
# @param jobs  Filtered anchor grid, columns n (size) and d (density).
# @param cap   Size cap for this build.
# @param dens  Densities to place at the cap tier.
#
# Returns: The grid, with a cap tier appended when one is needed.
# ------------------------------------------------------------------------------
zratio_cap_tier = function(jobs, cap, dens) {
  if(nrow(jobs) == 0L || cap - max(jobs$n) <= 2) {
    return(jobs)
  }
  rbind(jobs, expand.grid(n = as.numeric(cap), d = dens))
}

# Range of Gamma shapes for which the surface is built. Below it the engine
# uses the additive path, and above it the isolated-edge ratio
# (zratio_mediation_off). The C++ side does not test the shape. It uses a
# surface when one is attached.
.zratio_surface_shape_lo = 0.5
.zratio_surface_shape_hi = 10

# Largest diagonal rate the isolated-edge routing below is measured at. Every
# gate in this program was scored at eta 1 and 2, and mediation grows with eta
# (measured at shape 10: eta 2 exceeds eta 1 by ~3.3x, so the bound is set at
# the eta-2 end and does not transfer upward by argument). Past this the same
# route deploys -- the additive alternative is no better there and one rule is
# better than two -- but the bound is not claimed, and the user is told so.
.zratio_mediation_off_eta_hi = 2

# ------------------------------------------------------------------------------
# zratio_mediation_off
# ------------------------------------------------------------------------------
# TRUE when the fit deploys the isolated-edge ratio log(psi0) with the mediating
# correction switched off: the route past the top of the surface's validated
# shape range.
#
# The alternative there is the additive saddle, which is not a coarser version
# of the correction but a broken one on common-neighbour mediating blocks: it
# returns essentially zero and discards the entire log-ratio (MEASURED at
# shape 10, eta 2, k = 20..42: additive error 0.0478 against a gold of 0.0478,
# 16x outside the 0.003-nat envelope). Serving log(psi0) instead is exact for an
# unmediated edge and drops only the mediation, and past shape 10 the Gamma
# diagonal concentrates the precision diagonal until mediation dies:
#
#   MEASURED max |gold - log(psi0)|, eta 2, block-Gibbs gold
#     shape 10   2.84e-04   (22 cells: both families, both eta, sizes 20-100)
#     shape 12   2.18e-04   (k = 42 and k = 100 at the measured shape-12 bump)
#     shape 15   1.37e-04   (k = 42)
#     shape 20   6.22e-05   (k = 42)
#
# so the whole error of this route is at most 2.84e-04 nats, roughly a tenth of
# the 0.003-nat envelope every accuracy claim in this program lives in. The
# decay is NOT pointwise monotone in shape (shape 12 sits above shape 10), so
# the claim rests on the measured band maximum and not on a monotonicity
# argument. The constants feeding psi0 are certified to 4.3e-08 through shape 20
# (nleg = 128; R/zratio_tables.R).
#
# One rule for both component families: mediation is negligible for both at
# these shapes, and two fallback routes would be interface surface with nothing
# to buy.
#
# This route is one-sided on purpose, and the asymmetry is the whole argument.
# Below .zratio_surface_shape_lo the additive path stays, and this route must
# NOT be extended down there. Mediation is what the route discards, and it grows
# as the shape falls -- MEASURED at k = 42, eta 2, the band maximum runs
#
#   shape           10        5        3        2
#   max mediation   2.8e-04   0.0408   0.161    0.307
#
# so the route above the range is justified by mediation dying, while below it
# the same route would discard something large. It would be measurably wrong by
# construction, not merely unvalidated. The additive kernel serving there has a
# known limitation of its own (it discards the ratio on common-neighbour blocks
# above a delta-dependent size, measured at 12-32 variables and out of reach on
# small models; certification/zratio_additive_collapse_map.R and
# zratio_collapse_reachability.R),
# and that is documented rather than traded for a worse approximation.
zratio_mediation_off = function(zc) {
  isTRUE(zc$alpha > .zratio_surface_shape_hi)
}

# ------------------------------------------------------------------------------
# zratio_anchor_grids
# ------------------------------------------------------------------------------
# The (size, density, sweeps) anchor grids for both families at one size cap.
# Sparse, law-informed placement: dense high-size tiers where the components the
# engine meets live, a low-density tail at small sizes, and two replicates
# throughout (the low-order fit denoises the Monte-Carlo noise across anchors).
#
# @param cap    Largest anchor size for this build.
# @param alpha  Gamma shape of the prior on the precision diagonal.
#
# Returns: list(cn = <grid>, bip = <grid>), columns n, d, sweeps.
# ------------------------------------------------------------------------------
zratio_anchor_grids = function(cap, alpha) {
  cn = rbind(
    expand.grid(n = c(4, 6, 8, 10, 12, 15, 18, 22, 26, 30), d = c(0.7, 0.8, 0.9, 1.0)),
    expand.grid(n = c(3, 4), d = c(0.5, 0.7, 0.85, 1.0)),
    expand.grid(n = c(4, 6, 8, 10, 12, 15), d = c(0.35, 0.5)),
    expand.grid(n = c(36, 42), d = c(0.8, 0.9)),
    expand.grid(n = c(52, 64, 80), d = c(0.8, 0.9))
  )
  cn = zratio_cap_tier(cn[cn$n <= cap, , drop = FALSE], cap, dens = c(0.8, 0.9))
  cn = rbind(cn, cn) # 2 reps

  bip = rbind(
    expand.grid(n = c(4, 6, 8, 10, 12, 14, 16, 18, 20, 22), d = c(0.55, 0.7, 0.85, 1.0)),
    expand.grid(n = c(30, 38, 52, 64, 80), d = c(0.7, 1.0))
  )
  bip = zratio_cap_tier(bip[bip$n <= cap, , drop = FALSE], cap, dens = c(0.7, 1.0))
  bip = rbind(bip, bip)

  # The cost of one anchor grows with n^3 times its sweeps, so the larger
  # anchors get fewer sweeps. At a shape above 1 an anchor gets twice the
  # sweeps, and at a shape below 1 four times. Both rules are the same for the
  # two families.
  shape_factor = if(abs(alpha - 1) < 1e-12) 1L else if(alpha < 1) 4L else 2L
  lapply(list(cn = cn, bip = bip), function(grid) {
    by_size = ifelse(grid$n >= 46, 600L, ifelse(grid$n >= 32, 800L, 1000L))
    grid$sweeps = shape_factor * by_size
    grid
  })
}

# ------------------------------------------------------------------------------
# zratio_anchor_grids_empty
# ------------------------------------------------------------------------------
# TRUE when a size cap admits no anchors in one of the two families, so there is
# no surface to fit. A bipartite bridge needs 2 + 2 nodes, so its grid starts at
# size 4 and filters to nothing at a cap of 3 or less.
#
# Nothing is given up there. A mediating block excludes the toggled edge's own
# two endpoints, so at these caps every component is a single node or a single
# bridge -- below the surface's size_min, where the additive path the engine
# keeps is exact (see SurfaceFamily in src/models/ggm/zratio_engine.h). The
# families are genuinely empty, not un-anchored, and a NULL surface is the
# honest answer rather than a failed build.
#
# @param cap  Largest anchor size for this build.
#
# Returns: TRUE when either family's grid is empty.
# ------------------------------------------------------------------------------
zratio_anchor_grids_empty = function(cap) {
  grids = zratio_anchor_grids(cap, alpha = 1)
  nrow(grids$cn) == 0L || nrow(grids$bip) == 0L
}

# Trained size-hull cap for the anchor build. Components larger than this are
# extended along the surface's boundary slope at deploy, which is accurate but
# unanchored, so the cap sets where measured accuracy ends: at 80 the reachable
# giant of an ordinary large fit sits inside the hull, and the one-time build
# stays at 24 s serial (2 s on four cores at the small caps a modest fit uses).
# The build default and every sampler call site size through this one value, so
# the cap cannot drift between them.
.zratio_surface_size_cap = 80L

# Fits the two functions, one per kind of component, that predict a
# component's two moments from its size and density, for the constants `zc`
# from zratio_cell_constants(). Returns list(cn = <family>, bip = <family>),
# at a shape other than 1 with the elements q, q_small and tables that
# ZRatioEngine::set_surface describes, or NULL when the shape is outside
# [.zratio_surface_shape_lo, .zratio_surface_shape_hi] or max_size is too
# small to fit them. max_size is the largest component size the two functions
# are fitted on.
# `verbose` governs the build announcement and the completion line. It
# defaults to the bgms.verbose option; zratio_attach_surface passes the fit's
# own flag.
zratio_build_surfaces = function(zc, max_size = .zratio_surface_size_cap,
                                 cores = 1L, seed0 = 700000L,
                                 verbose = isTRUE(
                                   getOption("bgms.verbose", TRUE)
                                 )) {
  if(zc$alpha < .zratio_surface_shape_lo ||
    zc$alpha > .zratio_surface_shape_hi) {
    return(NULL)
  }
  cap = as.integer(max_size)
  general_shape = abs(zc$alpha - 1) > 1e-12
  # With three variables the ratio is exact at shape 1 only. The smallest grid
  # for which the functions can be fitted has size 4.
  if(general_shape) cap = max(cap, 4L)
  if(zratio_anchor_grids_empty(cap)) {
    return(NULL)
  }

  # The worker count is settled once, here, from the argument. Everything below
  # -- the branch choice, the announcement, the cluster -- reads this one value,
  # so a caller's `cores` cannot be one number in the decision and another at
  # the constructor.
  cores = normalize_parallel_cores(cores)

  # Get-or-build: the build is data-independent, so a repeat fit of the same
  # cell returns the cached surface (session memory first, then disk) instead of
  # re-running the anchor sweeps. Disable with
  # options(bgms.correction_table_cache = FALSE).
  use_cache = correction_cache_enabled()
  cache_file = NULL
  if(use_cache) {
    # The package version is part of the key: a release that changes the anchor
    # grids, the basis, or the fit must not be served a surface cached by an
    # earlier version. The vN tag does the same within a version, and is raised
    # whenever the grids or the fit change during development.
    key = sprintf(
      "zratio_surf_v3_%s_delta%.8g_eta%.8g_alpha%.8g_%s_ms%d_sd%d",
      as.character(utils::packageVersion("bgms")),
      as.numeric(zc$delta), as.numeric(zc$eta), as.numeric(zc$alpha),
      as.character(zc$slab), as.integer(cap), as.integer(seed0)
    )
    hit = get0(key, envir = .zratio_surface_cache, inherits = FALSE)
    if(!is.null(hit)) {
      return(hit)
    }
    cache_dir = correction_cache_dir()
    cache_file = file.path(cache_dir, paste0(key, ".rds"))
    if(file.exists(cache_file)) {
      surf = tryCatch(readRDS(cache_file), error = function(e) NULL)
      if(!is.null(surf)) {
        assign(key, surf, envir = .zratio_surface_cache)
        return(surf)
      }
    }
  }

  # The anchors self-seed per job (zratio_anchor_cn/bip call set.seed),
  # which runs in-process at the default cores = 1 and would otherwise leave the
  # caller's .Random.seed advanced after every fit.
  restore_rng_on_exit()

  grids = zratio_anchor_grids(cap, zc$alpha)
  cn_jobs = grids$cn
  bip_jobs = grids$bip

  # One scheduling pool over both families, heaviest job first with dynamic
  # assignment (mc.preschedule = FALSE): anchor cost scales ~ n^3 * sweeps and
  # spans ~1000x across the grid, so static per-worker chunks leave cores idle
  # behind the giants, and a separate bip pass cannot fill the CN tail. Each
  # job keeps the seed it had in its own family grid and the anchor rows are
  # reassembled in grid order, so the fitted surfaces are identical for any
  # core count and any schedule.
  cn_jobs$fam = "cn"
  cn_jobs$seed = seed0 + seq_len(nrow(cn_jobs))
  bip_jobs$fam = "bip"
  bip_jobs$seed = seed0 + 100000L + seq_len(nrow(bip_jobs))
  jobs = rbind(cn_jobs, bip_jobs)
  ord = order(-(as.numeric(jobs$n)^3 * jobs$sweeps))
  job_fun = function(k) {
    if(jobs$fam[k] == "cn") {
      zratio_anchor_cn(jobs$n[k], jobs$d[k], zc, jobs$sweeps[k], 200L, jobs$seed[k])
    } else {
      zratio_anchor_bip(jobs$n[k], jobs$d[k], zc, jobs$sweeps[k], 200L, jobs$seed[k])
    }
  }
  # Fork where available; on Windows (no fork) use a socket cluster instead,
  # but only for builds big enough to repay the ~1-2s worker launch -- below
  # the size-16 grid tier the whole serial build is cheaper than the cluster
  # start. Both schedules are dynamic and jobs self-seed, so every path
  # returns identical surfaces. options(bgms.prior_normalizing_ratio_psock)
  # forces the cluster branch on or off (tests; forking-hostile unix hosts).
  psock = getOption("bgms.prior_normalizing_ratio_psock", NULL)
  use_psock = if(is.null(psock)) {
    .Platform$OS.type != "unix" && cores > 1L && max(jobs$n) >= 16
  } else {
    isTRUE(psock) && cores > 1L
  }
  # The cache missed, so the surfaces are about to be built for real; announce
  # the one-time cost so the pre-chain pause is not silent. n_workers is the
  # parallelism actually used, which drops to 1 on the Windows serial tier.
  n_workers = if(use_psock || .Platform$OS.type == "unix") cores else 1L
  verbose = isTRUE(verbose)
  if(verbose) {
    message(
      "Hierarchical prior specification: building the approximation of the ",
      "ratio of normalizing constants (", cap, " variables, ", n_workers,
      if(n_workers == 1L) " core)." else " cores)."
    )
  }
  t0 = proc.time()[["elapsed"]]
  res = vector("list", nrow(jobs))
  if(use_psock) {
    cl = parallel::makePSOCKcluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    res[ord] = parallel::parLapplyLB(cl, ord, job_fun)
  } else {
    mc = if(.Platform$OS.type == "unix") cores else 1L
    res[ord] = parallel::mclapply(
      ord, job_fun,
      mc.cores = mc, mc.preschedule = FALSE
    )
  }
  # An anchor job returns a one-row data frame, or NULL when the oracle did
  # not converge; rbind drops the NULLs. A worker that died comes back from
  # mclapply as a try-error, which rbind would coerce into a character matrix,
  # so keep only the data frames.
  is_row = vapply(res, is.data.frame, logical(1))
  cn_rows = do.call(rbind, res[is_row & jobs$fam == "cn"])
  bip_rows = do.call(rbind, res[is_row & jobs$fam == "bip"])

  if(is.null(cn_rows) || is.null(bip_rows)) {
    return(NULL)
  }
  cn = zratio_fit_surface_family(cn_rows)
  bip = zratio_fit_surface_family(bip_rows)
  if(is.null(cn) || is.null(bip)) {
    return(NULL)
  }
  surf = list(cn = cn, bip = bip)
  if(general_shape) {
    surf$q = zratio_fit_surface_family(data.frame(
      cn_rows[c("size", "dens")],
      S1 = cn_rows$q_mean, S2 = cn_rows$q_var
    ))
    surf$q_small = t(vapply(1:2, function(n) {
      nodes = seq_len(n) - 1
      r = zratio_block_oracle_moments(
        1L - diag(n), nodes, nodes, zc$addc, zc$tg, zc$ihat, zc$ghat, zc$wt,
        zc$psi0, zc$delta, zc$eta, 20000L, 200L, seed0 - n,
        slab_cauchy = identical(zc$slab, "cauchy"), alpha = zc$alpha
      )
      c(r$q_mean, r$q_var)
    }, numeric(2)))

    # Tables of the log normalizing constants without and with the edge (i, j),
    # with q1, q2, c and r as in ShapeTables (src/models/ggm/zratio_engine.h).
    # The constants are averages of
    #   N(c) = int int ((x1 + q1) (x2 + q2))^(alpha - 1) exp(-eta (x1 + x2))
    #          (x1 x2 - c^2)^delta dx1 dx2
    #   D(c) = int f(k) N(c - k) dk, with f the interaction prior.
    # The tables hold log N and log D at c = r sqrt(q1 q2), and the logs of the
    # averages of N and D over r. The distribution of r is approximated by a
    # symmetric one with r^2 ~ Beta(1 / 2, (1 / v - 1) / 2), where v = E[r^2].
    eta = zc$eta
    # Gauss nodes and weights from the recurrence coefficients of a distribution.
    gauss = function(a, b) {
      m = diag(a, length(a))
      i = seq_along(b)
      m[cbind(i, i + 1)] = m[cbind(i + 1, i)] = sqrt(b)
      e = eigen(m, symmetric = TRUE)
      list(x = e$values, w = e$vectors[1, ]^2)
    }
    nq = 41
    q_step = 10 / sqrt(eta) / (nq - 1)
    q = (q_step * (seq_len(nq) - 1))^2

    # log N on a grid of c. x1 is on a log grid, and x2 = c^2 / x1 + t with
    # Gauss-Laguerre nodes for t.
    u = seq(log(1e-7 / eta), log((160 + 8 * zc$alpha) / eta), length.out = 160)
    lag = zratio_gauss_quad(32, "laguerre", glag_a = zc$delta)
    root_c = seq(0, sqrt(max(q)), length.out = 161)
    q1_part = outer(exp(u), q, "+")^(zc$alpha - 1)
    log_n = vapply(root_c^2, function(cc) {
      low = cc^2 / exp(u)
      q2_part = vapply(q, function(v) {
        drop(outer(low + v, lag$nodes / eta, "+")^(zc$alpha - 1) %*% lag$weights)
      }, numeric(length(u)))
      # The factor exp(2 eta c) keeps the sum away from zero at a large c.
      w = exp((zc$delta + 1) * u - eta * (exp(u) + low - 2 * cc))
      log(as.vector(crossprod(q1_part * w, q2_part))) - 2 * eta * cc
    }, numeric(nq^2))

    h = 0.04 / max(eta, 1)
    fine = seq(0, max(q), by = h)
    f = if(identical(zc$slab, "cauchy")) dcauchy else dnorm
    f_mat = h * (outer(root_c^2, fine, function(a, b) f(a - b) + f(a + b)))
    f_mat[, 1] = f_mat[, 1] / 2

    nr = 41
    root_v = seq(0, 1, length.out = nr)
    k = seq_len(79)
    r_nodes = lapply(pmin(pmax(root_v^2, 1e-6), 1 - 1e-6), function(v) {
      b = k * (k + 1 / v - 3) / ((2 * k + 1 / v - 2) * (2 * k + 1 / v - 4))
      b[1] = v # the general expression is 0 / 0 at v = 1 / 2
      gauss(numeric(length(k) + 1), b)
    })
    r_abs = abs(vapply(r_nodes, `[[`, numeric(length(k) + 1), "x"))
    r_w = vapply(r_nodes, `[[`, numeric(length(k) + 1), "w")
    out = array(0, c(nr, nq, nq, 4))
    for(a in seq_len(nq)) {
      for(b in seq_len(a)) {
        n_fun = stats::splinefun(root_c, log_n[a + nq * (b - 1), ])
        d_fun = stats::splinefun(root_c, log(drop(f_mat %*% exp(n_fun(sqrt(fine))))))
        scale = sqrt(q[a] * q[b])
        at_nodes = sqrt(scale * r_abs)
        values = cbind(
          log(colSums(r_w * exp(n_fun(at_nodes)))),
          log(colSums(r_w * exp(d_fun(at_nodes)))),
          n_fun(sqrt(scale * root_v)), d_fun(sqrt(scale * root_v))
        )
        out[, a, b, ] = out[, b, a, ] = values
      }
    }

    # Gauss nodes for a Gamma variable with mean 1 and variance v.
    var_step = 0.01
    i = 0:4
    gam = lapply(seq(0, 4, by = var_step), function(v) {
      gauss(1 + 2 * i * v, i[-1] * v * (1 + (i[-1] - 1) * v))
    })
    surf$tables = list(
      mean_absent = out[, , , 1], mean_present = out[, , , 2],
      at_r_absent = out[, , , 3], at_r_present = out[, , , 4],
      r_step = root_v[2], q_step = q_step,
      gamma_x = vapply(gam, function(g) pmax(g$x, 0), numeric(length(i))),
      gamma_w = vapply(gam, `[[`, numeric(length(i)), "w"), var_step = var_step
    )
  }
  if(verbose) {
    secs = proc.time()[["elapsed"]] - t0
    message(
      "Hierarchical prior specification: the approximation is built (",
      if(secs < 1) "< 1s" else paste0(round(secs), "s"), ")."
    )
  }
  if(use_cache) {
    assign(key, surf, envir = .zratio_surface_cache)
    tryCatch(
      {
        dir.create(dirname(cache_file), recursive = TRUE, showWarnings = FALSE)
        saveRDS(surf, cache_file)
      },
      error = function(e) NULL
    )
  }
  surf
}

# Returns the value of the option `new`. When that option is not set and the
# deprecated option `old` is, the value of `old` is returned with a deprecation
# warning. When neither is set, `default` is returned.
renamed_option = function(new, old, default) {
  value = getOption(new)
  if(is.null(value) && !is.null(getOption(old))) {
    lifecycle::deprecate_warn(
      "0.2.0.1", I(paste0("The option `", old, "`")),
      I(paste0("the option `", new, "`")),
      user_env = globalenv()
    )
    value = getOption(old)
  }
  if(is.null(value)) default else value
}

# Parallelism for the one-time surface build. Anchors self-seed per job, so the
# result is independent of the core count; only the wall time changes. Defaults
# to the fit's own `cores`: the build runs before the chains launch, so those
# cores are idle during exactly this window.
# options(bgms.prior_normalizing_ratio_cores) overrides. Unix parallelizes by
# forking; Windows by a socket cluster on large builds (small ones run serially
# there -- see zratio_build_surfaces).
zratio_surface_build_cores = function(fit_cores) {
  # No default: every call site states the width it means, so a build cannot
  # end up at the option's value because nobody said anything.
  fallback = suppressWarnings(as.integer(fit_cores))
  if(length(fallback) != 1L || is.na(fallback) || fallback < 1L) fallback = 1L
  cores = renamed_option(
    "bgms.prior_normalizing_ratio_cores", "bgms.zratio_surface_cores",
    fallback
  )
  cores = suppressWarnings(as.integer(cores))
  if(length(cores) != 1L || is.na(cores) || cores < 1L) cores = 1L
  normalize_parallel_cores(cores)
}

# Prints why no approximation was built: the shape is above the checked range,
# below it, there are too few variables, or the build failed.
#
# @param zc    Cell constants.
# @param size  Size cap the build was asked for; NA when unknown, which skips
#              the too-small branch.
zratio_surface_fence_message = function(zc, size = NA_integer_) {
  if(zratio_mediation_off(zc)) {
    message(
      "Hierarchical prior specification: the shape of the Gamma prior on the ",
      "precision diagonal (", format(zc$alpha), ") is above ",
      format(.zratio_surface_shape_hi), ", the largest shape at which the ",
      "approximation of the ratio of normalizing constants was compared with ",
      "an MCMC reference. The fit uses for every edge the ratio of an edge ",
      "whose two variables have no other edges, so the effect of the other ",
      "edges on the ratio is left out."
    )
    if(zc$eta > .zratio_mediation_off_eta_hi) {
      message(
        "Hierarchical prior specification: the effect of the other edges on ",
        "the ratio was computed at eta 1 and ",
        format(.zratio_mediation_off_eta_hi), " and was larger at ",
        format(.zratio_mediation_off_eta_hi), ". This fit has eta = ",
        format(zc$eta), ". Here eta is the scale of the interaction prior ",
        "times the rate of the Gamma prior on the precision diagonal."
      )
    }
  } else if(zc$alpha < .zratio_surface_shape_lo) {
    message(
      "Hierarchical prior specification: the shape of the Gamma prior on the ",
      "precision diagonal (", format(zc$alpha), ") is below ",
      format(.zratio_surface_shape_lo), ", the smallest shape at which the ",
      "approximation of the ratio of normalizing constants was compared with ",
      "an MCMC reference. The fit uses a simpler approximation. At the ",
      "shapes where both were compared with the reference, it was less ",
      "accurate than the first for edges whose two variables have neighbours ",
      "in common."
    )
  } else if(!is.na(size) && zratio_anchor_grids_empty(as.integer(size))) {
    message(
      "Hierarchical prior specification: with ", as.integer(size),
      " variables the ratio of normalizing constants is computed exactly, so ",
      "no approximation is built."
    )
  } else {
    message(
      "Hierarchical prior specification: building the approximation of the ",
      "ratio of normalizing constants failed. The fit uses a simpler ",
      "approximation, which is less accurate. ",
      "fit$prior_normalizing_ratio_accuracy reports how it compares with a ",
      "Monte Carlo estimate of the ratio in this fit."
    )
  }
}

# ------------------------------------------------------------------------------
# zratio_spec_list
# ------------------------------------------------------------------------------
# The `zratio` spec one fit hands the sampler: the cell's constants, its
# (delta, eta, alpha, slab) identity, the trust-gauge sweep count, and the
# routing R resolved. The C++ side reads it in exactly one place
# (zratio_engine_from_spec, src/models/ggm/zratio_engine.h), which the GGM
# sampler, the mixed sampler, and the deployed-route test entry all share.
#
# `mediation_off` travels with the constants rather than being re-derived
# downstream: R owns the deployment policy, the engine deploys what it is
# handed. The one time that rule was broken -- the engine keeping its own copy
# of the shape range -- R widened the range, C++ did not, and every non-unit
# shape silently took the wrong branch.
#
# @param zc            Cell constants from zratio_cell_constants.
# @param gauge_sweeps  In-chain trust-gauge assessment sweeps (0 = off).
#
# Returns: the spec list, before any surface is attached.
# ------------------------------------------------------------------------------
zratio_spec_list = function(zc, gauge_sweeps) {
  list(
    addc = zc$addc, tg = zc$tg, ihat = zc$ihat, ghat = zc$ghat,
    wt = zc$wt, psi0 = zc$psi0,
    delta = zc$delta, eta = zc$eta, alpha = zc$alpha, slab = zc$slab,
    gauge_sweeps = gauge_sweeps,
    mediation_off = zratio_mediation_off(zc)
  )
}

# Build the absolute-moment surface for cell `zc`, sized on `size` variables.
# On a successful build, attach it to the `zratio` spec. Otherwise keep the
# route the spec already carries (isolated-edge past the validated shape range,
# additive elsewhere) and message the reason when `verbose`. The same flag
# governs the build's own announcement.
# Centralizes the size cap, cores policy, and fence message the GGM, mixed, and
# prior sampler paths share. Returns the (possibly surface-carrying) `zratio`
# list.
zratio_attach_surface = function(zratio, zc, size, cores, verbose = FALSE) {
  max_size = min(size, .zratio_surface_size_cap)
  surf = zratio_build_surfaces(
    zc,
    max_size = max_size, cores = cores, verbose = verbose
  )
  if(!is.null(surf)) {
    zratio$surface = surf
  } else if(isTRUE(verbose)) {
    zratio_surface_fence_message(zc, size = max_size)
  }
  zratio
}

# Number of in-chain trust-gauge assessment sweeps. The gauge is a post-sampling
# diagnostic (chain_runner.cpp) and runs by default;
# options(bgms.prior_normalizing_ratio_accuracy_sweeps = 0L) is the off switch.
# Its cost is fixed per chain (two sweeps, each referencing a capped number of
# edge moves), so it does not scale with iter:
# nothing on a sparse posterior, where no mediating block is non-trivial and the
# ratio is exact, and seconds on a dense large-q one. sample_ggm_prior() reads
# the same option (its prior_normalizing_ratio_accuracy argument is the on/off
# switch, not the precision), so the prior chain and the deployed path audit
# alike.
zratio_gauge_sweeps = function() {
  n = renamed_option(
    "bgms.prior_normalizing_ratio_accuracy_sweeps", "bgms.zratio_gauge_sweeps",
    2L
  )
  n = suppressWarnings(as.integer(n))
  if(length(n) != 1L || is.na(n) || n < 0L) n = 0L
  n
}
