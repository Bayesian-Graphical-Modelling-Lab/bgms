# Constants of the approximation of the ratio of normalizing constants under
# the hierarchical prior specification, for one prior setting:
#   - psi0, the ratio for a pair of variables without neighbours,
#   - addc, six constants for one shared neighbour, for two connected shared
#     neighbours and for a bridge (an edge between a neighbour of one variable
#     and a neighbour of the other),
#   - ihat and ghat, two transform tables on a frequency grid.
# The calculations are for an interaction prior with scale 1, a Gamma prior on
# the precision diagonal with shape alpha and rate eta, and determinant power
# delta. A prior with interaction scale s and Gamma rate r gives the same
# ratio as this one with eta = s * r. The ratio depends on the prior only
# through delta, eta, alpha and the family of the interaction prior.
# nu = alpha + delta throughout. The Cauchy interaction prior is used as a
# normal with variance omega, where omega is inverse Gamma(1/2, 1/2). omega is
# called the mixing variance below.
#
# Apart from the transform table at shapes other than 1, the integrals are
# trapezoid sums on a log scale, with grids that follow the prior: over log y
# for a diagonal element y of the precision matrix, over log omega for a
# mixing variance, and over log t for a frequency t.

# Nodes and weights of the Gauss-Laguerre rule with n points, for the weight
# x^power e^(-x) on (0, Inf). The nodes are the eigenvalues of the Jacobi
# matrix of the Laguerre polynomials (Golub-Welsch).
gauss_laguerre = function(n, power = 0) {
  index = seq_len(n - 1)
  jacobi = diag(2 * seq_len(n) - 1 + power)
  off_diagonal = sqrt(index * (index + power))
  jacobi[cbind(index, index + 1)] = off_diagonal
  jacobi[cbind(index + 1, index)] = off_diagonal
  eig = eigen(jacobi, symmetric = TRUE)
  ascending = order(eig$values)
  list(
    nodes = eig$values[ascending],
    weights = gamma(power + 1) * eig$vectors[1, ascending]^2
  )
}

# Spike pair integral
#   I_spike(c) = int int (s1 s2)^(alpha - 1) (s1 s2 - c^2)_+^delta
#                        e^{-beta (s1 + s2)} ds1 ds2,
# with limit Gamma(nu)^2 beta^{-2 nu} at c = 0, nu = delta + alpha. The
# product substitution w = sqrt(s1 s2) reduces it to
#   I_spike(c) = 4 int_{|c|}^Inf w^(2 alpha - 1) (w^2 - c^2)^delta
#                                K_0(2 beta w) dw,
# evaluated with the exponentially scaled Bessel so the integrand stays
# O(1): shifting w = |c| + s pulls out e^{-2 beta |c|} and leaves
#   4 e^{-2 beta c} int_0^Inf s^delta [(c + s)^(2 alpha - 1)
#     (s + 2 c)^delta K0_scaled(2 beta (c + s))] e^{-2 beta s} ds,
# a smooth remainder under the generalized Gauss-Laguerre weight
# s^delta e^{-2 beta s}, vectorized across the c grid.
zratio_ispike = function(c_val, delta, beta, alpha = 1) {
  nu = delta + alpha
  ac = abs(c_val)
  out = numeric(length(ac))
  small = ac < 1e-8
  out[small] = gamma(nu)^2 * beta^(-2 * nu)
  if(any(!small)) {
    a = ac[!small]
    gl = gauss_laguerre(96, power = delta)
    s = gl$nodes / (2 * beta)
    w = gl$weights / (2 * beta)^(delta + 1)
    cs = outer(a, s, "+")
    f = cs^(2 * alpha - 1) * outer(2 * a, s, "+")^delta *
      besselK(2 * beta * cs, 0, expon.scaled = TRUE)
    out[!small] = 4 * exp(-2 * beta * a) * as.numeric(f %*% w)
  }
  out
}

# E[omega^k (a + b omega)^-p] for the six pairs (k, p) in the block constants,
# returned as q<k>_<2p>. Under the normal interaction prior omega = 1. Under
# the Cauchy prior omega is the mixing variance, for which
#   E[omega^k (a + b omega)^-p] = 2^(p - k) / sqrt(pi) (2 a)^-p I_j(z),
#   I_j(z) = int_0^Inf t^j e^-t (t + z)^-p dt,  z = b / (2 a),  j = p - k - 1/2.
# I_0 is an incomplete Gamma function: pnorm() gives it for p = 1/2 and its
# recurrence for p = 3/2 and 5/2. I_1 and I_2 follow from t = (t + z) - z. The
# recurrence loses digits as z grows. Above z = 50 the asymptotic series in
# 1 / z is used.
zratio_leg_mixture = function(a, b, slab) {
  if(slab == "normal") {
    s = a + b
    return(list(
      q0_1 = s^-0.5, q0_3 = s^-1.5, q1_3 = s^-1.5,
      q0_5 = s^-2.5, q1_5 = s^-2.5, q2_5 = s^-2.5
    ))
  }
  z = b / (2 * a)
  big = z > 50
  zs = ifelse(big, 1, z)
  m1 = 2 * sqrt(pi) * exp(zs + stats::pnorm(-sqrt(2 * zs), log.p = TRUE))
  m3 = 2 * (zs^-0.5 - m1)
  m5 = (2 / 3) * (zs^-1.5 - m3)
  # i<j>_<2p> = I_j(z) at power p.
  i0_1 = m1
  i0_3 = m3
  i1_3 = m1 - zs * m3
  i0_5 = m5
  i1_5 = m3 - zs * m5
  i2_5 = m1 - 2 * zs * m3 + zs^2 * m5
  if(any(big)) {
    zb = z[big]
    series = function(j, p) {
      total = 0
      term = gamma(j + 1) * zb^-p
      for(n in 0:40) {
        total = total + term
        term = -term * (p + n) * (j + n + 1) / ((n + 1) * zb)
      }
      total
    }
    i0_1[big] = series(0, 0.5)
    i0_3[big] = series(0, 1.5)
    i1_3[big] = series(1, 1.5)
    i0_5[big] = series(0, 2.5)
    i1_5[big] = series(1, 2.5)
    i2_5[big] = series(2, 2.5)
  }
  front = function(k, p) 2^(p - k) / sqrt(pi) * (2 * a)^-p
  list(
    q0_1 = front(0, 0.5) * i0_1,
    q0_3 = front(0, 1.5) * i1_3, q1_3 = front(1, 1.5) * i0_3,
    q0_5 = front(0, 2.5) * i2_5, q1_5 = front(1, 2.5) * i1_5,
    q2_5 = front(2, 2.5) * i0_5
  )
}

# The grids of the trapezoid sums are cut off where the integrand is about
# exp(-.log_tail_cutoff) times its largest value, at step 1.
.log_tail_cutoff = 30

# Grid for an integral over the coupling k between two variables with diagonal
# elements whose product is b^2, for a vector b. The integrand is
# f(k) (1 - k^2 / b^2)^delta times an even function of k, with f the
# interaction prior, and k runs over (-b, b). The nodes are
# k = b tanh(c sinh(v)) with c = min(1, 1 / b) on an equally spaced grid of v,
# which resolves f near k = 0 and the edge of the interval at b. Returns the
# nodes (k >= 0), 1 - k^2 / b^2 at the nodes, and the weights, which hold f,
# (1 - k^2 / b^2)^delta and the factor 2 for the two signs of k.
zratio_coupling_grid = function(b, delta, slab, step, log_cutoff) {
  spacing = 0.25 * step
  v = seq(0, asinh(max(b, 1) * (log_cutoff / 2 + 1)), by = spacing)
  wv = spacing * cosh(v)
  wv[1] = wv[1] / 2
  cc = pmin(1, 1 / b)
  u = pmin(outer(cc, sinh(v)), log_cutoff / 2 + 1)
  k = b * tanh(u)
  rest = cosh(u)^-2
  fk = if(slab == "cauchy") dcauchy(k) else dnorm(k)
  list(
    k = k,
    rest = rest,
    weight = 2 * b * cc * fk * rest^(delta + 1) * rep(wv, each = length(b))
  )
}

# psi0, the ratio for a pair of variables without neighbours:
#   psi0 = 1 / int f(k) h(k) dk,  h(k) = E[(1 - k^2 / (Y1 Y2))_+^delta],
# with Y1 and Y2 independent Gamma(nu, eta). W = sqrt(Y1 Y2) has the density
# w^(2 nu - 1) K_0(2 eta w) divided by Gamma(nu)^2 / (4 eta^(2 nu)), and
# psi0 = 1 / E[g(W)] with g(w) the integral of f(k) (1 - k^2 / w^2)^delta over
# (-w, w). A `step` above 1 widens every spacing and shortens every range, and
# a `step` below 1 does the opposite.
zratio_psi0 = function(delta, eta, alpha, slab, step = 1) {
  nu = alpha + delta
  log_cutoff = .log_tail_cutoff / step
  by = step * min(0.4, 0.84 / sqrt(2 * nu))
  s = seq(
    log(min(1, nu / eta)) - sqrt(log_cutoff / nu) - log_cutoff / (2 * nu + 1),
    log((2 * nu + sqrt(4 * log_cutoff * nu) + 2 * log_cutoff) / (2 * eta)),
    by = by
  )
  w = exp(s)
  lw = 2 * nu * s + log(besselK(2 * eta * w, 0, expon.scaled = TRUE)) -
    2 * eta * w
  g = rowSums(zratio_coupling_grid(w, delta, slab, step, log_cutoff)$weight)
  exp(
    2 * lgamma(nu) - log(4) - 2 * nu * log(eta) - max(lw) -
      log(by * sum(exp(lw - max(lw)) * g))
  )
}

# Constants for the blocks of one and two neighbours of a pair (i, j): one
# shared neighbour, two connected shared neighbours, and a bridge. For each
# block the two constants are the weighted means of tr(P) and tr(P^2), where P
# is the matrix whose trace is the conditional second moment of the indirect
# connection between i and j, and the weight is what integrating the rows of i
# and j out leaves. With K the block (y for one neighbour; y1, y2 and coupling
# k for two), t2 = 2 eta, and Omega the diagonal matrix of the mixing variances
# of the interactions of i (or of j) with the neighbours (identity for the
# normal interaction prior), the means over the mixing variances are:
#   one neighbour   of the weight y M0^2, of the weight times tr(P) y M1^2,
#                   of the weight times tr(P^2) y M2^2,
#                   M<k> = E[omega^k (y + t2 omega)^-(k + 1/2)]
#   bridge          the same with det(K) for y and, inside M, t2 times the
#                   other diagonal element for t2; tr(P) brings a factor k^2
#                   and tr(P^2) a factor k^4
#   two connected neighbours
#                   weight det(K) / sqrt(det(A_i) det(A_j)),
#                   P = G_i G_j,  G = Omega A^-1,  A = K + t2 Omega
# The prior weight of K is (y1 y2)^(alpha - 1) e^(-eta (y1 + y2)) det(K)^delta
# f(k). Under the Cauchy prior with two connected neighbours, the mixing
# variance of the interaction with the second neighbour is integrated in
# closed form and that of the first on a grid.
# Returns c(w1, w2, e1, e2, b1, b2), the two constants of each block.
# `step` is as in zratio_psi0.
zratio_block_constants = function(delta, eta, alpha, slab, step = 1) {
  nu = alpha + delta
  t2 = 2 * eta
  log_cutoff = .log_tail_cutoff / step
  # Diagonal element: weight y^(nu - 1) e^(-eta y) dy on a grid in log y.
  s = seq(
    log(min(t2, nu / eta)) - sqrt(2 * log_cutoff / nu) - log_cutoff / (nu + 1),
    log((nu + sqrt(2 * log_cutoff * nu) + 2 * log_cutoff) / eta),
    by = step * min(0.5, 0.84 / sqrt(nu))
  )
  y = exp(s)
  lw = nu * s - eta * y
  # The integrands hold inverse powers of y + t2 up to the fifth, which move
  # weight towards small y. A node is kept when its prior weight, with or
  # without the fifth power relative to its value at the prior mean nu / eta,
  # is within exp(-log_cutoff) of the largest prior weight.
  keep = lw + pmax(0, 5 * log((nu / eta + t2) / (y + t2))) > max(lw) - log_cutoff
  y = y[keep]
  wy = exp(lw[keep] - max(lw))
  ny = length(y)

  q = zratio_leg_mixture(y, t2, slab)
  node = c(sum(wy * y * q$q1_3^2), sum(wy * y * q$q2_5^2)) /
    sum(wy * y * q$q0_1^2)

  # Mixing variance of the interaction with the first neighbour, for two
  # connected neighbours.
  if(slab == "cauchy") {
    so = seq(
      -log(2 * (log_cutoff + 10)), log(max(1, max(y) / t2)) + log_cutoff,
      by = 0.5 * step
    )
    om = exp(so)
    wo = exp(-0.5 * so - 0.5 / om)
  } else {
    om = 1
    wo = 1
  }
  n_om = length(om)

  # Rows: two connected neighbours, bridge. Columns: weight, tr(P), tr(P^2).
  total = matrix(0, 2, 3)
  for(i in seq_len(ny)) {
    jj = i:ny
    y1 = y[i]
    y2 = y[jj]
    grid = zratio_coupling_grid(sqrt(y1 * y2), delta, slab, step, log_cutoff)
    k = as.numeric(grid$k)
    d = y1 * y2 * as.numeric(grid$rest)
    y2 = rep(y2, length.out = length(k))
    # Pairs with y2 > y1 stand for their mirror image too.
    wt = wy[i] * wy[jj] * ifelse(jj == i, 1, 2) * as.numeric(grid$weight)

    qa = zratio_leg_mixture(d, t2 * y2, slab)
    qb = zratio_leg_mixture(d, t2 * y1, slab)
    total[2, ] = total[2, ] + c(
      sum(wt * d * qa$q0_1 * qb$q0_1),
      sum(wt * d * k^2 * qa$q1_3 * qb$q1_3),
      sum(wt * d * k^4 * qa$q2_5 * qb$q2_5)
    )

    # Two connected neighbours. With oa and ob the mixing variances of the
    # interactions of i (or of j) with the first and the second neighbour,
    #   det(A) = (y1 + t2 oa) (y2 + t2 ob) - k^2,
    #   det(A) G = | oa (y2 + t2 ob)   -oa k            |
    #              | -ob k             ob (y1 + t2 oa)  |
    # Every entry is a0 + a1 ob, and the means over ob of det(A)^-p times
    # powers of ob come from zratio_leg_mixture() with
    # a = (y1 + t2 oa) y2 - k^2 and b = t2 (y1 + t2 oa).
    n_cell = length(k)
    oa = rep(om, each = n_cell)
    kk = rep(k, n_om)
    yy = rep(y2, n_om)
    e1 = y1 + t2 * oa
    qq = zratio_leg_mixture(e1 * yy - kk^2, t2 * e1, slab)
    over_oa = function(x) as.numeric(matrix(x, n_cell, n_om) %*% wo) / sum(wo)
    # Entries of det(A) G, each a0 + a1 ob.
    a0 = list(g11 = oa * yy, g12 = -oa * kk, g21 = 0, g22 = 0)
    a1 = list(g11 = oa * t2, g12 = 0, g21 = -kk, g22 = e1)
    # Mean over oa and ob of det(A)^(-1/2) times one entry of G, and
    # times the product of two entries.
    m1 = function(p) over_oa(a0[[p]] * qq$q0_3 + a1[[p]] * qq$q1_3)
    m2 = function(p, r) {
      over_oa(
        a0[[p]] * a0[[r]] * qq$q0_5 +
          (a0[[p]] * a1[[r]] + a1[[p]] * a0[[r]]) * qq$q1_5 +
          a1[[p]] * a1[[r]] * qq$q2_5
      )
    }
    # G_i and G_j are independent given K. The means of tr(G_i G_j) and of
    # tr(G_i G_j G_i G_j) are sums of products of these means.
    tr1 = m1("g11")^2 + 2 * m1("g12") * m1("g21") + m1("g22")^2
    tr2 = m2("g11", "g11")^2 + m2("g22", "g22")^2 +
      4 * m2("g11", "g12") * m2("g11", "g21") +
      4 * m2("g11", "g22") * m2("g12", "g21") +
      2 * m2("g12", "g12") * m2("g21", "g21") +
      4 * m2("g12", "g22") * m2("g21", "g22")
    total[1, ] = total[1, ] + c(
      sum(wt * d * over_oa(qq$q0_1)^2),
      sum(wt * d * tr1),
      sum(wt * d * tr2)
    )
  }
  c(node, total[1, 2:3] / total[1, 1], total[2, 2:3] / total[2, 1])
}

# Standardized cell for one fit's Z-ratio constants. The between-graph
# ratio depends on (delta, eta, alpha) only: eta is the user-specified
# standardized rate when the scale prior carries one, else
# pairwise_scale * scale_rate (the same number up to rounding), and alpha
# is the diagonal Gamma shape (1 for the exponential).
zratio_cell_constants = function(delta, pairwise_scale, scale_rate,
                                 scale_eta = NA_real_, scale_shape = 1,
                                 slab = "normal") {
  eta = zratio_eta(pairwise_scale, scale_rate, scale_eta)
  zratio_constants(delta, eta, alpha = scale_shape, slab = slab)
}

# The standardized diagonal rate a fit's prior block resolves to: the
# user-specified rate when the scale prior carries one, else
# pairwise_scale * scale_rate (the same number up to rounding). Its own function
# because the constants builder and the post-fit routing notice must agree on
# which cell a fit is in, and a rule copied into two places is a rule that
# drifts.
zratio_eta = function(pairwise_scale, scale_rate, scale_eta = NA_real_) {
  if(is.finite(scale_eta)) scale_eta else pairwise_scale * scale_rate
}

# Session cache for zratio_constants: one fit asks for the same prior setting
# more than once (sampler dispatch and diagnostics assembly).
zratio_constants_cache = new.env(parent = emptyenv())

# Constants of the approximation for one prior setting (delta, eta, alpha,
# slab): psi0, the six constants addc = (w1, w2, ce1, ce2, cb1, cb2), where
# ce is the constant of two connected shared neighbours minus twice that of
# one, and the transform tables ihat and ghat on the frequency grid tg with
# weights wt. Results are cached per setting for the session.
zratio_constants = function(delta, eta, alpha = 1, slab = "normal") {
  slab = match.arg(slab, c("normal", "cauchy"))
  key = paste(
    format(delta, digits = 17), format(eta, digits = 17),
    format(alpha, digits = 17), slab,
    sep = "_"
  )
  cached = zratio_constants_cache[[key]]
  if(!is.null(cached)) {
    return(cached)
  }
  nu = alpha + delta
  not_converged = function(what) {
    stop(
      "Numerical integration of the graph prior normalizing constants did ",
      "not converge for ", what, " (shape = ", format(alpha), ", eta = ",
      format(eta), ", delta = ", format(delta), ", interaction prior = ",
      slab, "). The hierarchical prior specification cannot be evaluated ",
      "reliably with these settings. Use other prior settings or the joint ",
      "prior specification.",
      call. = FALSE
    )
  }
  # Evaluates a rule on grids that each have every spacing 1.25 times narrower
  # than the one before and longer ranges, and returns the first value that
  # differs by less than 1e-3, relative, from the value on the grid before it.
  # The tolerance is the same for psi0 and for the six constants. For psi0, a
  # relative error of 1e-3 moves the log odds of an edge by 1e-3.
  refine = function(rule, what) {
    coarse = rule(1.25)
    for(step in 1.25^-(0:3)) {
      value = rule(step)
      if(isTRUE(all(abs(coarse / value - 1) < 1e-3))) {
        return(value)
      }
      coarse = value
    }
    not_converged(what)
  }
  psi0 = refine(
    function(step) zratio_psi0(delta, eta, alpha, slab, step),
    "the ratio for a pair of variables without neighbours"
  )
  block = refine(
    function(step) zratio_block_constants(delta, eta, alpha, slab, step),
    "the constants for the neighbours of a pair of variables"
  )
  shape_is_one = abs(alpha - 1) < 1e-12
  if(shape_is_one) {
    # h has the transform (1 + t^2 / (4 eta^2))^-(nu + 1/2), up to a constant
    # that cancels.
    log_spacing = 0.25
    tg = exp(seq(
      log(min(2 * eta, 1)) - 21, log(2 * eta) + 21 / (2 * nu),
      by = log_spacing
    ))
    wt = log_spacing * tg
    ihat = (1 + (tg / (2 * eta))^2)^(-nu - 0.5)
  } else {
    # Cosine transform of I_spike on a fixed grid that does not follow the
    # prior. The table can be inaccurate, and at large shapes it is not finite.
    # A fit reads it only at shapes up to .zratio_surface_shape_hi
    # (zratio_mediation_off).
    cg = seq(0, 40, length.out = 8001)
    wc = rep(cg[2], length(cg))
    wc[c(1, length(cg))] = cg[2] / 2
    spike = zratio_ispike(cg, delta, eta, alpha)
    if(!isTRUE(spike[length(cg)] < 1e-6 * spike[1])) {
      warning(
        "Hierarchical prior specification: an integral in the approximation ",
        "of the ratio of normalizing constants is computed on a fixed grid, ",
        "and for this prior (delta = ", format(delta), ", eta = ", format(eta),
        ", shape = ", format(alpha), ") it is not close to zero at the end ",
        "of the grid. The approximation may be less accurate.",
        call. = FALSE
      )
    }
    tg = seq(0, 160, length.out = 801)
    wt = rep(tg[2], length(tg))
    wt[c(1, length(tg))] = tg[2] / 2
    ihat = vapply(tg, function(t) 2 * sum(wc * cos(t * cg) * spike), 0)
  }
  # G is I_spike convolved with the interaction prior, and the transform of a
  # convolution is a product.
  ghat = ihat * if(slab == "cauchy") exp(-tg) else exp(-tg^2 / 2)
  # On the frequency grid psi0 is the ratio of the two plain sums.
  if(shape_is_one &&
    !isTRUE(abs(sum(wt * ihat) / sum(wt * ghat) / psi0 - 1) < 1e-4)) {
    not_converged("the tables on the frequency grid")
  }
  out = list(
    delta = delta,
    eta = eta,
    alpha = alpha,
    slab = slab,
    addc = block - c(0, 0, 2 * block[1:2], 0, 0),
    tg = tg,
    ihat = ihat,
    ghat = ghat,
    wt = wt,
    psi0 = psi0
  )
  assign(key, out, envir = zratio_constants_cache)
  out
}
