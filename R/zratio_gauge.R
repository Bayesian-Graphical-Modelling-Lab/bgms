#' @title Summarize the Accuracy of the Hierarchical Prior Approximation
#'
#' @description Under the hierarchical prior specification the sampler decides
#' each edge with an approximation of the ratio of normalizing constants. After
#' sampling, each chain runs a few extra sweeps of edge moves. For moves in
#' these sweeps, the acceptance probability computed with the approximation is
#' compared with the one computed with a Monte Carlo estimate of the ratio.
#' The stored draws are not changed. This function reports two statistics per
#' chain:
#' \describe{
#'   \item{\code{flip_rate}}{The estimated fraction of edge decisions that
#'     would come out differently with the Monte Carlo estimate. A chain is
#'     flagged when
#'     \code{flip_rate} exceeds \code{threshold} by more than the Monte Carlo
#'     error of that estimate.}
#'   \item{\code{harm_pred}}{The predicted shift of the mean posterior
#'     inclusion probability caused by the measured error. A chain is flagged
#'     when \code{harm_pred} exceeds \code{harm_threshold} and the measured
#'     error is more than twice its standard error. It is computed for
#'     Bernoulli and Beta-Bernoulli edge priors and is \code{NA} otherwise.}
#' }
#'
#' The function reads the \code{zratio$gauge} element of each chain's sampler
#' output; it does not use the stored draws.
#'
#' @details
#' The comparison is made only for an edge move whose ratio depends on two or
#' more other variables. For other moves the approximation is exact. In a
#' sparse graph few or no moves qualify, and the result can be empty.
#'
#' Each sweep makes the comparison for a limited number of moves, so in a
#' dense graph on many variables these are a small sample: \code{n_ref} of the
#' \code{n_ent} that qualify, with the rest counted in \code{n_capped}. An
#' error with the same sign for every edge shows up in such a sample. An error
#' on a few specific edges may not.
#'
#' \code{harm_pred} is \code{|mean(m_e s_e)| * A}. Here \code{s_e} is the error
#' of the approximated log ratio in compared move \code{e}, and
#' \code{m_e = p_e (1 - p_e)}, with \code{p_e} the posterior inclusion
#' probability of that edge. \code{A = 1 / (1 - g)} is larger than 1 under a
#' Beta-Bernoulli edge prior with parameters \code{a} and \code{b}, where a
#' shift in the number of edges also shifts the inclusion probability that is
#' learned from them. There \code{g = E m / (theta (1 - theta) (a + b + E))},
#' with \code{E} the number of edges, \code{m} the mean of
#' \code{p_e (1 - p_e)} over all edges, and \code{theta} the estimated
#' inclusion probability. For a fixed inclusion probability \code{g = 0} and
#' \code{A = 1}. When the errors per decision are not available,
#' \code{|se_mean| * m * A} is used.
#'
#' @param chains List of per-chain sampler outputs, each with a
#'   \code{zratio$gauge} element (\code{flip_rate}, \code{noise_floor},
#'   \code{se_mean}, \code{se_sd}, \code{se_mcse}, \code{n_ent}, \code{n_ref},
#'   \code{n_capped}).
#' @param threshold Numeric. Flag threshold on \code{flip_rate} (default
#'   \code{0.01}).
#' @param verbose Logical. Print the flagged chains (default \code{TRUE}).
#' @param harm_inputs Optional list needed to compute \code{harm_pred}:
#'   \code{pip}, a list with one numeric vector per chain of the posterior
#'   inclusion probabilities of the edges the approximation applies to (every
#'   edge in a Gaussian graphical model, the edges between two continuous
#'   variables in a mixed model), and, for a Beta-Bernoulli edge prior, its
#'   parameters \code{a} and \code{b} (\code{NULL} for a fixed inclusion
#'   probability). In a mixed model the inclusion probability is shared by
#'   more edges than those; give the inclusion probabilities of all of them
#'   as \code{pool_pip}, in the same form as \code{pip}. With \code{NULL}
#'   (default) \code{harm_pred} is \code{NA} and only \code{flip_rate} flags.
#' @param harm_threshold Numeric. Flag threshold on \code{harm_pred}, in units
#'   of inclusion probability (default \code{0.02}). The default lies between
#'   the values seen in fits known to be accurate and in a fit known to be
#'   biased.
#'
#' @return An invisible named list:
#'   \describe{
#'     \item{\code{per_chain}}{Data frame with one row per chain:
#'       \code{flip_rate} and its \code{flag}; the mean and standard deviation
#'       of the error of the approximated log ratio (\code{se_mean},
#'       \code{se_sd}); the Monte Carlo part \code{se_mcse} and the total
#'       \code{se_se} of the standard error of \code{se_mean}; the Monte Carlo
#'       error of \code{flip_rate} (\code{noise_floor}); the number of
#'       moves that qualified (\code{n_ent}), were compared (\code{n_ref})
#'       and were skipped (\code{n_capped}); the smallest and largest number
#'       of other variables in a compared move (\code{block_lo},
#'       \code{block_hi}); \code{amplification} (\code{A} above); \code{kappa}
#'       (\code{m A}, the predicted shift per unit of error); \code{harm_pred}
#'       and \code{harm_flag}.}
#'     \item{\code{threshold}}{The flag threshold on \code{flip_rate}.}
#'     \item{\code{harm_threshold}}{The flag threshold on \code{harm_pred}.}
#'     \item{\code{flagged}}{Logical. \code{TRUE} when any chain is flagged on
#'       either statistic.}
#'   }
#'
#' @section Shapes below 0.5:
#'   Below a \code{gamma_prior()} shape of 0.5 the fit uses a simpler
#'   approximation. For an edge whose two variables have many neighbours in
#'   common it can fail, and that edge decision is then made without the
#'   ratio. The \code{zratio$counters} element of a chain's output records how
#'   often this happened (\code{n_collapsed}) and the largest number of common
#'   neighbours involved (\code{max_collapse_size}), and the fit prints a
#'   note. Computed at the default \code{delta} for models of 6 to 120
#'   variables, this started between about 12 and 32 common neighbours, so a
#'   model with fewer than about 20 variables was not affected.
#'
#' @section Shapes above 10:
#'   Above a \code{gamma_prior()} shape of 10 every edge gets the ratio of an
#'   edge whose two variables have no other edges. \code{zratio$counters}
#'   records this as \code{n_isolated}, and the fit prints a note. The extra
#'   sweeps after sampling still run for such a fit.
#'
#' @examples
#' \donttest{
#' draws = sample_ggm_prior(
#'   p = 8, n_samples = 100, n_warmup = 200,
#'   interaction_prior = normal_prior(scale = 0.5),
#'   precision_scale_prior = gamma_prior(shape = 1, rate = 2),
#'   spec = "hierarchical", verbose = FALSE
#' )
#' draws$zratio_diagnostics$per_chain
#' }
#'
#' @seealso \code{\link{sample_ggm_prior}}
#' @family diagnostics
#' @export
summarize_zratio_gauge = function(chains, threshold = 0.01, verbose = TRUE,
                                  harm_inputs = NULL, harm_threshold = 0.02) {
  # Keep the original chain indices: harm_inputs$pip is positional over ALL
  # chains, so a chain without gauge output (e.g. an interrupt during another
  # chain's sweeps) must not shift the pip alignment of the chains after it.
  keep = which(vapply(
    chains,
    function(ch) !is.null(ch$zratio) && !is.null(ch$zratio$gauge),
    logical(1)
  ))
  if(length(keep) == 0) {
    stop(
      "The chain outputs hold no comparison of the approximation of the ",
      "ratio of normalizing constants with a Monte Carlo estimate. That ",
      "comparison is made only under the hierarchical prior specification ",
      "and when options(bgms.zratio_gauge_sweeps) is above 0."
    )
  }
  rows = lapply(keep, function(c_idx) {
    g = chains[[c_idx]]$zratio$gauge
    flip = as.numeric(g$flip_rate)
    floor = as.numeric(g$noise_floor)
    se_mean = as.numeric(g$se_mean)
    se_sd = as.numeric(g$se_sd)
    se_mcse = if(is.null(g$se_mcse)) NA_real_ else as.numeric(g$se_mcse)
    n_ref = as.integer(g$n_ref)
    se_se = if(is.finite(se_mcse) && is.finite(se_sd) && n_ref > 0) {
      sqrt(se_mcse^2 + se_sd^2 / n_ref)
    } else {
      NA_real_
    }

    amplification = NA_real_
    kappa = NA_real_
    harm_pred = NA_real_
    harm_flag = FALSE
    if(!is.null(harm_inputs) && length(harm_inputs$pip) >= c_idx &&
      !is.null(harm_inputs$pip[[c_idx]])) {
      pip = as.numeric(harm_inputs$pip[[c_idx]])
      m_bar = mean(pip * (1 - pip))
      n_edges = length(pip)

      # Feedback pool: the edges the shared inclusion parameter is drawn from.
      # On a GGM every edge is audited, so the pool is the audited block and
      # pool_pip is absent. On a mixed fit the Z-ratio enters the
      # continuous-continuous moves only, while a Beta-Bernoulli theta is drawn
      # from all three edge classes; the pool is then supplied separately and
      # the gain is read off it, so the feedback is not understated by the size
      # of the audited block.
      pool = if(is.null(harm_inputs$pool_pip) ||
        is.null(harm_inputs$pool_pip[[c_idx]])) {
        pip
      } else {
        as.numeric(harm_inputs$pool_pip[[c_idx]])
      }
      n_pool = length(pool)
      m_bar_pool = mean(pool * (1 - pool))
      gain = if(!is.null(harm_inputs$a) && !is.null(harm_inputs$b)) {
        a = as.numeric(harm_inputs$a)
        b = as.numeric(harm_inputs$b)
        theta_hat = (a + sum(pool)) / (a + b + n_pool)
        n_pool * m_bar_pool / (theta_hat * (1 - theta_hat) * (a + b + n_pool))
      } else {
        0
      }
      amplification = 1 / (1 - min(gain, 0.98))
      kappa = m_bar * amplification

      # Sensitivity-weighted first-order predictor from the per-pair audit
      # stream (edge e with error s_e contributes m_e s_e); falls back to
      # the unweighted |se_mean| * m_bar form for outputs without the stream.
      pair_i = g$pair_i
      if(!is.null(pair_i) && length(pair_i) > 0 && n_ref > 0) {
        q = round((1 + sqrt(1 + 8 * n_edges)) / 2)
        i0 = pmin(as.integer(pair_i), as.integer(g$pair_j))
        j0 = pmax(as.integer(pair_i), as.integer(g$pair_j))
        # %/% binds tighter than *, so the row-offset product needs the
        # parentheses: idx = (i0 * (2q - i0 - 1)) %/% 2 + (j0 - i0).
        idx = (i0 * (2L * q - i0 - 1L)) %/% 2L + (j0 - i0)
        m_rec = pip[idx] * (1 - pip[idx])
        x = m_rec * as.numeric(g$pair_se)
        num = abs(mean(x))
        # Cluster-robust spread over unique audited edges plus the
        # reference-noise contribution of each record.
        n_rec = length(x)
        cl = split(seq_len(n_rec), idx)
        cr = sum(vapply(cl, function(ii) {
          (sum(x[ii]) - length(ii) * mean(x))^2
        }, numeric(1))) / n_rec^2
        noise2 = sum((m_rec * as.numeric(g$pair_mcse))^2) / n_rec^2
        se_num = sqrt(cr + noise2)
        harm_pred = num * amplification
        resolved = is.finite(se_num) && num > 2 * se_num
      } else {
        harm_pred = abs(se_mean) * m_bar * amplification
        resolved = is.finite(se_se) && abs(se_mean) > 2 * se_se
      }
      harm_flag = isTRUE(resolved && harm_pred > harm_threshold)
    }

    # Mediating-block sizes the audit actually covered; the remediation text
    # quotes them so a flag can be read against the trained hull.
    pair_m = if(is.null(g$pair_m)) integer(0) else as.integer(g$pair_m)
    data.frame(
      chain = c_idx,
      flip_rate = flip,
      flag = isTRUE(flip > threshold + floor),
      se_mean = se_mean,
      se_sd = se_sd,
      se_mcse = se_mcse,
      se_se = se_se,
      noise_floor = floor,
      n_ent = as.integer(g$n_ent),
      n_ref = n_ref,
      n_capped = as.integer(g$n_capped),
      block_lo = if(length(pair_m)) min(pair_m) else NA_integer_,
      block_hi = if(length(pair_m)) max(pair_m) else NA_integer_,
      amplification = amplification,
      kappa = kappa,
      harm_pred = harm_pred,
      harm_flag = harm_flag
    )
  })
  per_chain = do.call(rbind, rows)
  flagged = any(per_chain$flag) || any(per_chain$harm_flag)

  # Print flagged chains under a single header, matching the NUTS-issues block
  # (cat/stdout, one bullet per chain), then one shared advice block. The
  # vignette pointer is emitted once by the output builder as a shared footer,
  # not here. The advice leads with the decision the flag actually poses --
  # accept the approximation or refit under the joint specification -- and puts
  # the larger audit after it, as the measurement that says whether the flag is
  # noise. It never proposes an automatic switch: the joint specification is a
  # different model, not a more accurate version of this one, and is labelled
  # as such.
  if(verbose && flagged && isTRUE(getOption("bgms.verbose", TRUE))) {
    audit = function(pc) {
      blocks = if(is.na(pc$block_lo)) {
        ""
      } else {
        sprintf("; mediating blocks %d-%d variables", pc$block_lo, pc$block_hi)
      }
      sprintf(
        "audited %d of %d non-trivial edge moves%s",
        pc$n_ref, pc$n_ent, blocks
      )
    }
    cat("Graph-prior approximation issues:\n")
    for(i in seq_len(nrow(per_chain))) {
      pc = per_chain[i, ]
      if(pc$flag) {
        cat(sprintf(
          paste0(
            "  - Chain %d: %.1f%% of edge-toggle decisions in the ",
            "approximate chain differ from the exact reference (%s).\n"
          ),
          pc$chain, 100 * pc$flip_rate, audit(pc)
        ))
      }
      if(pc$harm_flag) {
        cat(sprintf(
          paste0(
            "  - Chain %d: the approximation shifts the inclusion ",
            "probabilities by an estimated %.2f (%s).\n"
          ),
          pc$chain, pc$harm_pred, audit(pc)
        ))
      }
    }
    cat(
      "  The decision is whether to accept the approximation or to refit with\n",
      "  precision_graph_prior = \"joint\". That avoids the approximation but\n",
      "  targets a different model: its graph marginal is the edge prior\n",
      "  reweighted by the per-graph normalizer, not the edge prior itself.\n",
      "  Raising options(bgms.zratio_gauge_sweeps) and refitting audits more\n",
      "  edge moves, which tells you first whether the flag is noise.\n",
      sep = ""
    )
  }

  invisible(list(
    per_chain = per_chain, threshold = threshold,
    harm_threshold = harm_threshold,
    flagged = flagged
  ))
}

# TRUE if any chain carries recorded trust-gauge output, i.e. the in-chain gauge
# actually ran. Lets callers skip the summary (which errors on empty input) when
# the gauge is disabled (options(bgms.zratio_gauge_sweeps = 0)).
zratio_gauge_present = function(chains) {
  isTRUE(any(vapply(
    chains,
    function(ch) !is.null(ch$zratio) && !is.null(ch$zratio$gauge),
    logical(1)
  )))
}

# One per-chain Z-ratio counter, read defensively: chain output that predates a
# counter reports it as absent rather than as zero, and a notice must not turn
# a missing tally into a claim.
zratio_counter = function(ct, nm) {
  if(is.null(ct) || !(nm %in% names(ct))) {
    return(0)
  }
  v = suppressWarnings(as.numeric(ct[[nm]]))
  if(length(v) != 1L || is.na(v)) 0 else v
}

# The per-chain counter blocks of a fit, dropping chains that carry none.
zratio_counter_blocks = function(chains) {
  Filter(
    function(ct) !is.null(ct),
    lapply(chains, function(ch) ch$zratio$counters)
  )
}

# ------------------------------------------------------------------------------
# zratio_isolated_route_notice
# ------------------------------------------------------------------------------
# One graceful, per-fit notice when the hierarchical prior served the
# isolated-edge ratio because the Gamma diagonal shape sits past the surface's
# validated range (zratio_mediation_off). The engine tallies `n_isolated` per
# chain, so this fires on what the fit actually did rather than on what the spec
# intended -- the spec-build message states the policy before the chains launch,
# and this states the outcome after they finish.
#
# It carries the bound, because the bound is the whole reason the route is
# acceptable: the value served is exact for an edge with no mediating structure,
# so the entire error is the mediation dropped, measured at no more than
# 2.8e-04 nats at diagonal rates up to .zratio_mediation_off_eta_hi. Past that
# rate the same route deploys and the notice says plainly that the measurement
# does not cover the cell, which is the only honest thing to say about it.
#
# @param chains  Raw per-chain sampler output.
# @param eta     The fit's standardized diagonal rate.
#
# Returns invisible(TRUE) when a notice was emitted.
# ------------------------------------------------------------------------------
zratio_isolated_route_notice = function(chains, eta) {
  counters = zratio_counter_blocks(chains)
  if(length(counters) == 0) {
    return(invisible(FALSE))
  }
  n_iso = sum(vapply(counters, zratio_counter, numeric(1), "n_isolated"))
  if(n_iso <= 0) {
    return(invisible(FALSE))
  }
  covered = is.finite(eta) && eta <= .zratio_mediation_off_eta_hi
  message(sprintf(
    paste0(
      "Note: the precision diagonal's Gamma shape is past the range the ",
      "hierarchical prior's edge correction is scored on, so all %s edge ",
      "evaluations in this fit used the isolated-edge normalizer ratio with ",
      "the mediating correction switched off. That value is exact for an edge ",
      "with no mediating structure, so the whole error is the mediating ",
      "correction it leaves out. %s"
    ),
    format(n_iso, big.mark = ",", scientific = FALSE),
    if(covered) {
      paste0(
        "At this diagonal rate that correction was measured against a ",
        "block-Gibbs reference at no more than 0.00028 nats, roughly a tenth ",
        "of the 0.003 nats the correction is held to inside its range."
      )
    } else {
      sprintf(
        paste0(
          "That correction grows with the diagonal rate and was measured only ",
          "at rates up to %s; this fit runs at %s, so the measured bound does ",
          "not cover it."
        ),
        format(.zratio_mediation_off_eta_hi), format(eta)
      )
    }
  ))
  invisible(TRUE)
}

# ------------------------------------------------------------------------------
# zratio_collapse_notice
# ------------------------------------------------------------------------------
# One graceful, per-fit notice when the hierarchical prior's additive fallback
# kernel DISCARDED the normalizer ratio rather than approximating it. The
# engine's saddle map returns a ratio of 1 -- log-ratio exactly 0 -- whenever the
# accumulated first moment is not positive, which happens on a common-neighbour
# mediating block once the (negative) edge constant outruns the node constant.
# The engine tallies each occurrence, so this reports what the chains did.
#
# The wording says "discarded", not "approximated", because that is what
# happened: the correction contributed nothing to those edge decisions.
#
# No share of evaluations is quoted. The obvious denominator, `n_add`, counts
# gauge-sweep evaluations while `n_collapsed` deliberately does not, so a ratio
# of the two would mix scopes; the count and the largest block are exact and are
# what the documented boundary is read against.
#
# @param chains  Raw per-chain sampler output.
#
# Returns invisible(TRUE) when a notice was emitted.
# ------------------------------------------------------------------------------
zratio_collapse_notice = function(chains) {
  counters = zratio_counter_blocks(chains)
  if(length(counters) == 0) {
    return(invisible(FALSE))
  }
  n_collapsed = sum(vapply(counters, zratio_counter, numeric(1), "n_collapsed"))
  if(n_collapsed <= 0) {
    return(invisible(FALSE))
  }
  max_size = max(vapply(counters, zratio_counter, numeric(1), "max_collapse_size"))
  n_ret = sum(vapply(counters, zratio_counter, numeric(1), "n_collapsed_retained"))
  max_ret = max(vapply(
    counters, zratio_counter, numeric(1),
    "max_collapse_size_retained"
  ))
  limitation = paste0(
    "This is a known limitation of the additive kernel, which serves a Gamma ",
    "diagonal shape below 0.5. The block size at which it discards the ratio ",
    "depends on the cell and on the determinant-tilt exponent `delta`, and was ",
    "measured between about 12 and 32 common-neighbour variables; at the ",
    "default delta it is out of reach on small models and reachable from a few ",
    "tens of variables upward. See ?summarize_zratio_gauge, section 'Shapes ",
    "below 0.5'."
  )
  if(n_ret <= 0) {
    # Complete-graph initialization guarantees oversized blocks early on, so a
    # warmup-only collapse says nothing about the posterior. Saying so is the
    # difference between a notice and a false alarm.
    message(sprintf(
      paste0(
        "Note: the hierarchical prior's additive correction collapsed on %s ",
        "edge evaluations during warmup only, and the normalizer ratio was ",
        "discarded rather than approximated there (largest common-neighbour ",
        "block involved: %d variables); no retained sweep collapsed. The ",
        "sampler starts from a complete graph, so this is the initial ",
        "transient and the stored draws are unaffected. %s"
      ),
      format(n_collapsed, big.mark = ",", scientific = FALSE),
      as.integer(max_size), limitation
    ))
    return(invisible(TRUE))
  }
  message(sprintf(
    paste0(
      "Note: on %s edge evaluations in the retained sweeps the hierarchical ",
      "prior's additive correction collapsed, and the normalizer ratio was ",
      "discarded rather than approximated (largest common-neighbour block ",
      "involved: %d variables; %s such evaluations over the whole run). Edge ",
      "decisions on those blocks were made with no correction at all. %s"
    ),
    format(n_ret, big.mark = ",", scientific = FALSE), as.integer(max_ret),
    format(n_collapsed, big.mark = ",", scientific = FALSE), limitation
  ))
  invisible(TRUE)
}

# One graceful, per-fit notice when the hierarchical prior's fast edge correction
# was extrapolated beyond its validated block-size range. Mediating blocks larger
# than the trained surface hull are clamped at deploy (dense regions of large
# graphs); the C++ engine tallies how often per chain. This sums the tally and,
# if any block exceeded the hull, emits a single summary message. Independent of
# the trust gauge, so the signal reaches the user even with the gauge off.
zratio_extrapolation_notice = function(chains) {
  counters = zratio_counter_blocks(chains)
  if(length(counters) == 0) {
    return(invisible(FALSE))
  }
  n_extrap = sum(vapply(counters, zratio_counter, numeric(1), "n_extrap"))
  if(n_extrap <= 0) {
    return(invisible(FALSE))
  }
  n_pred = sum(vapply(counters, zratio_counter, numeric(1), "n_pred"))
  # The retained share is the one that describes the posterior: the sampler
  # initializes from a complete graph, so warmup alone puts every mediating
  # block past the hull for the first sweeps. Warmup is reported in brackets so
  # a warmup-only transient reads as what it is.
  n_extrap_ret = sum(vapply(counters, zratio_counter, numeric(1), "n_extrap_retained"))
  n_pred_ret = sum(vapply(counters, zratio_counter, numeric(1), "n_pred_retained"))
  max_ret = max(vapply(counters, zratio_counter, numeric(1), "max_extrap_size_retained"))
  max_all = max(vapply(counters, zratio_counter, numeric(1), "max_extrap_size"))
  pct_ret = if(n_pred_ret > 0) 100 * n_extrap_ret / n_pred_ret else 0
  pct_warm = if(n_pred - n_pred_ret > 0) {
    100 * (n_extrap - n_extrap_ret) / (n_pred - n_pred_ret)
  } else {
    NA_real_
  }
  # Chain output from before the phase split carries no retained counters, so
  # no phase can be claimed for it: report the whole-run share instead of
  # reassuring the reader that the stored draws are clean.
  has_split = any(vapply(
    counters,
    function(ct) all(c("n_pred_retained", "n_extrap_retained") %in% names(ct)),
    logical(1)
  ))
  if(!has_split) {
    message(sprintf(
      paste0(
        "Note: %.1f%% of the hierarchical prior's edge-correction evaluations ",
        "used a mediating block beyond its anchored size range (largest %d ",
        "variables). The correction is extended along the surface's own ",
        "boundary slope there. The trust gauge reports the measured ",
        "sensitivity per chain in fit$zratio_diag."
      ),
      if(n_pred > 0) 100 * n_extrap / n_pred else NA_real_, as.integer(max_all)
    ))
    return(invisible(TRUE))
  }
  if(n_extrap_ret <= 0) {
    message(sprintf(
      paste0(
        "Note: the hierarchical prior's edge correction was extended beyond ",
        "its anchored size range during warmup only (%.1f%% of warmup ",
        "evaluations, largest block %d variables); no retained sweep did. The ",
        "sampler starts from a complete graph, so this is the initial ",
        "transient and the stored draws are unaffected."
      ),
      pct_warm, as.integer(max_all)
    ))
    return(invisible(TRUE))
  }
  message(sprintf(
    paste0(
      "Note: %.1f%% of the hierarchical prior's edge-correction evaluations in ",
      "the retained sweeps used a mediating block beyond its anchored size ",
      "range (largest %d variables; warmup %.1f%%). The correction is extended ",
      "along the surface's own boundary slope there, which was measured against ",
      "a block-Gibbs reference at blocks of 90 to 150 variables at a median of ",
      "0.0006 nats and at most 0.0011 for common-neighbour blocks, and a median ",
      "of 0.0043 and at most 0.0060 for bipartite ones, against about 0.003 ",
      "inside the anchored range. Sparse graphs never ",
      "reach this. The trust gauge reports the measured sensitivity per chain ",
      "in fit$zratio_diag."
    ),
    pct_ret, as.integer(max_ret), pct_warm
  ))
  invisible(TRUE)
}

# ------------------------------------------------------------------------------
# zratio_harm_inputs
# ------------------------------------------------------------------------------
# Assembles the harm_inputs argument of summarize_zratio_gauge from per-chain
# edge-inclusion probabilities and the edge-prior identity. The harm channel is
# defined for the Bernoulli (fixed inclusion probability, no feedback) and
# Beta-Bernoulli (sampled inclusion probability) edge priors; for any other
# prior the channel is disabled (NULL return).
#
# @param pip         List with one numeric vector of posterior edge-inclusion
#                    probabilities per chain, over the AUDITED block: the edges
#                    the gauge's pair stream indexes. On a GGM that is every
#                    edge; on a mixed fit it is the continuous-continuous block
#                    in upper-triangle order over the continuous variables.
# @param edge_prior  Character edge-prior name (e.g. "Bernoulli",
#                    "Beta-Bernoulli").
# @param a,b         Numeric Beta-Bernoulli shape parameters; ignored for other
#                    priors.
# @param pool_pip    Optional list, same shape as pip, over the edges the
#                    shared inclusion parameter is drawn from, when that pool
#                    is wider than the audited block (mixed fits). NULL means
#                    pool == audited block, which is the GGM case.
#
# Returns: A list for harm_inputs, or NULL when the edge prior is not covered.
# ------------------------------------------------------------------------------
zratio_harm_inputs = function(pip, edge_prior, a = NULL, b = NULL,
                              pool_pip = NULL) {
  if(identical(edge_prior, "Bernoulli")) {
    list(pip = pip, a = NULL, b = NULL, pool_pip = pool_pip)
  } else if(identical(edge_prior, "Beta-Bernoulli")) {
    list(pip = pip, a = a, b = b, pool_pip = pool_pip)
  } else {
    NULL
  }
}
