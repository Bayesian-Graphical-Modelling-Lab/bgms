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
#'   \item{\code{fraction_decisions_changed}}{The estimated fraction of edge
#'     decisions that would come out differently with the Monte Carlo
#'     estimate. A chain is flagged when it exceeds
#'     \code{decisions_changed_threshold} by more than the Monte Carlo error
#'     of that estimate.}
#'   \item{\code{inclusion_probability_change}}{The predicted change of the
#'     mean posterior inclusion probability caused by the measured error. A
#'     chain is flagged when it exceeds
#'     \code{inclusion_probability_change_threshold} and the measured error is
#'     more than twice its standard error. It is computed for Bernoulli and
#'     Beta-Bernoulli edge priors and is \code{NA} otherwise.}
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
#' dense graph on many variables these are a small sample: \code{n_compared}
#' of the \code{n_qualified} that qualify, with the rest counted in
#' \code{n_skipped}. An error with the same sign for every edge shows up in
#' such a sample. An error on a few specific edges may not.
#'
#' \code{inclusion_probability_change} is \code{|mean(m_e s_e)| * A}. Here
#' \code{s_e} is the error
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
#' \code{|error_mean| * m * A} is used.
#'
#' @param chains List of per-chain sampler outputs, each with a
#'   \code{zratio$gauge} element (\code{flip_rate}, \code{noise_floor},
#'   \code{se_mean}, \code{se_sd}, \code{se_mcse}, \code{n_ent}, \code{n_ref},
#'   \code{n_capped}).
#' @param decisions_changed_threshold Numeric. Flag threshold on
#'   \code{fraction_decisions_changed} (default \code{0.01}).
#' @param verbose Logical. Print the flagged chains (default \code{TRUE}).
#' @param inclusion_probability_inputs Optional list needed to compute
#'   \code{inclusion_probability_change}:
#'   \code{pip}, a list with one numeric vector per chain of the posterior
#'   inclusion probabilities of the edges the approximation applies to (every
#'   edge in a Gaussian graphical model, the edges between two continuous
#'   variables in a mixed model), and, for a Beta-Bernoulli edge prior, its
#'   parameters \code{a} and \code{b} (\code{NULL} for a fixed inclusion
#'   probability). In a mixed model the inclusion probability is shared by
#'   more edges than those; give the inclusion probabilities of all of them
#'   as \code{pool_pip}, in the same form as \code{pip}. With \code{NULL}
#'   (default) \code{inclusion_probability_change} is \code{NA} and only
#'   \code{fraction_decisions_changed} flags.
#' @param inclusion_probability_change_threshold Numeric. Flag threshold on
#'   \code{inclusion_probability_change}, in units of inclusion probability
#'   (default \code{0.02}). The default lies between the values seen in fits
#'   known to be accurate and in a fit known to be biased.
#'
#' @return An invisible named list:
#'   \describe{
#'     \item{\code{per_chain}}{Data frame with one row per chain:
#'       \code{fraction_decisions_changed} and its flag
#'       (\code{decisions_changed_flag}); the mean and standard deviation of
#'       the error of the approximated log ratio (\code{error_mean},
#'       \code{error_sd}); the Monte Carlo part \code{error_mean_mcse} and the
#'       total \code{error_mean_se} of the standard error of
#'       \code{error_mean}; the Monte Carlo error of
#'       \code{fraction_decisions_changed} (\code{decisions_changed_mcse});
#'       the number of moves that qualified (\code{n_qualified}), were
#'       compared (\code{n_compared}) and were skipped (\code{n_skipped}); the
#'       smallest and largest number of other variables in a compared move
#'       (\code{other_variables_min}, \code{other_variables_max});
#'       \code{feedback_factor} (\code{A} above);
#'       \code{change_per_unit_error} (\code{m A}, the predicted change per
#'       unit of error); \code{inclusion_probability_change} and its flag
#'       (\code{inclusion_probability_change_flag}).}
#'     \item{\code{decisions_changed_threshold}}{The flag threshold on
#'       \code{fraction_decisions_changed}.}
#'     \item{\code{inclusion_probability_change_threshold}}{The flag threshold
#'       on \code{inclusion_probability_change}.}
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
#'   note.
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
#' draws$prior_normalizing_ratio_accuracy$per_chain
#' }
#'
#' @seealso \code{\link{sample_ggm_prior}}
#' @family diagnostics
#' @export
summarize_prior_normalizing_ratio_accuracy = function(
  chains, decisions_changed_threshold = 0.01, verbose = TRUE,
  inclusion_probability_inputs = NULL,
  inclusion_probability_change_threshold = 0.02
) {
  inputs = inclusion_probability_inputs
  # Keep the original chain indices: inputs$pip is positional over ALL chains,
  # so a chain without gauge output (e.g. an interrupt during another chain's
  # sweeps) must not shift the pip alignment of the chains after it.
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
      "and when options(bgms.prior_normalizing_ratio_accuracy_sweeps) is ",
      "above 0."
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

    feedback_factor = NA_real_
    change_per_unit_error = NA_real_
    inclusion_probability_change = NA_real_
    inclusion_probability_change_flag = FALSE
    if(!is.null(inputs) && length(inputs$pip) >= c_idx &&
      !is.null(inputs$pip[[c_idx]])) {
      pip = as.numeric(inputs$pip[[c_idx]])
      m_bar = mean(pip * (1 - pip))
      n_edges = length(pip)

      # Feedback pool: the edges the shared inclusion parameter is drawn from.
      # On a GGM every edge is audited, so the pool is the audited block and
      # pool_pip is absent. On a mixed fit the Z-ratio enters the
      # continuous-continuous moves only, while a Beta-Bernoulli theta is drawn
      # from all three edge classes; the pool is then supplied separately and
      # the gain is read off it, so the feedback is not understated by the size
      # of the audited block.
      pool = if(is.null(inputs$pool_pip) ||
        is.null(inputs$pool_pip[[c_idx]])) {
        pip
      } else {
        as.numeric(inputs$pool_pip[[c_idx]])
      }
      n_pool = length(pool)
      m_bar_pool = mean(pool * (1 - pool))
      gain = if(!is.null(inputs$a) && !is.null(inputs$b)) {
        a = as.numeric(inputs$a)
        b = as.numeric(inputs$b)
        theta_hat = (a + sum(pool)) / (a + b + n_pool)
        n_pool * m_bar_pool / (theta_hat * (1 - theta_hat) * (a + b + n_pool))
      } else {
        0
      }
      feedback_factor = 1 / (1 - min(gain, 0.98))
      change_per_unit_error = m_bar * feedback_factor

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
        inclusion_probability_change = num * feedback_factor
        resolved = is.finite(se_num) && num > 2 * se_num
      } else {
        inclusion_probability_change = abs(se_mean) * m_bar * feedback_factor
        resolved = is.finite(se_se) && abs(se_mean) > 2 * se_se
      }
      inclusion_probability_change_flag = isTRUE(
        resolved &&
          inclusion_probability_change > inclusion_probability_change_threshold
      )
    }

    # Mediating-block sizes the audit actually covered; the remediation text
    # quotes them so a flag can be read against the trained hull.
    pair_m = if(is.null(g$pair_m)) integer(0) else as.integer(g$pair_m)
    data.frame(
      chain = c_idx,
      fraction_decisions_changed = flip,
      decisions_changed_flag = isTRUE(
        flip > decisions_changed_threshold + floor
      ),
      error_mean = se_mean,
      error_sd = se_sd,
      error_mean_mcse = se_mcse,
      error_mean_se = se_se,
      decisions_changed_mcse = floor,
      n_qualified = as.integer(g$n_ent),
      n_compared = n_ref,
      n_skipped = as.integer(g$n_capped),
      other_variables_min = if(length(pair_m)) min(pair_m) else NA_integer_,
      other_variables_max = if(length(pair_m)) max(pair_m) else NA_integer_,
      feedback_factor = feedback_factor,
      change_per_unit_error = change_per_unit_error,
      inclusion_probability_change = inclusion_probability_change,
      inclusion_probability_change_flag = inclusion_probability_change_flag
    )
  })
  per_chain = do.call(rbind, rows)
  flagged = any(per_chain$decisions_changed_flag) ||
    any(per_chain$inclusion_probability_change_flag)

  # Print the flagged chains under one header, as cat() output with one bullet
  # per chain like the NUTS block, followed by one block of advice. The
  # vignette pointer is printed once by the output builder.
  if(verbose && flagged && isTRUE(getOption("bgms.verbose", TRUE))) {
    count = function(x) format(x, big.mark = ",", scientific = FALSE)
    cat(
      "Hierarchical prior specification, accuracy of the approximation of the\n",
      "ratio of normalizing constants:\n",
      sep = ""
    )
    for(i in seq_len(nrow(per_chain))) {
      pc = per_chain[i, ]
      compared = sprintf(
        "%s of %s moves compared", count(pc$n_compared), count(pc$n_qualified)
      )
      if(pc$decisions_changed_flag) {
        cat(sprintf(
          paste0(
            "  - Chain %d: an estimated %.1f%% of edge decisions would come ",
            "out differently with a Monte Carlo estimate of the ratio (%s%s).\n"
          ),
          pc$chain, 100 * pc$fraction_decisions_changed, compared,
          if(is.na(pc$other_variables_min)) {
            ""
          } else {
            sprintf(
              ", with %d to %d other variables involved",
              pc$other_variables_min, pc$other_variables_max
            )
          }
        ))
      }
      if(pc$inclusion_probability_change_flag) {
        cat(sprintf(
          paste0(
            "  - Chain %d: the approximation shifts the mean inclusion ",
            "probability by an estimated %.2f (%s).\n"
          ),
          pc$chain, pc$inclusion_probability_change, compared
        ))
      }
    }
    cat(
      "  The choice is to accept the approximation or to refit with\n",
      "  precision_graph_prior = \"joint\". The joint setting uses no\n",
      "  approximation, but it is a different model, in which the prior on\n",
      "  graphs is not the edge prior. To see first whether the flag is Monte\n",
      "  Carlo error, raise ",
      "options(bgms.prior_normalizing_ratio_accuracy_sweeps)\n",
      "  and refit, so that more moves are compared.\n",
      sep = ""
    )
  }

  invisible(list(
    per_chain = per_chain,
    decisions_changed_threshold = decisions_changed_threshold,
    inclusion_probability_change_threshold =
      inclusion_probability_change_threshold,
    flagged = flagged
  ))
}


#' @title Deprecated: Use summarize_prior_normalizing_ratio_accuracy instead
#'
#' @description
#' `r lifecycle::badge("deprecated")`
#'
#' `summarize_zratio_gauge()` was renamed to
#' [summarize_prior_normalizing_ratio_accuracy()].
#'
#' @inheritParams summarize_prior_normalizing_ratio_accuracy
#' @param threshold,harm_inputs,harm_threshold The arguments
#'   `decisions_changed_threshold`, `inclusion_probability_inputs` and
#'   `inclusion_probability_change_threshold` of
#'   [summarize_prior_normalizing_ratio_accuracy()].
#'
#' @return The result of [summarize_prior_normalizing_ratio_accuracy()], with
#'   the field names of bgms 0.2.0.0.
#'
#' @keywords internal
#' @export
summarize_zratio_gauge = function(chains, threshold = 0.01, verbose = TRUE,
                                  harm_inputs = NULL, harm_threshold = 0.02) {
  lifecycle::deprecate_warn(
    "0.2.0.1", "summarize_zratio_gauge()",
    "summarize_prior_normalizing_ratio_accuracy()"
  )
  result = summarize_prior_normalizing_ratio_accuracy(
    chains,
    decisions_changed_threshold = threshold, verbose = verbose,
    inclusion_probability_inputs = harm_inputs,
    inclusion_probability_change_threshold = harm_threshold
  )
  invisible(accuracy_field_names(result, deprecated = TRUE))
}

# The fields of the result of summarize_prior_normalizing_ratio_accuracy(),
# each with its name in bgms 0.2.0.0.
.accuracy_field_names = c(
  decisions_changed_threshold = "threshold",
  inclusion_probability_change_threshold = "harm_threshold",
  fraction_decisions_changed = "flip_rate",
  decisions_changed_flag = "flag",
  decisions_changed_mcse = "noise_floor",
  error_mean = "se_mean",
  error_sd = "se_sd",
  error_mean_mcse = "se_mcse",
  error_mean_se = "se_se",
  n_qualified = "n_ent",
  n_compared = "n_ref",
  n_skipped = "n_capped",
  other_variables_min = "block_lo",
  other_variables_max = "block_hi",
  feedback_factor = "amplification",
  change_per_unit_error = "kappa",
  inclusion_probability_change = "harm_pred",
  inclusion_probability_change_flag = "harm_flag"
)

# Returns the result `x` of summarize_prior_normalizing_ratio_accuracy() with
# its fields named as in bgms 0.2.0.0 when `deprecated` is TRUE, and with their
# current names otherwise. The deprecated names of the result return the first.
# The second is for a fit that was saved with bgms 0.2.0.0.
accuracy_field_names = function(x, deprecated) {
  if(is.null(x)) {
    return(NULL)
  }
  from = if(deprecated) names(.accuracy_field_names) else .accuracy_field_names
  to = if(deprecated) .accuracy_field_names else names(.accuracy_field_names)
  rename = function(nm) {
    i = match(nm, from)
    ifelse(is.na(i), nm, to[i])
  }
  names(x) = rename(names(x))
  names(x[["per_chain"]]) = rename(names(x[["per_chain"]]))
  x
}

# TRUE if any chain carries recorded trust-gauge output, i.e. the in-chain gauge
# actually ran. Lets callers skip the summary (which errors on empty input) when
# the gauge is disabled
# (options(bgms.prior_normalizing_ratio_accuracy_sweeps = 0)).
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
# When eta is above .zratio_mediation_off_eta_hi, the notice adds that the fit
# is above the largest eta for which the effect of the other edges was computed.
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
      "Note: under the hierarchical prior specification, the shape of the ",
      "Gamma prior on the precision diagonal is above %s, the largest shape ",
      "at which the approximation of the ratio of normalizing constants was ",
      "compared with an MCMC reference. All %s edge decisions in this fit ",
      "used the ratio of an edge whose two variables have no other edges, so ",
      "the effect of the other edges on the ratio is left out.%s"
    ),
    format(.zratio_surface_shape_hi),
    format(n_iso, big.mark = ",", scientific = FALSE),
    if(covered) {
      ""
    } else {
      sprintf(
        paste0(
          " That effect grows with eta, and this fit has eta = %s, above the ",
          "largest eta (%s) for which it was computed."
        ),
        format(eta), format(.zratio_mediation_off_eta_hi)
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
  n_ret = sum(vapply(counters, zratio_counter, numeric(1), "n_collapsed_retained"))
  max_ret = max(vapply(
    counters, zratio_counter, numeric(1),
    "max_collapse_size_retained"
  ))
  if(n_ret <= 0) {
    # The sampler starts from the complete graph, so a failure during warmup
    # only says nothing about the stored draws.
    message(sprintf(
      paste0(
        "Note: under the hierarchical prior specification with a Gamma shape ",
        "below %s, the simpler approximation of the ratio of normalizing ",
        "constants failed in %s edge decisions, all during warmup. The ",
        "sampler starts from the complete graph, so this can happen early in ",
        "warmup. No decision after warmup was affected."
      ),
      format(.zratio_surface_shape_lo),
      format(n_collapsed, big.mark = ",", scientific = FALSE)
    ))
    return(invisible(TRUE))
  }
  message(sprintf(
    paste0(
      "Note: under the hierarchical prior specification with a Gamma shape ",
      "below %s, the simpler approximation of the ratio of normalizing ",
      "constants failed in %s edge decisions after warmup (%s in the whole ",
      "run), and those decisions were made without the ratio. The largest ",
      "number of common neighbours involved was %d. See ",
      "?summarize_prior_normalizing_ratio_accuracy, section 'Shapes below 0.5'."
    ),
    format(.zratio_surface_shape_lo),
    format(n_ret, big.mark = ",", scientific = FALSE),
    format(n_collapsed, big.mark = ",", scientific = FALSE),
    as.integer(max_ret)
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
  built_for = paste0(
    "involved more variables than the approximation of the ratio of ",
    "normalizing constants was built for (the largest involved %d)."
  )
  compares = paste0(
    "fit$prior_normalizing_ratio_accuracy reports how the approximation ",
    "compares with a Monte Carlo estimate of the ratio in this fit."
  )
  if(!has_split) {
    message(sprintf(
      paste0(
        "Note: under the hierarchical prior specification, %.1f%% of the edge ",
        "decisions ", built_for, " The approximation is extended to those ",
        "sizes. ", compares
      ),
      if(n_pred > 0) 100 * n_extrap / n_pred else NA_real_, as.integer(max_all)
    ))
    return(invisible(TRUE))
  }
  if(n_extrap_ret <= 0) {
    message(sprintf(
      paste0(
        "Note: under the hierarchical prior specification, %.1f%% of the edge ",
        "decisions during warmup ", built_for, " No decision after warmup ",
        "did. The sampler starts from the complete graph, so this can happen ",
        "early in warmup."
      ),
      pct_warm, as.integer(max_all)
    ))
    return(invisible(TRUE))
  }
  message(sprintf(
    paste0(
      "Note: under the hierarchical prior specification, %.1f%% of the edge ",
      "decisions after warmup (%.1f%% during warmup) ", built_for,
      " The approximation is extended to those sizes. ", compares
    ),
    pct_ret, pct_warm, as.integer(max_ret)
  ))
  invisible(TRUE)
}

# ------------------------------------------------------------------------------
# zratio_harm_inputs
# ------------------------------------------------------------------------------
# Assembles the inclusion_probability_inputs argument of
# summarize_prior_normalizing_ratio_accuracy() from per-chain edge-inclusion
# probabilities and the edge-prior identity. The harm channel is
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
# Returns: A list for inclusion_probability_inputs, or NULL when the edge prior
# is not covered.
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
