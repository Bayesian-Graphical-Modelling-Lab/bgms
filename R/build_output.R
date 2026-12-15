# ==============================================================================
# build_output: assemble fit objects from bgm_spec + raw sampler output
# ==============================================================================
#
# build_output_bgm() builds the fit of bgm() and build_output_compare() the fit
# of bgmCompare(). build_arguments() makes the $arguments list of the fit. The
# functions after it hold what the two builders share.
# ==============================================================================


# ==============================================================================
# build_output_bgm()  --- GGM, OMRF and mixed MRF
# ==============================================================================
#
# The three models differ in which columns of the sample matrix hold the main
# effects, the pairwise effects and the indicators, in the parameter names,
# and in the shape of the posterior means. The rest is the same.
#
# For the mixed MRF, the draws of the diagonal of the continuous block are
# kept with the main effects, and posterior_mean_residual_variance holds the
# residual variances computed from them. The diagonal of
# posterior_mean_pairwise is zero.
# ==============================================================================
build_output_bgm = function(spec, raw) {
  d = spec$data
  v = spec$variables
  pr = spec$prior
  s = spec$sampler

  model_type = spec$model_type
  num_variables = d$num_variables
  data_columnnames = d$data_columnnames
  is_ordinal = v$is_ordinal
  num_categories = d$num_categories
  num_thresholds = spec$precomputed$num_thresholds
  edge_selection = pr$edge_selection
  edge_prior = pr$edge_prior

  # For the mixed MRF. The sampler orders the variables as discrete first, then
  # continuous. disc_idx and cont_idx give their columns in the data.
  p = d$num_discrete
  q = d$num_continuous
  disc_names = d$data_columnnames_discrete
  cont_names = d$data_columnnames_continuous
  disc_idx = d$discrete_indices
  cont_idx = d$continuous_indices
  dn = list(data_columnnames, data_columnnames)
  # Variable names in the order of the sampler.
  node_names = if(model_type == "mixed_mrf") {
    c(disc_names, cont_names)
  } else {
    data_columnnames
  }

  # The Z-ratio trust gauge reads the raw chains. It needs the indicator
  # layout of the sampler and the per-chain zratio block, and the
  # normalization below drops both.
  zratio_chains = if(isTRUE(pr$zratio_active)) {
    raw
  } else {
    NULL
  }

  # --- Columns of the sample matrix -------------------------------------------
  # The sampler stores a precision matrix as its upper triangle, row by row and
  # with the diagonal. The lower triangle taken column by column has its
  # diagonal entries at the same positions.
  num_precision = switch(model_type,
    ggm = num_variables,
    omrf = 0L,
    mixed_mrf = q
  )
  lower = lower.tri(matrix(0, num_precision, num_precision), diag = TRUE)
  on_diagonal = (row(lower) == col(lower))[lower]
  precision_diag = which(on_diagonal)
  precision_offdiag = which(!on_diagonal)

  # indicator_idx = TRUE keeps every indicator column.
  if(model_type == "ggm") {
    # The diagonal is stored with the main effects. The sampler returns an
    # indicator for every entry of the triangle, the diagonal included.
    main_idx = precision_diag
    pairwise_idx = precision_offdiag
    indicator_idx = precision_offdiag
  } else if(model_type == "omrf") {
    main_idx = seq_len(num_thresholds)
    pairwise_idx = seq(num_thresholds + 1L, nrow(raw[[1]]$samples))
    indicator_idx = TRUE
  } else {
    # Columns: thresholds, discrete pairs, continuous means,
    # discrete-continuous pairs, triangle of the continuous block. The
    # indicators have the order discrete pairs, continuous pairs,
    # discrete-continuous pairs, which is the order of pairwise_idx.
    num_discrete_pairs = p * (p - 1) / 2
    means_start = num_thresholds + num_discrete_pairs
    cross_start = means_start + q
    precision_start = cross_start + p * q
    main_idx = c(
      seq_len(num_thresholds),
      means_start + seq_len(q),
      precision_start + precision_diag
    )
    pairwise_idx = c(
      num_thresholds + seq_len(num_discrete_pairs),
      precision_start + precision_offdiag,
      cross_start + seq_len(p * q)
    )
    indicator_idx = TRUE
  }

  # --- Normalize raw output per chain -----------------------------------------
  # The sampler returns one matrix of parameters by iterations. The MCMC
  # summary functions take matrices of iterations by parameters, one for the
  # main effects and one for the pairwise effects.
  raw = lapply(raw, function(chain) {
    samples = t(chain$samples)
    res = list(
      main_samples     = samples[, main_idx, drop = FALSE],
      pairwise_samples = samples[, pairwise_idx, drop = FALSE],
      userInterrupt    = isTRUE(chain$userInterrupt),
      chain_id         = chain$chain_id
    )
    if(!is.null(chain$indicator_samples)) {
      res$indicator_samples =
        t(chain$indicator_samples)[, indicator_idx, drop = FALSE]
    }
    if(!is.null(chain$rb_inclusion_samples)) {
      res$rb_inclusion_samples =
        t(chain$rb_inclusion_samples)[, indicator_idx, drop = FALSE]
    }
    if(!is.null(chain$rb_counts)) {
      res$rb_counts = chain$rb_counts[indicator_idx, , drop = FALSE]
    }
    if(!is.null(chain$allocation_samples)) {
      res$allocations = t(chain$allocation_samples)
    }
    if(!is.null(chain$inclusion_parameter_samples)) {
      res$inclusion_parameter = as.numeric(chain$inclusion_parameter_samples)
    }
    # Final NUTS step size and diagonal metric, for warm-starting a refit.
    res$step_size = if(is.null(chain$step_size)) NA_real_ else as.numeric(chain$step_size)
    res$inv_mass = if(is.null(chain$inv_mass)) NULL else as.numeric(chain$inv_mass)
    # summarize_nuts_diagnostics() and summarize_am_diagnostics() read the
    # traces under these names.
    if(!is.null(chain$treedepth)) res[["treedepth__"]] = chain$treedepth
    if(!is.null(chain$divergent)) res[["divergent__"]] = chain$divergent
    if(!is.null(chain$energy)) res[["energy__"]] = chain$energy
    if(!is.null(chain$accept_prob)) res[["accept_prob__"]] = chain$accept_prob
    if(!is.null(chain$am_accept_prob)) res[["am_accept_prob__"]] = chain$am_accept_prob
    res
  })

  # --- Parameter names --------------------------------------------------------
  if(model_type == "ggm") {
    names_main = paste0(data_columnnames, " (precision)")
    edge_names = variable_pair_names(data_columnnames)
  } else if(model_type == "omrf") {
    names_main = main_effect_names(
      data_columnnames, is_ordinal, num_categories, d$category_levels
    )
    edge_names = variable_pair_names(data_columnnames)
  } else {
    names_main = c(
      main_effect_names(disc_names, is_ordinal, num_categories, d$category_levels),
      paste0(cont_names, " (mean)"),
      paste0(cont_names, " (precision diag)")
    )
    edge_names = c(
      variable_pair_names(disc_names),
      variable_pair_names(cont_names),
      paste0(rep(disc_names, each = q), "-", rep(cont_names, times = p))
    )
  }

  # --- Cache for the MCMC summaries -------------------------------------------
  # ensure_summaries() computes ESS, R-hat and MCSE from this cache the first
  # time a posterior_summary_* field is read.
  cache = new.env(parent = emptyenv())
  cache$raw = raw
  cache$edge_selection = edge_selection
  cache$names_main = names_main
  cache$edge_names = edge_names
  cache$is_continuous = model_type == "ggm"
  cache$model_type = model_type
  cache$summaries_computed = FALSE
  if(model_type == "mixed_mrf") {
    # main_samples holds the thresholds and continuous means, then the
    # diagonal of the continuous block.
    cache$n_main = num_thresholds + q
    cache$n_quad = q
  }

  # --- Posterior means of the draws -------------------------------------------
  pooled_main = do.call(rbind, lapply(raw, function(ch) ch$main_samples))
  pooled_pair = do.call(rbind, lapply(raw, function(ch) ch$pairwise_samples))
  main_means = colMeans(pooled_main)
  pair_means = colMeans(pooled_pair)

  results = list()

  # --- Block allocations and inclusion parameter ------------------------------
  has_sbm = FALSE
  if(edge_selection) {
    has_sbm = identical(edge_prior, "Stochastic-Block") &&
      "allocations" %in% names(raw[[1]])

    if(has_sbm) {
      sbm_convergence = summarize_alloc_pairs(
        allocations = lapply(raw, `[[`, "allocations"),
        node_names  = node_names
      )
      results$posterior_summary_pairwise_allocations = sbm_convergence$sbm_summary
      co_occur_matrix = sbm_convergence$co_occur_matrix
    }

    if("inclusion_parameter" %in% names(raw[[1]])) {
      results$inclusion_parameter_samples =
        lapply(raw, `[[`, "inclusion_parameter")
    }
  }

  # The final NUTS step size and diagonal metric of each chain, kept on the fit
  # for a refit to start from. A run with another sampler has a missing step
  # size and no metric. These fields are not documented for users.
  results$refit_step_sizes = vapply(
    raw, function(ch) if(is.null(ch$step_size)) NA_real_ else ch$step_size,
    numeric(1)
  )
  if(!is.null(raw[[1]]$inv_mass)) {
    results$refit_inv_mass = lapply(raw, `[[`, "inv_mass")
  }

  # --- Posterior means: main effects, associations, residual variance ---------
  if(model_type == "ggm") {
    # The sampler stores the precision matrix. An association is -1/2 times
    # its off-diagonal entry. The posterior mean of a residual variance is the
    # mean of 1 / diagonal over the draws, which is not 1 / the mean diagonal
    # (Jensen's inequality).
    results$posterior_mean_pairwise =
      -0.5 * fill_symmetric(pair_means, data_columnnames)
    results$posterior_mean_residual_variance = colMeans(1 / pooled_main)
    names(results$posterior_mean_residual_variance) = data_columnnames
  } else if(model_type == "omrf") {
    results$posterior_mean_main = main_effect_matrix(
      main_means, data_columnnames, is_ordinal, num_categories
    )
    results$posterior_mean_pairwise = fill_symmetric(pair_means, data_columnnames)
  } else {
    results$posterior_mean_main = list(
      discrete = main_effect_matrix(
        main_means, disc_names, is_ordinal, num_categories
      ),
      continuous = matrix(main_means[num_thresholds + seq_len(q)],
        nrow = q, ncol = 1,
        dimnames = list(cont_names, "mean")
      )
    )
    results$posterior_mean_pairwise = fill_mixed_symmetric(
      pair_means, p, q, disc_idx, cont_idx, dn
    )
    # With d a stored diagonal entry of the continuous block, the residual
    # variance is -1 / (2 * d). Its posterior mean is the mean over the draws,
    # as for the GGM.
    pooled_quad = pooled_main[, num_thresholds + q + seq_len(q), drop = FALSE]
    rv = colMeans(-1 / (2 * pooled_quad))
    names(rv) = cont_names
    results$posterior_mean_residual_variance = rv
  }

  # --- Posterior mean: indicator + SBM ----------------------------------------
  if(edge_selection) {
    # posterior_mean_indicator is the mean of the Rao-Blackwellized inclusion
    # probabilities, as in posterior_summary_indicator and the default of
    # extract_posterior_inclusion_probabilities(). Chains without those draws
    # give the mean of the indicators.
    if(!is.null(raw[[1]][["rb_inclusion_samples"]])) {
      pooled_ind = do.call(rbind, lapply(raw, function(ch) ch$rb_inclusion_samples))
    } else {
      pooled_ind = do.call(rbind, lapply(raw, function(ch) ch$indicator_samples))
    }
    indicator_means = colMeans(pooled_ind, na.rm = TRUE)
    results$posterior_mean_indicator = if(model_type == "mixed_mrf") {
      fill_mixed_symmetric(indicator_means, p, q, disc_idx, cont_idx, dn)
    } else {
      fill_symmetric(indicator_means, data_columnnames)
    }

    if(has_sbm) {
      results$posterior_mean_coclustering_matrix = co_occur_matrix
      results = c(results, posterior_summary_SBM(
        lapply(raw, `[[`, "allocations"), pr$dirichlet_alpha, pr$lambda
      ))
    }
  }

  # --- arguments + class ------------------------------------------------------
  results$arguments = build_arguments(spec)
  # raw holds only the chains that did not fail.
  results$arguments$num_chains = length(raw)
  class(results) = "bgms"

  # --- raw_samples ------------------------------------------------------------
  # Allocations have one column per variable and are named after the variables.
  results$raw_samples = build_raw_samples_list(
    raw, edge_selection, has_sbm,
    parameter_names = list(
      main = names_main,
      pairwise = edge_names,
      indicator = if(edge_selection) edge_names else NULL,
      allocations = if(identical(edge_prior, "Stochastic-Block")) {
        node_names
      } else {
        NULL
      }
    )
  )

  # --- Summary fields and cache -----------------------------------------------
  # The summary fields are NULL here and present in names(fit), for easybgm.
  # `$.bgms` takes their values from the cache. results$x = NULL would remove
  # the element; results["x"] = list(NULL) keeps it.
  results["posterior_summary_main"] = list(NULL)
  results["posterior_summary_pairwise"] = list(NULL)
  if(edge_selection) {
    results["posterior_summary_indicator"] = list(NULL)
  }
  results$cache = cache

  # --- Sampler diagnostics ----------------------------------------------------
  results = attach_sampler_diagnostics(
    results, raw, s$update_method, s$nuts_max_depth,
    names_main = names_main, names_pairwise = edge_names,
    target_accept = s$target_accept
  )

  # --- Z-ratio trust gauge (hierarchical graph-prior spec) ----------------------
  # The gauge is on by default.
  # options(bgms.prior_normalizing_ratio_accuracy_sweeps = 0) switches it off,
  # and the chains then carry no gauge output. The summary stops with an error
  # on chains without gauge output, so it is called only when a chain has some.
  gauge_ran = !is.null(zratio_chains) && isTRUE(any(vapply(
    zratio_chains,
    function(ch) !is.null(ch$zratio) && !is.null(ch$zratio$gauge),
    logical(1)
  )))
  if(gauge_ran) {
    # The harm channel takes the per-chain edge-inclusion probabilities from
    # the normalized chains and the edge prior from the spec.
    harm_inputs = NULL
    if(edge_selection) {
      pip = lapply(raw, function(ch) {
        if(is.null(ch$indicator_samples)) NULL else colMeans(ch$indicator_samples)
      })
      harm_inputs = if(model_type == "mixed_mrf") {
        # The Z-ratio enters only the moves of edges between continuous
        # variables, and the gauge audits those pairs. They follow the discrete
        # pairs in the indicator order. pool_pip holds the full vector, because
        # a Beta-Bernoulli inclusion parameter is drawn from every edge of the
        # mixed graph.
        continuous_pairs = p * (p - 1) / 2 + seq_len(q * (q - 1) / 2)
        zratio_harm_inputs(
          lapply(pip, function(x) if(is.null(x)) NULL else x[continuous_pairs]),
          edge_prior,
          a = pr$beta_bernoulli_alpha, b = pr$beta_bernoulli_beta,
          pool_pip = pip
        )
      } else {
        zratio_harm_inputs(
          pip, edge_prior,
          a = pr$beta_bernoulli_alpha, b = pr$beta_bernoulli_beta
        )
      }
    }
    results$prior_normalizing_ratio_accuracy =
      summarize_prior_normalizing_ratio_accuracy(
        zratio_chains,
        verbose = TRUE, inclusion_probability_inputs = harm_inputs
      )
  }

  # A fit that left the validated range of the surface, in shape or in block
  # size, gets a notice also when the gauge is switched off. The three notices
  # read the per-chain counters, which record what the chains did.
  if(!is.null(zratio_chains) && isTRUE(getOption("bgms.verbose", TRUE))) {
    zratio_isolated_route_notice(
      zratio_chains,
      eta = zratio_eta(pr$pairwise_scale, pr$scale_rate, pr$scale_eta)
    )
    zratio_collapse_notice(zratio_chains)
    zratio_extrapolation_notice(zratio_chains)
  }

  # One pointer to the vignette, printed when the NUTS diagnostics or the
  # trust gauge reported issues.
  if(isTRUE(getOption("bgms.verbose", TRUE)) &&
    (isTRUE(results$nuts_diag$has_issues) ||
      isTRUE(results$prior_normalizing_ratio_accuracy$flagged))) {
    cat("See vignette('diagnostics') for guidance.\n")
  }

  results$.bgm_spec = spec
  if(needs_easybgm_s3_compat()) {
    results
  } else {
    s3_list_to_bgms(results)
  }
}


# ==============================================================================
# build_output_compare()
# ==============================================================================
build_output_compare = function(spec, raw) {
  d = spec$data
  v = spec$variables
  p = spec$prior
  s = spec$sampler
  pc = spec$precomputed

  num_variables = d$num_variables
  num_groups = d$num_groups
  data_columnnames = d$data_columnnames
  num_categories = d$num_categories
  is_ordinal_variable = v$is_ordinal
  difference_selection = p$difference_selection
  difference_prior = p$difference_prior
  contrasts = seq_len(num_groups - 1L)

  # Transpose the SBM allocation samples to iterations by variables.
  raw = lapply(raw, function(chain) {
    if(!is.null(chain$allocation_samples)) {
      chain$allocations = t(chain$allocation_samples)
    }
    chain
  })

  # --- Parameter names --------------------------------------------------------
  # Each variable has one indicator for its main effects, followed by one for
  # each of its pairs with a later variable.
  names_indicators = character()
  for(i in seq_len(num_variables)) {
    names_indicators = c(names_indicators, paste0(data_columnnames[i], " (main)"))
    if(i < num_variables) {
      later = data_columnnames[seq.int(i + 1L, num_variables)]
      names_indicators = c(
        names_indicators,
        paste0(data_columnnames[i], "-", later, " (pairwise)")
      )
    }
  }
  stopifnot(length(names_indicators) == num_variables * (num_variables + 1L) / 2L)

  names_all = list(
    main_baseline = main_effect_names(
      data_columnnames, is_ordinal_variable, num_categories, d$category_levels
    ),
    main_diff = unlist(lapply(contrasts, function(g) {
      main_effect_names(
        data_columnnames, is_ordinal_variable, num_categories,
        d$category_levels,
        prefix = paste0("diff", g, "; ")
      )
    })),
    pairwise_baseline = variable_pair_names(data_columnnames),
    pairwise_diff = unlist(lapply(contrasts, function(g) {
      paste0(variable_pair_names(data_columnnames), " (diff", g, ")")
    })),
    indicators = names_indicators
  )

  # --- Cache for the MCMC summaries -------------------------------------------
  cache = new.env(parent = emptyenv())
  cache$raw = raw
  cache$difference_selection = difference_selection
  cache$main_effect_indices = pc$main_effect_indices
  cache$pairwise_effect_indices = pc$pairwise_effect_indices
  cache$num_variables = num_variables
  cache$num_groups = num_groups
  cache$names_all = names_all
  cache$model_type = "compare"
  cache$summaries_computed = FALSE

  # --- Posterior means of the draws -------------------------------------------
  # The baseline parameters come first in main_samples and pairwise_samples,
  # followed by one block of the same length per contrast.
  num_main = pc$main_effect_indices[nrow(pc$main_effect_indices), 2] + 1
  num_pair = pc$pairwise_effect_indices[
    nrow(pc$pairwise_effect_indices),
    nrow(pc$pairwise_effect_indices) - 1
  ] + 1
  main_means = colMeans(do.call(rbind, lapply(raw, function(ch) ch$main_samples)))
  pair_means = colMeans(do.call(rbind, lapply(raw, function(ch) ch$pairwise_samples)))

  results = list()

  results$posterior_mean_main_baseline = main_effect_matrix(
    main_means[seq_len(num_main)],
    data_columnnames, is_ordinal_variable, num_categories
  )
  results$posterior_mean_pairwise_baseline = fill_symmetric(
    pair_means[seq_len(num_pair)], data_columnnames
  )

  # With one contrast the field holds the matrix, and with more it holds a
  # list of matrices.
  main_diff_list = lapply(contrasts, function(g) {
    main_effect_matrix(
      main_means[g * num_main + seq_len(num_main)],
      data_columnnames, is_ordinal_variable, num_categories
    )
  })
  names(main_diff_list) = paste0("diff", contrasts)
  results$posterior_mean_main_differences = if(length(contrasts) == 1L) {
    main_diff_list[[1L]]
  } else {
    main_diff_list
  }

  pair_diff_list = lapply(contrasts, function(g) {
    fill_symmetric(pair_means[g * num_pair + seq_len(num_pair)], data_columnnames)
  })
  names(pair_diff_list) = paste0("diff", contrasts)
  results$posterior_mean_pairwise_differences = if(length(contrasts) == 1L) {
    pair_diff_list[[1L]]
  } else {
    pair_diff_list
  }

  # --- SBM allocation summaries (Stochastic-Block difference prior) -----------
  has_sbm = difference_selection &&
    identical(difference_prior, "Stochastic-Block") &&
    "allocations" %in% names(raw[[1]])

  if(has_sbm) {
    sbm_convergence = summarize_alloc_pairs(
      allocations = lapply(raw, `[[`, "allocations"),
      node_names  = data_columnnames
    )
    results$posterior_summary_pairwise_allocations = sbm_convergence$sbm_summary
    results$posterior_mean_coclustering_matrix = sbm_convergence$co_occur_matrix

    results = c(results, posterior_summary_SBM(
      lapply(raw, `[[`, "allocations"), p$dirichlet_alpha, p$lambda
    ))
  }

  # --- raw_samples ------------------------------------------------------------
  results$raw_samples = build_raw_samples_list(
    raw, difference_selection, has_sbm,
    parameter_names = names_all
  )

  # --- arguments + class ------------------------------------------------------
  results$arguments = build_arguments(spec)
  # raw holds only the chains that did not fail.
  results$arguments$num_chains = length(raw)
  # The summary fields are NULL here and present in names(fit), for easybgm.
  # results$x = NULL would remove the element; results["x"] = list(NULL) keeps
  # it.
  results["posterior_summary_main_baseline"] = list(NULL)
  results["posterior_summary_pairwise_baseline"] = list(NULL)
  results["posterior_summary_main_differences"] = list(NULL)
  results["posterior_summary_pairwise_differences"] = list(NULL)
  if(difference_selection) {
    results["posterior_summary_indicator"] = list(NULL)
  }
  results$cache = cache
  class(results) = "bgmCompare"

  # --- Sampler diagnostics ----------------------------------------------------
  results = attach_sampler_diagnostics(
    results, raw, s$update_method, s$nuts_max_depth,
    names_main = c(names_all$main_baseline, names_all$main_diff),
    names_pairwise = c(names_all$pairwise_baseline, names_all$pairwise_diff),
    target_accept = s$target_accept
  )

  results$.bgm_spec = spec
  if(needs_easybgm_s3_compat()) {
    results
  } else {
    s3_list_to_bgmCompare(results)
  }
}


# ==============================================================================
# build_arguments()
# ==============================================================================
#
# Makes the $arguments list of a fit from its spec. The list holds the settings
# the fit was made with. The extractors, print, summary, predict and simulate
# read it.
# ==============================================================================
build_arguments = function(spec) {
  stopifnot(inherits(spec, "bgm_spec"))
  model_type = spec$model_type

  if(model_type != "compare") {
    # Fields of every bgm() fit.
    common = list(
      model_type = model_type,
      num_variables = spec$data$num_variables,
      num_cases = spec$data$num_cases,
      na_impute = spec$missing$na_impute,
      iter = spec$sampler$iter,
      warmup = spec$sampler$warmup,
      edge_selection = spec$prior$edge_selection,
      edge_prior = spec$prior$edge_prior,
      inclusion_probability = spec$prior$inclusion_probability,
      beta_bernoulli_alpha = spec$prior$beta_bernoulli_alpha,
      beta_bernoulli_beta = spec$prior$beta_bernoulli_beta,
      beta_bernoulli_alpha_between = spec$prior$beta_bernoulli_alpha_between,
      beta_bernoulli_beta_between = spec$prior$beta_bernoulli_beta_between,
      dirichlet_alpha = spec$prior$dirichlet_alpha,
      lambda = spec$prior$lambda,
      na_action = spec$missing$na_action,
      version = packageVersion("bgms"),
      update_method = spec$sampler$update_method,
      target_accept = spec$sampler$target_accept,
      num_chains = spec$sampler$chains,
      data_columnnames = spec$data$data_columnnames,
      no_variables = spec$data$num_variables
    )

    specific = if(model_type == "ggm") {
      list(
        variable_type = spec$variables$variable_type,
        precision_graph_prior = spec$prior$precision_graph_prior,
        column_means = spec$data$column_means,
        is_continuous = TRUE
      )
    } else if(model_type == "omrf") {
      # One string, such as "ordinal", when every variable has the same type.
      vt = spec$variables$variable_type
      if(length(unique(vt)) == 1L) vt = unique(vt)

      list(
        variable_type = vt,
        pairwise_scale = spec$prior$pairwise_scale,
        main_alpha = spec$prior$main_alpha,
        main_beta = spec$prior$main_beta,
        nuts_max_depth = spec$sampler$nuts_max_depth,
        learn_mass_matrix = spec$sampler$learn_mass_matrix,
        num_categories = spec$data$num_categories,
        category_levels = spec$data$category_levels,
        blume_capel_shift = spec$data$blume_capel_shift,
        baseline_category = spec$variables$baseline_category
      )
    } else {
      list(
        variable_type = spec$variables$variable_type,
        num_discrete = spec$data$num_discrete,
        num_continuous = spec$data$num_continuous,
        pairwise_scale = spec$prior$pairwise_scale,
        main_alpha = spec$prior$main_alpha,
        main_beta = spec$prior$main_beta,
        precision_graph_prior = spec$prior$precision_graph_prior,
        nuts_max_depth = spec$sampler$nuts_max_depth,
        num_categories = spec$data$num_categories,
        category_levels = spec$data$category_levels,
        blume_capel_shift = spec$data$blume_capel_shift,
        data_columnnames_discrete = spec$data$data_columnnames_discrete,
        data_columnnames_continuous = spec$data$data_columnnames_continuous,
        discrete_indices = spec$data$discrete_indices,
        continuous_indices = spec$data$continuous_indices,
        baseline_category = spec$variables$baseline_category,
        is_ordinal = spec$variables$is_ordinal,
        is_mixed = TRUE
      )
    }

    c(common, specific)
  } else {
    list(
      num_variables                      = spec$data$num_variables,
      num_cases                          = spec$data$num_cases,
      iter                               = spec$sampler$iter,
      warmup                             = spec$sampler$warmup,
      pairwise_scale                     = spec$prior$pairwise_scale,
      difference_scale                   = spec$prior$difference_scale,
      difference_selection               = spec$prior$difference_selection,
      main_difference_selection          = spec$prior$main_difference_selection,
      difference_prior                   = spec$prior$difference_prior,
      difference_selection_alpha         = spec$prior$beta_bernoulli_alpha,
      difference_selection_beta          = spec$prior$beta_bernoulli_beta,
      difference_selection_alpha_between = spec$prior$beta_bernoulli_alpha_between,
      difference_selection_beta_between  = spec$prior$beta_bernoulli_beta_between,
      difference_dirichlet_alpha         = spec$prior$dirichlet_alpha,
      difference_lambda                  = spec$prior$lambda,
      inclusion_probability              = spec$prior$inclusion_probability_difference,
      version                            = packageVersion("bgms"),
      update_method                      = spec$sampler$update_method,
      target_accept                      = spec$sampler$target_accept,
      nuts_max_depth                     = spec$sampler$nuts_max_depth,
      learn_mass_matrix                  = spec$sampler$learn_mass_matrix,
      num_chains                         = spec$sampler$chains,
      num_groups                         = spec$data$num_groups,
      data_columnnames                   = spec$data$data_columnnames,
      projection                         = spec$data$projection,
      num_categories                     = spec$data$num_categories,
      category_levels                    = spec$data$category_levels,
      # Counts per group and final category. A count of zero marks a
      # main-effect difference that rests on the prior and not on data. See
      # collapse_categories_across_groups().
      category_support                   = spec$data$category_support,
      blume_capel_shift                  = spec$data$blume_capel_shift,
      is_ordinal_variable                = spec$variables$is_ordinal,
      baseline_category                  = spec$variables$baseline_category,
      group                              = sort(spec$data$group),
      group_labels                       = spec$data$group_labels,
      model_type                         = "compare"
    )
  }
}


# ------------------------------------------------------------------
# main_effect_names
# ------------------------------------------------------------------
# Returns the names of the main-effect parameters of ordinal and Blume-Capel
# variables. An ordinal variable V gets "V (c)" for each category c, and a
# Blume-Capel variable gets "V (linear)" and "V (quadratic)".
#
# The categories of an ordinal variable are recoded to 0..K. A name contains
# the user's original category value when category_levels holds a recode map
# for the variable. A map has one of two forms:
#
#   * OMRF and mixed MRF: an unnamed vector of the sorted original values,
#     of length K + 1, with the reference category first.
#   * bgmCompare: a named lookup, with the original values as names and the
#     recoded category as values. Categories that were collapsed across groups
#     share a recoded category, and their original values are joined with "/",
#     as in "4/5".
#
# Without a usable map (NULL, or an unnamed vector of another length) the
# name contains the recoded category 1..K.
#
# @param category_levels  Optional list with one recode map per variable.
# @param prefix           Text placed before the label inside the brackets.
# ------------------------------------------------------------------
main_effect_names = function(variable_names, is_ordinal, num_categories,
                             category_levels = NULL, prefix = "") {
  out = character()
  for(i in seq_along(variable_names)) {
    map = category_levels[[i]]
    categories = seq_len(num_categories[i])
    labels = if(!is_ordinal[i]) {
      c("linear", "quadratic")
    } else if(!is.null(names(map))) {
      vapply(
        categories,
        function(k) paste(names(map)[as.integer(map) == k], collapse = "/"),
        character(1)
      )
    } else if(length(map) == num_categories[i] + 1L) {
      map[-1L]
    } else {
      categories
    }
    out = c(out, paste0(variable_names[i], " (", prefix, labels, ")"))
  }
  out
}


# ------------------------------------------------------------------
# variable_pair_names
# ------------------------------------------------------------------
# Returns the names "A-B" of all pairs of variables, in the order (1,2),
# (1,3), ..., (2,3), ..., in which the sampler stores the pairwise effects.
# ------------------------------------------------------------------
variable_pair_names = function(variable_names) {
  n = length(variable_names)
  lower = lower.tri(matrix(0, n, n))
  # sprintf() returns no names for fewer than two variables, where paste0()
  # would return "-".
  sprintf("%s-%s", variable_names[col(lower)[lower]], variable_names[row(lower)[lower]])
}


# ------------------------------------------------------------------
# main_effect_matrix
# ------------------------------------------------------------------
# Returns the main effects of ordinal and Blume-Capel variables as a matrix
# with one row per variable. A row holds the category thresholds of an
# ordinal variable, or the linear and quadratic effect of a Blume-Capel
# variable, followed by NA.
#
# @param means  Numeric vector that starts with the main effects, variable
#               by variable.
# ------------------------------------------------------------------
main_effect_matrix = function(means, variable_names, is_ordinal,
                              num_categories) {
  num_params = ifelse(is_ordinal, num_categories, 2L)
  out = matrix(NA,
    nrow = length(variable_names), ncol = max(num_params),
    dimnames = list(
      variable_names,
      paste0("cat (", seq_len(max(num_params)), ")")
    )
  )
  last = cumsum(num_params)
  for(i in seq_along(variable_names)) {
    columns = seq_len(num_params[i])
    out[i, columns] = means[last[i] - num_params[i] + columns]
  }
  out
}


# ------------------------------------------------------------------
# fill_symmetric
# ------------------------------------------------------------------
# Returns a symmetric matrix with a zero diagonal. `values` holds one value
# per pair of variables, in the order of variable_pair_names().
# ------------------------------------------------------------------
fill_symmetric = function(values, variable_names) {
  n = length(variable_names)
  out = matrix(0, nrow = n, ncol = n, dimnames = list(variable_names, variable_names))
  out[lower.tri(out)] = values
  out + t(out)
}


# ------------------------------------------------------------------
# fill_mixed_symmetric
# ------------------------------------------------------------------
# Symmetric matrix of the p discrete and q continuous variables of a mixed
# MRF, in the column order of the data, from one value per pair of variables.
# The values come in the order of the sampler: discrete pairs, continuous
# pairs, discrete-continuous pairs.
#
# @param disc_idx   Columns of the discrete variables in the data.
# @param cont_idx   Columns of the continuous variables in the data.
# ------------------------------------------------------------------
fill_mixed_symmetric = function(values, p, q, disc_idx, cont_idx, dimnames) {
  n = length(dimnames[[1]])
  mat = matrix(0, nrow = n, ncol = n, dimnames = dimnames)
  idx = 0L

  # Discrete-discrete block (upper triangle)
  if(p > 1) {
    for(i in seq_len(p - 1)) {
      for(j in seq(i + 1, p)) {
        idx = idx + 1L
        oi = disc_idx[i]
        oj = disc_idx[j]
        mat[oi, oj] = values[idx]
        mat[oj, oi] = values[idx]
      }
    }
  }

  # Continuous-continuous block (upper triangle)
  if(q > 1) {
    for(i in seq_len(q - 1)) {
      for(j in seq(i + 1, q)) {
        idx = idx + 1L
        oi = cont_idx[i]
        oj = cont_idx[j]
        mat[oi, oj] = values[idx]
        mat[oj, oi] = values[idx]
      }
    }
  }

  # Cross block (all p x q pairs)
  if(p > 0 && q > 0) {
    for(i in seq_len(p)) {
      for(j in seq_len(q)) {
        idx = idx + 1L
        oi = disc_idx[i]
        oj = cont_idx[j]
        mat[oi, oj] = values[idx]
        mat[oj, oi] = values[idx]
      }
    }
  }

  mat
}


# ------------------------------------------------------------------
# build_raw_samples_list
# ------------------------------------------------------------------
# Returns the $raw_samples list of a fit, made from the list of chains.
#
# @param selection  TRUE when edge selection (bgm) or difference selection
#                   (bgmCompare) was on.
# @param has_sbm    TRUE when the chains hold block allocations.
# ------------------------------------------------------------------
build_raw_samples_list = function(raw, selection, has_sbm, parameter_names) {
  list(
    main = lapply(raw, function(chain) chain$main_samples),
    pairwise = lapply(raw, function(chain) chain$pairwise_samples),
    indicator = if(selection) {
      lapply(raw, function(chain) chain$indicator_samples)
    } else {
      NULL
    },
    rb_inclusion = if(selection) {
      lapply(raw, function(chain) chain$rb_inclusion_samples)
    } else {
      NULL
    },
    rb_counts = if(selection) {
      lapply(raw, function(chain) chain$rb_counts)
    } else {
      NULL
    },
    allocations = if(has_sbm) {
      lapply(raw, `[[`, "allocations")
    } else {
      NULL
    },
    nchains = length(raw),
    niter = nrow(raw[[1]]$main_samples),
    parameter_names = parameter_names
  )
}


# ------------------------------------------------------------------
# attach_sampler_diagnostics
# ------------------------------------------------------------------
# Adds nuts_diag to the results list when the sampler was NUTS, and am_diag
# when it was adaptive Metropolis. Other samplers add nothing. The names and
# target_accept go to the adaptive-Metropolis summary.
# ------------------------------------------------------------------
attach_sampler_diagnostics = function(results, raw, update_method,
                                      nuts_max_depth, names_main,
                                      names_pairwise, target_accept) {
  if(update_method == "nuts") {
    results$nuts_diag = summarize_nuts_diagnostics(
      raw,
      nuts_max_depth = nuts_max_depth
    )
  } else if(update_method == "adaptive-metropolis") {
    results$am_diag = summarize_am_diagnostics(
      raw,
      names_main = names_main,
      names_pairwise = names_pairwise,
      target_accept = target_accept
    )
  }
  results
}


# ------------------------------------------------------------------
# needs_easybgm_s3_compat
# ------------------------------------------------------------------
# TRUE, with a warning, when the loaded easybgm is older than 0.5.0. Such a
# version assigns class(fit). On an S7 object that strips the S7_object
# class, and because the base type is not a list, every later `$` on the
# object fails. The builders return a plain S3 list in that case.
#
# The check runs when a fit is built, not when it is read. A fit built before
# easybgm was loaded is an S7 object, and an old easybgm fails on it. NEWS.md
# advises loading easybgm before fitting.
#
# easybgm from 0.5.0 on uses the extractor functions and does not assign
# class(fit).
# ------------------------------------------------------------------
needs_easybgm_s3_compat = function() {
  if(!"easybgm" %in% loadedNamespaces()) {
    return(FALSE)
  }
  ebgm_version = utils::packageVersion("easybgm")
  if(ebgm_version < "0.5.0") {
    warning(
      "easybgm ", ebgm_version, " is not compatible with S7-based bgms objects. ",
      "Running in S3 compatibility mode. ",
      "Please update easybgm to version 0.5.0 or later.",
      call. = FALSE
    )
    return(TRUE)
  }
  FALSE
}
