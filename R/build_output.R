# ==============================================================================
# build_output: assemble fit objects from bgm_spec + raw sampler output
# ==============================================================================
#
# build_output() sends a bgm() fit to build_output_bgm() and a bgmCompare() fit
# to build_output_compare(). build_arguments() makes the $arguments list of the
# fit. The functions after it hold what the two builders share.
# ==============================================================================


build_output = function(spec, raw) {
  stopifnot(inherits(spec, "bgm_spec"))

  switch(spec$model_type,
    ggm       = build_output_bgm(spec, raw),
    omrf      = build_output_bgm(spec, raw),
    mixed_mrf = build_output_bgm(spec, raw),
    compare   = build_output_compare(spec, raw),
    stop("Unknown model_type: ", spec$model_type)
  )
}


# ==============================================================================
# build_output_bgm()  --- GGM, OMRF and mixed MRF
# ==============================================================================
#
# The model type decides which columns of the sample matrix hold the main
# effects, the pairwise effects and the indicators, how the parameters are
# named, and the shape of the posterior means. The rest is the same for the
# three models.
#
# Mixed MRF: the continuous precision diagonal is stored with the main effects
# and reported in posterior_mean_residual_variance; the diagonal of the
# pairwise matrix is zero.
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
  arguments = build_arguments(spec)

  # Mixed MRF only. The sampler orders the variables as discrete first, then
  # continuous; disc_idx and cont_idx give their columns in the data.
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

  # Keep the raw chains for the Z-ratio trust gauge: it needs the untouched
  # indicator layout and the per-chain zratio block, both dropped by the
  # normalization below.
  zratio_chains = if(isTRUE(pr$zratio_active)) {
    raw
  } else {
    NULL
  }

  # --- Columns of the sample matrix -------------------------------------------
  # The sampler stores a precision matrix as its upper triangle, row by row and
  # with the diagonal. lower.tri() visits the lower triangle column by column,
  # which is the same order.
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
    # The precision diagonal counts as main effects, and the indicators cover
    # the whole triangle.
    main_idx = precision_diag
    pairwise_idx = precision_offdiag
    indicator_idx = precision_offdiag
  } else if(model_type == "omrf") {
    main_idx = seq_len(num_thresholds)
    pairwise_idx = seq(num_thresholds + 1L, nrow(raw[[1]]$samples))
    indicator_idx = TRUE
  } else {
    # Columns: thresholds, discrete pairs, continuous means,
    # discrete-continuous pairs, precision triangle. The indicators have the
    # order discrete pairs, continuous pairs, discrete-continuous pairs, which
    # is the order of pairwise_idx.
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
  # The sampler returns a samples matrix of parameters by iterations. The MCMC
  # summary functions expect iterations by parameters, split into main and
  # pairwise.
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
    if(model_type != "mixed_mrf") {
      # Final NUTS step size and diagonal metric, for warm-starting a refit.
      res$step_size = if(is.null(chain$step_size)) NA_real_ else as.numeric(chain$step_size)
      res$inv_mass = if(is.null(chain$inv_mass)) NULL else as.numeric(chain$inv_mass)
    }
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

  # --- Lazy MCMC diagnostics cache --------------------------------------------
  # Store normalized raw chains and metadata so that ensure_summaries() can
  # compute ESS/Rhat/MCSE on first demand. Posterior_summary_* fields start
  # as NULL and are populated lazily.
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
    # precision diagonal.
    cache$n_main = num_thresholds + q
    cache$n_quad = q
  }

  # --- Compute posterior means from raw samples (cheap) -----------------------
  pooled_main = do.call(rbind, lapply(raw, function(ch) ch$main_samples))
  pooled_pair = do.call(rbind, lapply(raw, function(ch) ch$pairwise_samples))
  main_means = colMeans(pooled_main)
  pair_means = colMeans(pooled_pair)

  results = list()

  # --- Edge selection summaries (deferred) ------------------------------------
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

  if(model_type != "mixed_mrf") {
    # Per-chain final NUTS step size (NA for non-NUTS runs) and diagonal metric
    # (absent for non-NUTS runs), retained on the fit so a refit can warm-start
    # them. Not user-facing.
    results$refit_step_sizes = vapply(
      raw, function(ch) if(is.null(ch$step_size)) NA_real_ else ch$step_size,
      numeric(1)
    )
    if(!is.null(raw[[1]]$inv_mass)) {
      results$refit_inv_mass = lapply(raw, `[[`, "inv_mass")
    }
  }

  # --- Posterior means: main effects, associations, residual variance ---------
  if(model_type == "ggm") {
    # The sampler stores the precision matrix. An association is -1/2 times
    # its off-diagonal entry, and a residual variance is 1 / its diagonal
    # entry, averaged per sample to avoid Jensen's inequality bias.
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
    # The sampler stores the negative association diagonal; residual variance
    # = -1 / (2 * diagonal), averaged per sample to avoid Jensen's inequality
    # bias.
    pooled_quad = pooled_main[, num_thresholds + q + seq_len(q), drop = FALSE]
    rv = colMeans(-1 / (2 * pooled_quad))
    names(rv) = cont_names
    results$posterior_mean_residual_variance = rv
  }

  # --- Posterior mean: indicator + SBM ----------------------------------------
  if(edge_selection) {
    # Report the Rao-Blackwellized inclusion probability as the canonical
    # estimate, matching posterior_summary_indicator and the default of
    # extract_posterior_inclusion_probabilities(); fall back to the raw
    # indicator average for fits without RB draws.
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
      results = attach_sbm_posterior_summary(results, raw, arguments)
    }
  }

  # --- arguments + class ------------------------------------------------------
  results$arguments = arguments
  # Report the number of chains actually kept; failed chains are dropped
  # upstream, so raw holds only the survivors.
  results$arguments$num_chains = length(raw)
  class(results) = "bgms"

  # --- raw_samples ------------------------------------------------------------
  # Allocation samples are per node (one column per variable), so they carry
  # node names, not edge names.
  raw_samples = build_raw_samples_list(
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
  if(model_type != "mixed_mrf") {
    results$raw_samples = raw_samples
  }

  # --- Attach lazy cache for deferred diagnostics -----------------------------
  # NULL placeholders ensure names(fit) lists these fields for easybgm compat.
  # The $.bgms method routes actual access through the cache.
  # Use list(NULL) because results$x = NULL removes the element in R.
  results["posterior_summary_main"] = list(NULL)
  results["posterior_summary_pairwise"] = list(NULL)
  if(edge_selection) {
    results["posterior_summary_indicator"] = list(NULL)
  }
  results$cache = cache
  if(model_type == "mixed_mrf") {
    results$raw_samples = raw_samples
  }

  # --- Sampler diagnostics ----------------------------------------------------
  results = attach_sampler_diagnostics(
    results, raw, s$update_method, s$nuts_max_depth,
    names_main = names_main, names_pairwise = edge_names,
    target_accept = s$target_accept
  )

  # --- Z-ratio trust gauge (hierarchical graph-prior spec) ----------------------
  # Only when the in-chain gauge actually ran; it is on by default but can be
  # switched off (options(bgms.zratio_gauge_sweeps = 0)), so guard against
  # empty output.
  if(!is.null(zratio_chains) && zratio_gauge_present(zratio_chains)) {
    # Harm channel inputs: per-chain edge-inclusion probabilities from the
    # normalized chains and the edge-prior identity from the spec.
    harm_inputs = NULL
    if(edge_selection) {
      pip = lapply(raw, function(ch) {
        if(is.null(ch$indicator_samples)) NULL else colMeans(ch$indicator_samples)
      })
      harm_inputs = if(model_type == "mixed_mrf") {
        # The Z-ratio enters the continuous-continuous edge moves only, so the
        # gauge audits the continuous pairs, which follow the discrete pairs in
        # the indicator order. A Beta-Bernoulli inclusion parameter is drawn
        # from every edge of the mixed graph, so the feedback pool is the full
        # vector.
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
    results$zratio_diag = summarize_zratio_gauge(
      zratio_chains,
      verbose = TRUE, harm_inputs = harm_inputs
    )
  }

  # Routing and extrapolation notices: independent of the gauge (which can be
  # switched off), so a fit that left the surface's validated range -- in shape
  # or in block size -- is never silent. Both read the per-chain counters, so
  # they report what the chains did rather than what the spec intended.
  if(!is.null(zratio_chains) && isTRUE(getOption("bgms.verbose", TRUE))) {
    zratio_isolated_route_notice(
      zratio_chains,
      eta = zratio_eta(pr$pairwise_scale, pr$scale_rate, pr$scale_eta)
    )
    zratio_collapse_notice(zratio_chains)
    zratio_extrapolation_notice(zratio_chains)
  }

  # Single vignette pointer covering both diagnostic blocks: print once if
  # either the NUTS diagnostics or the trust gauge reported issues.
  if(isTRUE(getOption("bgms.verbose", TRUE)) &&
    (isTRUE(results$nuts_diag$has_issues) ||
      isTRUE(results$zratio_diag$flagged))) {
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

  # Normalize SBM allocation samples (variables x iter -> iter x variables).
  raw = lapply(raw, function(chain) {
    if(!is.null(chain$allocation_samples)) {
      chain$allocations = t(chain$allocation_samples)
    }
    chain
  })

  # --- Parameter names --------------------------------------------------------
  # One indicator per variable (its main effects), followed by its pairs with
  # the later variables.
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

  # --- Lazy MCMC diagnostics cache --------------------------------------------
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

  # --- Posterior means from raw samples (cheap) -------------------------------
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

  # One matrix per contrast; a single contrast is stored as the matrix itself.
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

    results = attach_sbm_posterior_summary(
      results, raw,
      list(dirichlet_alpha = p$dirichlet_alpha, lambda = p$lambda)
    )
  }

  # --- raw_samples ------------------------------------------------------------
  results$raw_samples = build_raw_samples_list(
    raw, difference_selection, has_sbm,
    parameter_names = names_all
  )

  # --- arguments + class ------------------------------------------------------
  results$arguments = build_arguments(spec)
  # Report the number of chains actually kept; failed chains are dropped
  # upstream, so raw holds only the survivors.
  results$arguments$num_chains = length(raw)
  # NULL placeholders ensure names(fit) lists these fields for easybgm compat.
  # Use list(NULL) because results$x = NULL removes the element in R.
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
# Makes the $arguments list of a fit from its spec: the settings the fit was
# made with, which the extractors, print, summary, predict and simulate read.
# ==============================================================================
build_arguments = function(spec) {
  stopifnot(inherits(spec, "bgm_spec"))
  model_type = spec$model_type

  if(model_type == "ggm") {
    list(
      num_variables = spec$data$num_variables,
      num_cases = spec$data$num_cases,
      na_impute = spec$missing$na_impute,
      variable_type = spec$variables$variable_type,
      iter = spec$sampler$iter,
      warmup = spec$sampler$warmup,
      edge_selection = spec$prior$edge_selection,
      edge_prior = spec$prior$edge_prior,
      precision_graph_prior = spec$prior$precision_graph_prior,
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
      no_variables = spec$data$num_variables,
      column_means = spec$data$column_means,
      is_continuous = TRUE,
      model_type = "ggm"
    )
  } else if(model_type == "omrf") {
    # One string, such as "ordinal", when every variable has the same type.
    vt = spec$variables$variable_type
    if(length(unique(vt)) == 1L) vt = unique(vt)

    list(
      num_variables                = spec$data$num_variables,
      num_cases                    = spec$data$num_cases,
      na_impute                    = spec$missing$na_impute,
      variable_type                = vt,
      iter                         = spec$sampler$iter,
      warmup                       = spec$sampler$warmup,
      pairwise_scale               = spec$prior$pairwise_scale,
      main_alpha                   = spec$prior$main_alpha,
      main_beta                    = spec$prior$main_beta,
      edge_selection               = spec$prior$edge_selection,
      edge_prior                   = spec$prior$edge_prior,
      inclusion_probability        = spec$prior$inclusion_probability,
      beta_bernoulli_alpha         = spec$prior$beta_bernoulli_alpha,
      beta_bernoulli_beta          = spec$prior$beta_bernoulli_beta,
      beta_bernoulli_alpha_between = spec$prior$beta_bernoulli_alpha_between,
      beta_bernoulli_beta_between  = spec$prior$beta_bernoulli_beta_between,
      dirichlet_alpha              = spec$prior$dirichlet_alpha,
      lambda                       = spec$prior$lambda,
      na_action                    = spec$missing$na_action,
      version                      = packageVersion("bgms"),
      update_method                = spec$sampler$update_method,
      target_accept                = spec$sampler$target_accept,
      nuts_max_depth               = spec$sampler$nuts_max_depth,
      learn_mass_matrix            = spec$sampler$learn_mass_matrix,
      num_chains                   = spec$sampler$chains,
      num_categories               = spec$data$num_categories,
      category_levels              = spec$data$category_levels,
      blume_capel_shift            = spec$data$blume_capel_shift,
      data_columnnames             = spec$data$data_columnnames,
      baseline_category            = spec$variables$baseline_category,
      no_variables                 = spec$data$num_variables,
      model_type                   = "omrf"
    )
  } else if(model_type == "mixed_mrf") {
    list(
      num_variables = spec$data$num_variables,
      num_discrete = spec$data$num_discrete,
      num_continuous = spec$data$num_continuous,
      num_cases = spec$data$num_cases,
      variable_type = spec$variables$variable_type,
      iter = spec$sampler$iter,
      warmup = spec$sampler$warmup,
      pairwise_scale = spec$prior$pairwise_scale,
      main_alpha = spec$prior$main_alpha,
      main_beta = spec$prior$main_beta,
      edge_selection = spec$prior$edge_selection,
      edge_prior = spec$prior$edge_prior,
      precision_graph_prior = spec$prior$precision_graph_prior,
      inclusion_probability = spec$prior$inclusion_probability,
      beta_bernoulli_alpha = spec$prior$beta_bernoulli_alpha,
      beta_bernoulli_beta = spec$prior$beta_bernoulli_beta,
      beta_bernoulli_alpha_between = spec$prior$beta_bernoulli_alpha_between,
      beta_bernoulli_beta_between = spec$prior$beta_bernoulli_beta_between,
      dirichlet_alpha = spec$prior$dirichlet_alpha,
      lambda = spec$prior$lambda,
      na_action = spec$missing$na_action,
      na_impute = spec$missing$na_impute,
      version = packageVersion("bgms"),
      update_method = spec$sampler$update_method,
      target_accept = spec$sampler$target_accept,
      nuts_max_depth = spec$sampler$nuts_max_depth,
      num_chains = spec$sampler$chains,
      num_categories = spec$data$num_categories,
      category_levels = spec$data$category_levels,
      blume_capel_shift = spec$data$blume_capel_shift,
      data_columnnames = spec$data$data_columnnames,
      data_columnnames_discrete = spec$data$data_columnnames_discrete,
      data_columnnames_continuous = spec$data$data_columnnames_continuous,
      discrete_indices = spec$data$discrete_indices,
      continuous_indices = spec$data$continuous_indices,
      baseline_category = spec$variables$baseline_category,
      is_ordinal = spec$variables$is_ordinal,
      no_variables = spec$data$num_variables,
      is_mixed = TRUE,
      model_type = "mixed_mrf"
    )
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
      # Per-group counts on the final category codes: which group-by-category
      # cells are empty, and therefore which main-effect differences rest on the
      # prior rather than on data. See collapse_categories_across_groups().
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
# Names of the main-effect parameters of ordinal and Blume-Capel
# variables: "V (c)" for each category c of an ordinal variable, and
# "V (linear)" and "V (quadratic)" for a Blume-Capel variable.
#
# @param category_levels  Optional list of per-variable recode maps, see
#                         ordinal_threshold_labels().
# @param prefix           Text placed before the label inside the brackets.
# ------------------------------------------------------------------
main_effect_names = function(variable_names, is_ordinal, num_categories,
                             category_levels = NULL, prefix = "") {
  out = character()
  for(i in seq_along(variable_names)) {
    labels = if(is_ordinal[i]) {
      ordinal_threshold_labels(num_categories[i], category_levels[[i]])
    } else {
      c("linear", "quadratic")
    }
    out = c(out, paste0(variable_names[i], " (", prefix, labels, ")"))
  }
  out
}


# ==============================================================================
# ordinal_threshold_labels()
# ------------------------------------------------------------------------------
# Labels for an ordinal variable's category thresholds (recoded categories
# 1..K), in the user's original category scale when the fit carries a recode
# map (category_levels_v). Two map forms are supported:
#
#   * OMRF / mixed-MRF: an UNNAMED vector of the sorted original training
#     values, length K+1 with position 1 the reference category. The originals
#     for categories 1..K are returned directly.
#   * bgmCompare: a NAMED lookup, names = original values, values = the final
#     0-based category. Cross-group collapse makes this many-to-one, so for
#     each final category 1..K the contributing original values are joined with
#     "/" (e.g. "4/5" when originals 4 and 5 merged into one category).
#
# Without a usable map (NULL, or an unnamed vector whose length != K+1) the
# rescored indices 1..K are returned.
ordinal_threshold_labels = function(num_categories_v, category_levels_v = NULL) {
  if(is.null(category_levels_v)) {
    return(seq_len(num_categories_v))
  }
  if(!is.null(names(category_levels_v))) {
    finals = as.integer(category_levels_v)
    originals = names(category_levels_v)
    return(vapply(
      seq_len(num_categories_v),
      function(k) paste(originals[finals == k], collapse = "/"),
      character(1)
    ))
  }
  if(length(category_levels_v) == num_categories_v + 1L) {
    return(category_levels_v[-1L]) # drop the reference category (recoded 0)
  }
  seq_len(num_categories_v)
}


# ------------------------------------------------------------------
# variable_pair_names
# ------------------------------------------------------------------
# Names "A-B" of all pairs of variables, in the order (1,2), (1,3),
# ..., (2,3), ...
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
# Puts the main effects of ordinal and Blume-Capel variables in a
# matrix with one row per variable. A row holds the category
# thresholds of an ordinal variable, or the linear and quadratic effect
# of a Blume-Capel variable, and NA in the columns it does not use.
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
# Symmetric matrix with a zero diagonal from one value per pair of
# variables, in the order of variable_pair_names().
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
# Fills a symmetric (p+q)x(p+q) matrix from a flat vector of edge
# values stored in discrete-discrete / continuous-continuous / cross
# block order. Used for both pairwise means and indicator means in
# the mixed MRF output builder.
#
# @param values     Flat numeric vector of edge values.
# @param p          Number of discrete variables.
# @param q          Number of continuous variables.
# @param disc_idx   Integer vector mapping discrete 1:p to original columns.
# @param cont_idx   Integer vector mapping continuous 1:q to original columns.
# @param dimnames   List of row/colnames for the result matrix.
#
# Returns: Symmetric matrix with values placed in original-column order.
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
# Assembles the $raw_samples list of a fit from the normalized chains.
#
# @param selection  Logical: edge selection (bgm) or difference selection
#                   (bgmCompare) was on.
# @param has_sbm    Logical: the chains carry block allocations.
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
# Attach the sampler-specific diagnostics block to a results list:
# NUTS diagnostics under "nuts", adaptive-Metropolis diagnostics under
# "adaptive-metropolis", nothing otherwise. The two output builders
# differ only in the parameter-name vectors they pass to the AM
# summary, so those are arguments.
#
# @param results        Results list under construction.
# @param raw            Normalized per-chain list.
# @param update_method  Sampler name from spec$sampler$update_method.
# @param nuts_max_depth  Max tree depth (for the NUTS summary).
# @param names_main     Main-effect parameter names (for the AM summary).
# @param names_pairwise Pairwise parameter names (for the AM summary).
# @param target_accept  Target acceptance (for the AM summary).
#
# Returns: `results`, with $nuts_diag or $am_diag attached as applicable.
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
# attach_sbm_posterior_summary
# ------------------------------------------------------------------
# Attach the Stochastic-Block posterior allocation summary (mean,
# mode, and block count) to a results list.
#
# @param results    Results list under construction.
# @param raw        Normalized per-chain list (each carrying $allocations).
# @param arguments  List with dirichlet_alpha and lambda, forwarded to
#                   posterior_summary_SBM().
#
# Returns: `results`, with the three SBM allocation fields attached.
# ------------------------------------------------------------------
attach_sbm_posterior_summary = function(results, raw, arguments) {
  sbm_summary = posterior_summary_SBM(
    allocations = lapply(raw, `[[`, "allocations"),
    arguments = arguments
  )
  results$posterior_mean_allocations = sbm_summary$allocations_mean
  results$posterior_mode_allocations = sbm_summary$allocations_mode
  results$posterior_num_blocks = sbm_summary$blocks
  results
}


# ------------------------------------------------------------------
# needs_easybgm_s3_compat
# ------------------------------------------------------------------
# Returns TRUE when easybgm is loaded at a version that overwrites
# class(fit), which an S7 object does not survive: the assignment
# silently strips the S7_object class, and because the base type is
# not a list every later `$` access on the object fails. In that
# case the builder returns a plain S3 list instead of converting to
# S7.
#
# The gate runs when a fit is BUILT, not when it is read. A fit
# constructed before easybgm was loaded is therefore S7, and old
# easybgm versions fail loudly on it (review F-025-1) -- hence the
# documented advice to load easybgm before fitting.
#
# easybgm >= 0.5.0 uses extractor functions and no longer overwrites
# class(fit), so it is S7-compatible.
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
