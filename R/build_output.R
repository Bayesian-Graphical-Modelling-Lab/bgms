# ==============================================================================
# build_output: assemble fit objects from bgm_spec + raw sampler output
# ==============================================================================
#
# build_output() dispatches on the model type to the builders
# build_output_bgm() (GGM and OMRF), build_output_mixed_mrf() and
# build_output_compare(). build_arguments() makes the $arguments list of the fit.
# ==============================================================================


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
# compute_mixed_parameter_indices
# ------------------------------------------------------------------
# Computes slice indices for the mixed MRF flat parameter vector.
# Groups main-effect indices (discrete thresholds, continuous means),
# quadratic-effect indices (continuous precision diagonal), and pairwise indices
# (discrete edges, continuous off-diagonal, cross edges).
#
# @param num_thresholds  Total number of discrete threshold parameters.
# @param p               Number of discrete variables.
# @param q               Number of continuous variables.
#
# Returns: List with components num_thresholds, num_quadratic, main_idx,
#   pairwise_idx.
# ------------------------------------------------------------------
compute_mixed_parameter_indices = function(num_thresholds, p, q) {
  nt = num_thresholds
  nxx = as.integer(p * (p - 1) / 2)
  nyy_total = as.integer(q * (q + 1) / 2)
  nyy_offdiag = as.integer(q * (q - 1) / 2)
  nxy = as.integer(p * q)

  # Offsets in the flat vector (1-based)
  main_discrete_start = 1L
  main_discrete_end = nt
  pairwise_discrete_start = nt + 1L
  pairwise_discrete_end = nt + nxx
  main_continuous_start = nt + nxx + 1L
  main_continuous_end = nt + nxx + q
  pairwise_cross_start = nt + nxx + q + 1L
  pairwise_cross_end = nt + nxx + q + nxy
  pairwise_continuous_start = nt + nxx + q + nxy + 1L

  # Continuous diagonal vs off-diagonal within the continuous block
  precision_diag_within = integer(q)
  precision_offdiag_within = integer(nyy_offdiag)
  k_diag = 0L
  k_off = 0L
  pos = 0L
  for(i in seq_len(q)) {
    for(j in i:q) {
      pos = pos + 1L
      if(i == j) {
        k_diag = k_diag + 1L
        precision_diag_within[k_diag] = pos
      } else {
        k_off = k_off + 1L
        precision_offdiag_within[k_off] = pos
      }
    }
  }
  precision_diag_abs = pairwise_continuous_start - 1L + precision_diag_within
  precision_offdiag_abs = pairwise_continuous_start - 1L + precision_offdiag_within

  # Main: discrete thresholds + continuous means
  # Quadratic: precision diagonal (not a main effect)
  main_idx = c(
    seq(main_discrete_start, main_discrete_end),
    seq(main_continuous_start, main_continuous_end),
    precision_diag_abs
  )

  # Pairwise: discrete + precision off-diagonal + cross
  pairwise_idx = c(
    if(nxx > 0) seq(pairwise_discrete_start, pairwise_discrete_end) else integer(0),
    precision_offdiag_abs,
    if(nxy > 0) seq(pairwise_cross_start, pairwise_cross_end) else integer(0)
  )

  list(
    num_thresholds = nt,
    num_quadratic = q,
    main_idx = main_idx,
    pairwise_idx = pairwise_idx
  )
}


# ------------------------------------------------------------------
# build_raw_samples_list
# ------------------------------------------------------------------
# Assembles the $raw_samples list shared by all output builders.
#
# @param raw              Per-chain list (normalized).
# @param edge_selection   Logical.
# @param edge_prior       Character string naming the edge prior.
# @param names_main       Character vector of main-effect parameter names.
# @param edge_names       Character vector of edge parameter names.
# @param allocation_names Optional character vector; when non-NULL, added
#                         to $parameter_names$allocations.
#
# Returns: List with main, pairwise, indicator, allocations, nchains,
#          niter, parameter_names.
# ------------------------------------------------------------------
build_raw_samples_list = function(raw, edge_selection, edge_prior,
                                  names_main, edge_names,
                                  allocation_names = NULL) {
  list(
    main = lapply(raw, function(chain) chain$main_samples),
    pairwise = lapply(raw, function(chain) chain$pairwise_samples),
    indicator = if(edge_selection) {
      lapply(raw, function(chain) chain$indicator_samples)
    } else {
      NULL
    },
    rb_inclusion = if(edge_selection) {
      lapply(raw, function(chain) chain$rb_inclusion_samples)
    } else {
      NULL
    },
    rb_counts = if(edge_selection) {
      lapply(raw, function(chain) chain$rb_counts)
    } else {
      NULL
    },
    allocations = if(edge_selection &&
      identical(edge_prior, "Stochastic-Block") &&
      "allocations" %in% names(raw[[1]])) {
      lapply(raw, `[[`, "allocations")
    } else {
      NULL
    },
    nchains = length(raw),
    niter = nrow(raw[[1]]$main_samples),
    parameter_names = list(
      main = names_main,
      pairwise = edge_names,
      indicator = if(edge_selection) edge_names else NULL,
      allocations = allocation_names
    )
  )
}


# ------------------------------------------------------------------
# attach_diagnostic_traces
# ------------------------------------------------------------------
# Copy NUTS / adaptive-Metropolis diagnostic traces from a raw C++
# chain onto the normalized chain list `res`, applying the trailing
# "__" naming convention expected by summarize_nuts_diagnostics().
# Each trace is attached only when present
# on the raw chain. Returns `res` with the traces attached.
#
# @param res    Normalized chain list under construction.
# @param chain  Raw per-chain C++ output.
#
# Returns: `res`, with any available diagnostic traces attached.
# ------------------------------------------------------------------
attach_diagnostic_traces = function(res, chain) {
  if(!is.null(chain$treedepth)) res[["treedepth__"]] = chain$treedepth
  if(!is.null(chain$divergent)) res[["divergent__"]] = chain$divergent
  if(!is.null(chain$energy)) res[["energy__"]] = chain$energy
  if(!is.null(chain$accept_prob)) res[["accept_prob__"]] = chain$accept_prob
  if(!is.null(chain$am_accept_prob)) res[["am_accept_prob__"]] = chain$am_accept_prob
  res
}


# ------------------------------------------------------------------
# attach_sampler_diagnostics
# ------------------------------------------------------------------
# Attach the sampler-specific diagnostics block to a results list:
# NUTS diagnostics under "nuts", adaptive-Metropolis diagnostics under
# "adaptive-metropolis", nothing otherwise. The three output builders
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
# mode, and block count) to a results list. All three output builders
# call posterior_summary_SBM() identically; they differ only in the
# `arguments` they pass (bgm/mixed forward build_arguments(spec);
# compare hand-builds list(dirichlet_alpha, lambda)), so that is an
# argument here.
#
# @param results    Results list under construction.
# @param raw        Normalized per-chain list (each carrying $allocations).
# @param arguments  Argument list forwarded to posterior_summary_SBM().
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


# ==============================================================================
# build_output()  --- dispatcher
# ==============================================================================
build_output = function(spec, raw) {
  stopifnot(inherits(spec, "bgm_spec"))

  switch(spec$model_type,
    ggm       = build_output_bgm(spec, raw),
    omrf      = build_output_bgm(spec, raw),
    mixed_mrf = build_output_mixed_mrf(spec, raw),
    compare   = build_output_compare(spec, raw),
    stop("Unknown model_type: ", spec$model_type)
  )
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


# build_output_bgm()  --- unified GGM + OMRF
# ==============================================================================
#
# The two paths share ~80% of logic. Differences:
#   1. Parameter naming: GGM uses "Var (precision)", OMRF uses "Var (k)"
#   2. Main posterior mean shape: GGM = px1, OMRF = pxmax_categories
# ==============================================================================
build_output_bgm = function(spec, raw) {
  d = spec$data
  v = spec$variables
  p = spec$prior
  s = spec$sampler

  is_continuous = v$is_continuous
  num_variables = d$num_variables
  data_columnnames = d$data_columnnames
  edge_selection = p$edge_selection
  edge_prior = p$edge_prior

  # Keep the raw chains for the Z-ratio trust gauge: it needs the untouched
  # indicator layout and the per-chain zratio block, both dropped by the
  # normalization below.
  zratio_chains = if(isTRUE(p$zratio_active)) {
    raw
  } else {
    NULL
  }

  # --- Normalize raw C++ output -----------------------------------------------
  # The C++ GGM/OMRF backends return a flat `samples` matrix (params x iters)
  # via convert_results_to_list(). Split into main and pairwise components and
  # transpose to (iters x params) --- the layout that MCMC summary functions
  # expect.
  if(is_continuous) {
    # GGM: samples contain the upper triangle of the precision matrix
    # (row-major). Diagonal entries are "main"; off-diagonal are "pairwise".
    diag_idx = integer(num_variables)
    offdiag_idx = integer(num_variables * (num_variables - 1L) / 2L)
    pos = 0L
    di = 0L
    oi = 0L
    for(i in seq_len(num_variables)) {
      for(j in i:num_variables) {
        pos = pos + 1L
        if(i == j) {
          di = di + 1L
          diag_idx[di] = pos
        } else {
          oi = oi + 1L
          offdiag_idx[oi] = pos
        }
      }
    }
    raw = lapply(raw, function(chain) {
      samples_t = t(chain$samples)
      res = list(
        main_samples     = samples_t[, diag_idx, drop = FALSE],
        pairwise_samples = samples_t[, offdiag_idx, drop = FALSE],
        userInterrupt    = isTRUE(chain$userInterrupt),
        chain_id         = chain$chain_id
      )
      if(!is.null(chain$indicator_samples)) {
        res$indicator_samples = t(chain$indicator_samples)[, offdiag_idx, drop = FALSE]
      }
      if(!is.null(chain$rb_inclusion_samples)) {
        res$rb_inclusion_samples = t(chain$rb_inclusion_samples)[, offdiag_idx, drop = FALSE]
      }
      if(!is.null(chain$rb_counts)) {
        res$rb_counts = chain$rb_counts[offdiag_idx, , drop = FALSE]
      }
      if(!is.null(chain$allocation_samples)) {
        res$allocations = t(chain$allocation_samples)
      }
      if(!is.null(chain$inclusion_parameter_samples)) {
        res$inclusion_parameter = as.numeric(chain$inclusion_parameter_samples)
      }
      # Final adaptation-averaged NUTS step size (NaN otherwise), for warm starts.
      res$step_size = if(is.null(chain$step_size)) NA_real_ else as.numeric(chain$step_size)
      # Final adapted diagonal metric (NULL otherwise), for warm-starting refits.
      res$inv_mass = if(is.null(chain$inv_mass)) NULL else as.numeric(chain$inv_mass)
      attach_diagnostic_traces(res, chain)
    })
  } else {
    # OMRF: the first num_thresholds params are main effects, the rest are
    # pairwise. NUTS diagnostics use bare names from C++; rename to the
    # trailing-__ convention expected by summarize_nuts_diagnostics().
    num_thresholds = spec$precomputed$num_thresholds
    raw = lapply(raw, function(chain) {
      samples_t = t(chain$samples)
      n_params = ncol(samples_t)
      res = list(
        main_samples     = samples_t[, seq_len(num_thresholds), drop = FALSE],
        pairwise_samples = samples_t[, seq(num_thresholds + 1L, n_params), drop = FALSE],
        userInterrupt    = isTRUE(chain$userInterrupt),
        chain_id         = chain$chain_id
      )
      if(!is.null(chain$indicator_samples)) {
        res$indicator_samples = t(chain$indicator_samples)
      }
      if(!is.null(chain$rb_inclusion_samples)) {
        res$rb_inclusion_samples = t(chain$rb_inclusion_samples)
      }
      if(!is.null(chain$rb_counts)) {
        res$rb_counts = chain$rb_counts
      }
      if(!is.null(chain$allocation_samples)) {
        res$allocations = t(chain$allocation_samples)
      }
      if(!is.null(chain$inclusion_parameter_samples)) {
        res$inclusion_parameter = as.numeric(chain$inclusion_parameter_samples)
      }
      # Final adaptation-averaged NUTS step size (NaN otherwise), for warm starts.
      res$step_size = if(is.null(chain$step_size)) NA_real_ else as.numeric(chain$step_size)
      # Final adapted diagonal metric (NULL otherwise), for warm-starting refits.
      res$inv_mass = if(is.null(chain$inv_mass)) NULL else as.numeric(chain$inv_mass)
      attach_diagnostic_traces(res, chain)
    })
  }

  # --- Parameter names --------------------------------------------------------
  if(is_continuous) {
    # GGM: raw samples are on precision scale; label accordingly
    names_main = paste0(data_columnnames, " (precision)")
    is_ordinal_variable = NULL
    num_categories = NULL
  } else {
    # OMRF: per-category thresholds or BC linear/quadratic
    is_ordinal_variable = v$is_ordinal
    num_categories = d$num_categories
    names_main = character()
    for(vi in seq_len(num_variables)) {
      if(is_ordinal_variable[vi]) {
        cats = ordinal_threshold_labels(
          num_categories[vi],
          if(!is.null(d$category_levels)) d$category_levels[[vi]] else NULL
        )
        names_main = c(
          names_main,
          paste0(data_columnnames[vi], " (", cats, ")")
        )
      } else {
        names_main = c(
          names_main,
          paste0(data_columnnames[vi], " (linear)"),
          paste0(data_columnnames[vi], " (quadratic)")
        )
      }
    }
  }

  edge_names = character()
  for(i in seq_len(num_variables - 1)) {
    for(j in seq(i + 1, num_variables)) {
      edge_names = c(
        edge_names,
        paste0(data_columnnames[i], "-", data_columnnames[j])
      )
    }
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
  cache$is_continuous = is_continuous
  cache$model_type = if(is_continuous) "ggm" else "omrf"
  cache$summaries_computed = FALSE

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
        node_names  = data_columnnames
      )
      results$posterior_summary_pairwise_allocations = sbm_convergence$sbm_summary
      co_occur_matrix = sbm_convergence$co_occur_matrix
    }

    if("inclusion_parameter" %in% names(raw[[1]])) {
      results$inclusion_parameter_samples =
        lapply(raw, `[[`, "inclusion_parameter")
    }
  }

  # Per-chain final NUTS step size, retained on the fit so a refit can
  # warm-start it (NA for non-NUTS runs). Not user-facing.
  results$refit_step_sizes = vapply(
    raw, function(ch) if(is.null(ch$step_size)) NA_real_ else ch$step_size,
    numeric(1)
  )

  # Per-chain final NUTS diagonal metric (inverse mass), retained so a refit can
  # warm-start it (NULL for non-NUTS runs). Not user-facing.
  if(!is.null(raw[[1]]$inv_mass)) {
    results$refit_inv_mass = lapply(raw, `[[`, "inv_mass")
  }

  # --- Posterior mean: main ---------------------------------------------------
  if(is_continuous) {
    # GGM has no main effects
    results$posterior_mean_main = NULL
  } else {
    # OMRF: p x max_categories matrix
    num_params = ifelse(is_ordinal_variable, num_categories, 2L)
    max_num_categories = max(num_params)

    pmm = matrix(NA, nrow = num_variables, ncol = max_num_categories)
    start = 0L
    stop = 0L
    for(vi in seq_len(num_variables)) {
      if(is_ordinal_variable[vi]) {
        start = stop + 1L
        stop = start + num_categories[vi] - 1L
        pmm[vi, seq_len(num_categories[vi])] = main_means[start:stop]
      } else {
        start = stop + 1L
        stop = start + 1L
        pmm[vi, 1:2] = main_means[start:stop]
      }
    }
    results$posterior_mean_main = pmm
    rownames(results$posterior_mean_main) = data_columnnames
    colnames(results$posterior_mean_main) = paste0("cat (", seq_len(ncol(pmm)), ")")
  }

  # --- Posterior mean: associations -------------------------------------------
  # For GGM: C++ stores precision; convert to association scale (* -0.5).
  # For OMRF: C++ already stores association-scale values.
  associations = matrix(0,
    nrow = num_variables, ncol = num_variables,
    dimnames = list(data_columnnames, data_columnnames)
  )
  associations[lower.tri(associations)] = pair_means
  associations = associations + t(associations)
  if(is_continuous) {
    associations = -0.5 * associations
  }
  results$posterior_mean_pairwise = associations

  # --- Residual variance (GGM only) -------------------------------------------
  # C++ stores precision diagonal; residual variance = 1 / precision.
  # Average per-sample inversions to avoid Jensen's inequality bias.
  if(is_continuous) {
    results$posterior_mean_residual_variance = colMeans(1 / pooled_main)
    names(results$posterior_mean_residual_variance) = data_columnnames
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
    results$posterior_mean_indicator = matrix(0,
      nrow = num_variables, ncol = num_variables,
      dimnames = list(data_columnnames, data_columnnames)
    )
    results$posterior_mean_indicator[lower.tri(results$posterior_mean_indicator)] =
      indicator_means
    results$posterior_mean_indicator = results$posterior_mean_indicator +
      t(results$posterior_mean_indicator)

    if(has_sbm) {
      results$posterior_mean_coclustering_matrix = co_occur_matrix
      results = attach_sbm_posterior_summary(results, raw, build_arguments(spec))
    }
  }

  # --- arguments + class ------------------------------------------------------
  results$arguments = build_arguments(spec)
  # Report the number of chains actually kept; failed chains are dropped
  # upstream, so raw holds only the survivors.
  results$arguments$num_chains = length(raw)
  class(results) = "bgms"

  # --- raw_samples ------------------------------------------------------------
  # Allocation samples are per node (one column per variable), so they carry
  # node names, not edge names.
  alloc_names = if(identical(edge_prior, "Stochastic-Block")) {
    data_columnnames
  } else {
    NULL
  }
  results$raw_samples = build_raw_samples_list(
    raw, edge_selection, edge_prior, names_main, edge_names, alloc_names
  )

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
    # normalized chains (indicator_samples is iters x off-diagonal edges) and
    # the edge-prior identity from the spec.
    harm_inputs = if(edge_selection) {
      pip = lapply(raw, function(ch) {
        if(is.null(ch$indicator_samples)) NULL else colMeans(ch$indicator_samples)
      })
      zratio_harm_inputs(
        pip, p$edge_prior,
        a = p$beta_bernoulli_alpha, b = p$beta_bernoulli_beta
      )
    } else {
      NULL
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
      eta = zratio_eta(p$pairwise_scale, p$scale_rate, p$scale_eta)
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
# build_output_mixed_mrf()  --- Mixed MRF builder
# ==============================================================================
#
# Handles the mixed discrete + continuous parameter layout:
#   C++ flat vector: [main_discrete | pairwise_discrete_ut | main_continuous | pairwise_cross | pairwise_continuous_ut]
#   C++ indicators:  [Gxx_ut | Gyy_ut | Gxy]
#
# Splits into main (discrete thresholds, continuous means),
# quadratic (continuous diagonal), and pairwise (discrete,
# continuous off-diagonal, cross). The continuous diagonal is
# stored separately in posterior_mean_residual_variance;
# the diagonal of the pairwise interaction matrix is zero.
# ==============================================================================
build_output_mixed_mrf = function(spec, raw) {
  d = spec$data
  v = spec$variables
  pr = spec$prior
  s = spec$sampler

  p = d$num_discrete
  q = d$num_continuous
  num_variables = d$num_variables
  data_columnnames = d$data_columnnames
  disc_names = d$data_columnnames_discrete
  cont_names = d$data_columnnames_continuous
  disc_idx = d$discrete_indices
  cont_idx = d$continuous_indices
  is_ordinal = v$is_ordinal
  num_categories = d$num_categories
  edge_selection = pr$edge_selection

  # Keep the raw chains for the Z-ratio trust gauge: it needs the untouched
  # indicator layout and the per-chain zratio block, both dropped by the
  # normalization below.
  zratio_chains = if(isTRUE(pr$zratio_active)) {
    raw
  } else {
    NULL
  }

  # --- Compute index layout in flat parameter vector --------------------------
  layout = compute_mixed_parameter_indices(
    num_thresholds = spec$precomputed$num_thresholds,
    p = p,
    q = q
  )
  nt = layout$num_thresholds
  main_idx = layout$main_idx
  pairwise_idx = layout$pairwise_idx

  # --- Indicator index layout -------------------------------------------------
  # C++ indicator vector: [Gxx_ut | Gyy_ut | Gxy]
  # All are pairwise, so indicator_samples maps directly to pairwise order:
  # Discrete, continuous, cross edges --- same order as pairwise_idx above.

  # --- Normalize raw output per chain -----------------------------------------
  raw = lapply(raw, function(chain) {
    samples_t = t(chain$samples)
    res = list(
      main_samples     = samples_t[, main_idx, drop = FALSE],
      pairwise_samples = samples_t[, pairwise_idx, drop = FALSE],
      userInterrupt    = isTRUE(chain$userInterrupt),
      chain_id         = chain$chain_id
    )
    if(!is.null(chain$indicator_samples)) {
      res$indicator_samples = t(chain$indicator_samples)
    }
    if(!is.null(chain$rb_inclusion_samples)) {
      res$rb_inclusion_samples = t(chain$rb_inclusion_samples)
    }
    if(!is.null(chain$rb_counts)) {
      res$rb_counts = chain$rb_counts
    }
    if(!is.null(chain$allocation_samples)) {
      res$allocations = t(chain$allocation_samples)
    }
    if(!is.null(chain$inclusion_parameter_samples)) {
      res$inclusion_parameter = as.numeric(chain$inclusion_parameter_samples)
    }
    attach_diagnostic_traces(res, chain)
  })

  # --- Parameter names --------------------------------------------------------
  # Main effect names (in internal order: discrete first, continuous second)
  names_main = character()
  for(si in seq_len(p)) {
    if(is_ordinal[si]) {
      cats = ordinal_threshold_labels(
        num_categories[si],
        if(!is.null(d$category_levels)) d$category_levels[[si]] else NULL
      )
      names_main = c(names_main, paste0(disc_names[si], " (", cats, ")"))
    } else {
      names_main = c(
        names_main,
        paste0(disc_names[si], " (linear)"),
        paste0(disc_names[si], " (quadratic)")
      )
    }
  }
  for(ji in seq_len(q)) {
    names_main = c(names_main, paste0(cont_names[ji], " (mean)"))
  }
  for(ji in seq_len(q)) {
    names_main = c(names_main, paste0(cont_names[ji], " (precision diag)"))
  }

  # Pairwise edge names --- internal order, mapped to original column names
  # We need a mapping from internal index to original variable name
  # Internal variables: [disc_1, ..., disc_p, cont_1, ..., cont_q]
  # Their original names: c(disc_names, cont_names)
  all_internal_names = c(disc_names, cont_names)

  edge_names = character()
  # Discrete-discrete edges
  if(p > 1) {
    for(i in seq_len(p - 1)) {
      for(j in seq(i + 1, p)) {
        edge_names = c(
          edge_names,
          paste0(disc_names[i], "-", disc_names[j])
        )
      }
    }
  }
  # Continuous-continuous edges (off-diagonal)
  if(q > 1) {
    for(i in seq_len(q - 1)) {
      for(j in seq(i + 1, q)) {
        edge_names = c(
          edge_names,
          paste0(cont_names[i], "-", cont_names[j])
        )
      }
    }
  }
  # Cross edges (discrete-continuous)
  if(p > 0 && q > 0) {
    for(i in seq_len(p)) {
      for(j in seq_len(q)) {
        edge_names = c(
          edge_names,
          paste0(disc_names[i], "-", cont_names[j])
        )
      }
    }
  }

  # --- Lazy MCMC diagnostics cache --------------------------------------------
  cache = new.env(parent = emptyenv())
  cache$raw = raw
  cache$edge_selection = edge_selection
  cache$names_main = names_main
  cache$edge_names = edge_names
  cache$is_continuous = FALSE
  cache$model_type = "mixed_mrf"
  cache$summaries_computed = FALSE

  # --- Compute posterior means from raw samples (cheap) -----------------------
  pooled_main = do.call(rbind, lapply(raw, function(ch) ch$main_samples))
  pooled_pair = do.call(rbind, lapply(raw, function(ch) ch$pairwise_samples))
  main_means = colMeans(pooled_main)
  pair_means = colMeans(pooled_pair)

  # Split main_means into true main effects and quadratic (precision diagonal)
  n_main = nt + q # thresholds + continuous means
  n_quad = layout$num_quadratic # precision diagonal entries

  cache$n_main = n_main
  cache$n_quad = n_quad

  results = list()

  # --- Edge selection summaries (deferred) ------------------------------------
  edge_prior = pr$edge_prior
  has_sbm = FALSE
  if(edge_selection) {
    has_sbm = identical(edge_prior, "Stochastic-Block") &&
      "allocations" %in% names(raw[[1]])

    if(has_sbm) {
      sbm_convergence = summarize_alloc_pairs(
        allocations = lapply(raw, `[[`, "allocations"),
        node_names  = all_internal_names
      )
      results$posterior_summary_pairwise_allocations = sbm_convergence$sbm_summary
      co_occur_matrix = sbm_convergence$co_occur_matrix
    }

    if("inclusion_parameter" %in% names(raw[[1]])) {
      results$inclusion_parameter_samples =
        lapply(raw, `[[`, "inclusion_parameter")
    }
  }

  # --- Posterior mean: main ---------------------------------------------------
  # Discrete main effects: p x max_cats matrix (like OMRF)
  num_params_disc = ifelse(is_ordinal, num_categories, 2L)
  max_num_cats = max(num_params_disc)
  pmm_disc = matrix(NA, nrow = p, ncol = max_num_cats)
  start = 0L
  stop = 0L
  for(si in seq_len(p)) {
    if(is_ordinal[si]) {
      start = stop + 1L
      stop = start + num_categories[si] - 1L
      pmm_disc[si, seq_len(num_categories[si])] = main_means[start:stop]
    } else {
      start = stop + 1L
      stop = start + 1L
      pmm_disc[si, 1:2] = main_means[start:stop]
    }
  }
  rownames(pmm_disc) = disc_names
  colnames(pmm_disc) = paste0("cat (", seq_len(max_num_cats), ")")

  # Continuous main effects: q x 1 matrix (means only)
  pmm_cont = matrix(main_means[nt + seq_len(q)],
    nrow = q, ncol = 1,
    dimnames = list(cont_names, "mean")
  )

  results$posterior_mean_main = list(
    discrete = pmm_disc,
    continuous = pmm_cont
  )

  # --- Posterior mean: associations (all blocks) -----------------------------
  dn = list(data_columnnames, data_columnnames)
  results$posterior_mean_pairwise = fill_mixed_symmetric(
    pair_means, p, q, disc_idx, cont_idx, dn
  )

  # --- Residual variance (continuous diagonal) --------------------------------
  # C++ stores negative association diagonal; residual variance = -1/(2*diag).
  # Average per-sample inversions to avoid Jensen's inequality bias.
  pooled_quad = pooled_main[, nt + q + seq_len(q), drop = FALSE]
  rv = colMeans(-1 / (2 * pooled_quad))
  names(rv) = cont_names
  results$posterior_mean_residual_variance = rv

  # --- Posterior mean: indicator -----------------------------------------------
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
    results$posterior_mean_indicator = fill_mixed_symmetric(
      indicator_means, p, q, disc_idx, cont_idx, dn
    )

    if(has_sbm) {
      results$posterior_mean_coclustering_matrix = co_occur_matrix
      results = attach_sbm_posterior_summary(results, raw, build_arguments(spec))
    }
  }

  # --- arguments + class ------------------------------------------------------
  results$arguments = build_arguments(spec)
  # Report the number of chains actually kept; failed chains are dropped
  # upstream, so raw holds only the survivors.
  results$arguments$num_chains = length(raw)
  # NULL placeholders ensure names(fit) lists these fields for easybgm compat.
  # Use list(NULL) because results$x = NULL removes the element in R.
  results["posterior_summary_main"] = list(NULL)
  results["posterior_summary_pairwise"] = list(NULL)
  if(edge_selection) {
    results["posterior_summary_indicator"] = list(NULL)
  }
  results$cache = cache
  class(results) = "bgms"

  # --- raw_samples ------------------------------------------------------------
  alloc_names = if(identical(edge_prior, "Stochastic-Block")) {
    all_internal_names
  } else {
    NULL
  }
  results$raw_samples = build_raw_samples_list(
    raw, edge_selection, edge_prior, names_main, edge_names, alloc_names
  )

  # --- Sampler diagnostics ----------------------------------------------------
  results = attach_sampler_diagnostics(
    results, raw, s$update_method, s$nuts_max_depth,
    names_main = names_main, names_pairwise = edge_names,
    target_accept = s$target_accept
  )

  # --- Z-ratio trust gauge (hierarchical spec on the continuous block) ---------
  # Only when the in-chain gauge actually ran (see build_output_bgm).
  if(!is.null(zratio_chains) && zratio_gauge_present(zratio_chains)) {
    # Harm channel inputs (F-022). Two blocks, not one: the Z-ratio enters the
    # continuous-continuous edge moves only, so the gauge's pair stream indexes
    # the continuous subgraph and the audited pip vector must be that block
    # alone -- the indicator layout is [Gxx_ut | Gyy_ut | Gxy], so it is the
    # choose(q, 2) columns after the discrete ones, in the same upper-triangle
    # order. A Beta-Bernoulli inclusion parameter, by contrast, is drawn from
    # every edge of the mixed graph, so the feedback pool is the full vector.
    harm_inputs = if(edge_selection) {
      n_disc_edges = if(p > 1) p * (p - 1) / 2 else 0
      n_cont_edges = if(q > 1) q * (q - 1) / 2 else 0
      cc_idx = n_disc_edges + seq_len(n_cont_edges)
      pip_all = lapply(raw, function(ch) {
        if(is.null(ch$indicator_samples)) NULL else colMeans(ch$indicator_samples)
      })
      pip_cc = lapply(pip_all, function(v) if(is.null(v)) NULL else v[cc_idx])
      zratio_harm_inputs(
        pip_cc, edge_prior,
        a = pr$beta_bernoulli_alpha, b = pr$beta_bernoulli_beta,
        pool_pip = pip_all
      )
    } else {
      NULL
    }
    results$zratio_diag = summarize_zratio_gauge(
      zratio_chains,
      verbose = TRUE, harm_inputs = harm_inputs
    )
  }

  # Routing and extrapolation notices: same pair as the GGM path (see
  # build_output_bgm), independent of the gauge and driven by the per-chain
  # counters.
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

  # Normalize SBM allocation samples (variables x iter -> iter x variables).
  raw = lapply(raw, function(chain) {
    if(!is.null(chain$allocation_samples)) {
      chain$allocations = t(chain$allocation_samples)
    }
    chain
  })

  # --- Parameter names --------------------------------------------------------
  names_all = generate_param_names_bgmCompare(
    data_columnnames    = data_columnnames,
    num_categories      = num_categories,
    is_ordinal_variable = is_ordinal_variable,
    num_variables       = num_variables,
    num_groups          = num_groups,
    category_levels     = d$category_levels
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

  # --- Compute baseline means from raw samples (cheap) -------------------------
  num_main = pc$main_effect_indices[nrow(pc$main_effect_indices), 2] + 1
  num_pair = pc$pairwise_effect_indices[
    nrow(pc$pairwise_effect_indices),
    nrow(pc$pairwise_effect_indices) - 1
  ] + 1
  pooled_main_bl = do.call(rbind, lapply(raw, function(ch) ch$main_samples[, 1:num_main, drop = FALSE]))
  pooled_pair_bl = do.call(rbind, lapply(raw, function(ch) ch$pairwise_samples[, 1:num_pair, drop = FALSE]))
  main_bl_means = colMeans(pooled_main_bl)
  pair_bl_means = colMeans(pooled_pair_bl)

  results = list()

  # --- Posterior mean: main baseline ------------------------------------------
  num_params = ifelse(is_ordinal_variable, num_categories, 2L)
  max_num_categories = max(num_params, na.rm = TRUE)

  pmm = matrix(NA, nrow = num_variables, ncol = max_num_categories)
  start = 0L
  stop = 0L
  for(vi in seq_len(num_variables)) {
    if(is_ordinal_variable[vi]) {
      start = stop + 1L
      stop = start + num_categories[vi] - 1L
      pmm[vi, seq_len(num_categories[vi])] = main_bl_means[start:stop]
    } else {
      start = stop + 1L
      stop = start + 1L
      pmm[vi, 1:2] = main_bl_means[start:stop]
    }
  }
  results$posterior_mean_main_baseline = pmm
  rownames(results$posterior_mean_main_baseline) = data_columnnames
  colnames(results$posterior_mean_main_baseline) =
    paste0("cat (", seq_len(ncol(pmm)), ")")

  # --- Posterior mean: associations baseline ----------------------------------
  results$posterior_mean_pairwise_baseline = matrix(0,
    nrow = num_variables, ncol = num_variables,
    dimnames = list(data_columnnames, data_columnnames)
  )
  results$posterior_mean_pairwise_baseline[
    lower.tri(results$posterior_mean_pairwise_baseline)
  ] = pair_bl_means
  results$posterior_mean_pairwise_baseline =
    results$posterior_mean_pairwise_baseline +
    t(results$posterior_mean_pairwise_baseline)

  # --- Posterior mean: main differences ---------------------------------------
  n_main_total = ncol(raw[[1]]$main_samples)
  pooled_main_diff = do.call(rbind, lapply(raw, function(ch) {
    ch$main_samples[, (num_main + 1):n_main_total, drop = FALSE]
  }))
  main_diff_means = colMeans(pooled_main_diff)
  num_contrasts = num_groups - 1L

  main_diff_list = vector("list", num_contrasts)
  for(g in seq_len(num_contrasts)) {
    offset = (g - 1L) * num_main
    pmm_diff = matrix(NA, nrow = num_variables, ncol = max_num_categories)
    start = 0L
    stop = 0L
    for(vi in seq_len(num_variables)) {
      if(is_ordinal_variable[vi]) {
        start = stop + 1L
        stop = start + num_categories[vi] - 1L
        pmm_diff[vi, seq_len(num_categories[vi])] =
          main_diff_means[offset + start:stop]
      } else {
        start = stop + 1L
        stop = start + 1L
        pmm_diff[vi, 1:2] = main_diff_means[offset + start:stop]
      }
    }
    rownames(pmm_diff) = data_columnnames
    colnames(pmm_diff) = paste0("cat (", seq_len(ncol(pmm_diff)), ")")
    main_diff_list[[g]] = pmm_diff
  }
  names(main_diff_list) = paste0("diff", seq_len(num_contrasts))

  if(num_contrasts == 1L) {
    results$posterior_mean_main_differences = main_diff_list[[1L]]
  } else {
    results$posterior_mean_main_differences = main_diff_list
  }

  # --- Posterior mean: associations differences --------------------------------
  n_pair_total = ncol(raw[[1]]$pairwise_samples)
  pooled_pair_diff = do.call(rbind, lapply(raw, function(ch) {
    ch$pairwise_samples[, (num_pair + 1):n_pair_total, drop = FALSE]
  }))
  pair_diff_means = colMeans(pooled_pair_diff)

  pair_diff_list = vector("list", num_contrasts)
  for(g in seq_len(num_contrasts)) {
    offset = (g - 1L) * num_pair
    mat = matrix(0,
      nrow = num_variables, ncol = num_variables,
      dimnames = list(data_columnnames, data_columnnames)
    )
    mat[lower.tri(mat)] = pair_diff_means[offset + seq_len(num_pair)]
    mat = mat + t(mat)
    pair_diff_list[[g]] = mat
  }
  names(pair_diff_list) = paste0("diff", seq_len(num_contrasts))

  if(num_contrasts == 1L) {
    results$posterior_mean_pairwise_differences = pair_diff_list[[1L]]
  } else {
    results$posterior_mean_pairwise_differences = pair_diff_list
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
  results$raw_samples = list(
    main = lapply(raw, function(chain) chain$main_samples),
    pairwise = lapply(raw, function(chain) chain$pairwise_samples),
    indicator = if(difference_selection) {
      lapply(raw, function(chain) chain$indicator_samples)
    } else {
      NULL
    },
    rb_inclusion = if(difference_selection) {
      lapply(raw, function(chain) chain$rb_inclusion_samples)
    } else {
      NULL
    },
    rb_counts = if(difference_selection) {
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
# generate_param_names_bgmCompare()
# ==============================================================================
#
# Build parameter names for bgmCompare models. Used by build_output_compare().
#
# @param data_columnnames  Character vector: variable names.
# @param num_categories  Integer vector: max category per variable.
# @param is_ordinal_variable  Logical vector: TRUE = ordinal, FALSE = BC.
# @param num_variables  Integer: number of variables.
# @param num_groups  Integer: number of groups.
# @param category_levels  Optional list of per-variable recode maps (named
#   lookups from original category value to final 0-based category). When
#   supplied, ordinal threshold names use the original category scale.
#
# Returns: named list with main_baseline, main_diff, pairwise_baseline,
#   pairwise_diff, and indicators character vectors.
# ==============================================================================
generate_param_names_bgmCompare = function(
  data_columnnames,
  num_categories,
  is_ordinal_variable,
  num_variables,
  num_groups,
  category_levels = NULL
) {
  # --- main baselines
  names_main_baseline = character()
  for(v in seq_len(num_variables)) {
    if(is_ordinal_variable[v]) {
      cats = ordinal_threshold_labels(
        num_categories[v],
        if(!is.null(category_levels)) category_levels[[v]] else NULL
      )
      names_main_baseline = c(
        names_main_baseline,
        paste0(data_columnnames[v], " (", cats, ")")
      )
    } else {
      names_main_baseline = c(
        names_main_baseline,
        paste0(data_columnnames[v], " (linear)"),
        paste0(data_columnnames[v], " (quadratic)")
      )
    }
  }

  # --- main differences
  names_main_diff = character()
  for(g in 2:num_groups) {
    for(v in seq_len(num_variables)) {
      if(is_ordinal_variable[v]) {
        cats = ordinal_threshold_labels(
          num_categories[v],
          if(!is.null(category_levels)) category_levels[[v]] else NULL
        )
        names_main_diff = c(
          names_main_diff,
          paste0(data_columnnames[v], " (diff", g - 1, "; ", cats, ")")
        )
      } else {
        names_main_diff = c(
          names_main_diff,
          paste0(data_columnnames[v], " (diff", g - 1, "; linear)"),
          paste0(data_columnnames[v], " (diff", g - 1, "; quadratic)")
        )
      }
    }
  }

  # --- pairwise baselines
  names_pairwise_baseline = character()
  for(i in 1:(num_variables - 1)) {
    for(j in (i + 1):num_variables) {
      names_pairwise_baseline = c(
        names_pairwise_baseline,
        paste0(data_columnnames[i], "-", data_columnnames[j])
      )
    }
  }

  # --- pairwise differences
  names_pairwise_diff = character()
  for(g in 2:num_groups) {
    for(i in 1:(num_variables - 1)) {
      for(j in (i + 1):num_variables) {
        names_pairwise_diff = c(
          names_pairwise_diff,
          paste0(data_columnnames[i], "-", data_columnnames[j], " (diff", g - 1, ")")
        )
      }
    }
  }

  # --- indicators
  generate_indicator_names = function(data_columnnames) {
    V = length(data_columnnames)
    out = character()
    for(i in seq_len(V)) {
      # main (diagonal)
      out = c(out, paste0(data_columnnames[i], " (main)"))
      # then all pairs with i as the first index
      if(i < V) {
        for(j in seq.int(i + 1L, V)) {
          out = c(out, paste0(data_columnnames[i], "-", data_columnnames[j], " (pairwise)"))
        }
      }
    }
    # optional sanity check: length must be V*(V+1)/2
    stopifnot(length(out) == V * (V + 1L) / 2L)
    out
  }
  names_indicators = generate_indicator_names(data_columnnames)

  list(
    main_baseline = names_main_baseline,
    main_diff = names_main_diff,
    pairwise_baseline = names_pairwise_baseline,
    pairwise_diff = names_pairwise_diff,
    indicators = names_indicators
  )
}


# ==============================================================================
# build_arguments()  --- convert spec -> arguments list for fit object
# ==============================================================================
#
# Produces the $arguments list stored in every bgms/bgmCompare fit object.
# Downstream code (extractor functions, simulate, predict, print, summary)
# reads this list to determine model properties.
# ==============================================================================
build_arguments = function(spec) {
  stopifnot(inherits(spec, "bgm_spec"))
  mt = spec$model_type

  if(mt == "ggm") {
    build_arguments_ggm(spec)
  } else if(mt == "omrf") {
    build_arguments_omrf(spec)
  } else if(mt == "mixed_mrf") {
    build_arguments_mixed_mrf(spec)
  } else {
    build_arguments_compare(spec)
  }
}


build_arguments_ggm = function(spec) {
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
}


build_arguments_omrf = function(spec) {
  # Legacy stores user-facing scalar (e.g. "ordinal") when all the same.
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
}


build_arguments_mixed_mrf = function(spec) {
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
}


build_arguments_compare = function(spec) {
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
