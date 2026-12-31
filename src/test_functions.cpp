// Functions exported to R for the tests in tests/testthat and for check
// scripts outside the package. The package's R code does not call them. Each
// calls one part of the C++ code without running a fit.

#include <RcppArmadillo.h>

#include "math/cholupdate.h"
#include "mcmc/execution/warmup_schedule.h"
#include "models/bgmCompare/bgmCompare_helper.h"
#include "models/bgmCompare/bgmCompare_logp_and_grad.h"
#include "models/ggm/ggm_gradient.h"
#include "models/ggm/ggm_model.h"
#include "models/ggm/graph_constraint_structure.h"
#include "models/ggm/zratio_engine.h"
#include "models/mixed/mixed_mrf_model.h"
#include "models/omrf/omrf_model.h"
#include "priors/edge_prior_correction.h"
#include "priors/parameter_prior.h"
#include "priors/sbm_edge_prior.h"
#include "rng/rng_utils.h"
#include "utils/common_helpers.h"


// =============================================================================
//   Parameter and scale priors
// =============================================================================
//
// logp and grad of the polymorphic prior classes, and the GGM gradient engine
// built with a chosen prior pair.
// =============================================================================


// [[Rcpp::export]]
Rcpp::List test_parameter_prior(
    const std::string& type,
    double x,
    double scale = 1.0,
    double alpha = 0.5,
    double beta = 0.5
) {
    auto prior = create_parameter_prior(type, scale, alpha, beta);

    return Rcpp::List::create(
        Rcpp::Named("logp") = prior->logp(x),
        Rcpp::Named("grad") = prior->grad(x)
    );
}


// [[Rcpp::export]]
Rcpp::List test_scale_prior(
    const std::string& type,
    double x,
    double shape = 1.0,
    double rate = 1.0
) {
    auto prior = create_scale_prior(type, shape, rate);

    return Rcpp::List::create(
        Rcpp::Named("logp") = prior->logp(x),
        Rcpp::Named("grad") = prior->grad(x)
    );
}


// [[Rcpp::export]]
Rcpp::List test_ggm_logp_and_gradient_prior(
    const arma::vec& theta,
    const arma::mat& suf_stat,
    int n,
    const arma::imat& edge_indicators,
    const std::string& interaction_prior_type = "cauchy",
    double interaction_scale = 1.0,
    double interaction_alpha = 0.5,
    double interaction_beta = 0.5,
    const std::string& diagonal_prior_type = "gamma",
    double diagonal_shape = 1.0,
    double diagonal_rate = 1.0
) {
    GraphConstraintStructure cs;
    cs.build(edge_indicators);

    auto ip = create_parameter_prior(
        interaction_prior_type, interaction_scale,
        interaction_alpha, interaction_beta);
    auto dp = create_scale_prior(diagonal_prior_type, diagonal_shape, diagonal_rate);

    GGMGradientEngine engine;
    engine.rebuild(cs, static_cast<size_t>(n), suf_stat, *ip, *dp);

    auto result = engine.logp_and_gradient(theta);

    return Rcpp::List::create(
        Rcpp::Named("value") = result.first,
        Rcpp::Named("gradient") = Rcpp::wrap(result.second)
    );
}


// =============================================================================
//   GGM gradient engine and zero-edge constraint projection
// =============================================================================
//
// logp_and_gradient and forward_map of the GGM gradient engine under a Cauchy
// slab and a Gamma(1, 1) diagonal prior.
// =============================================================================


// [[Rcpp::export]]
Rcpp::List test_ggm_logp_and_gradient(
    const arma::vec& theta,
    const arma::mat& suf_stat,
    int n,
    const arma::imat& edge_indicators,
    double pairwise_scale)
{
    GraphConstraintStructure cs;
    cs.build(edge_indicators);

    CauchyPrior ip(pairwise_scale);
    GammaScalePrior dp(1.0, 1.0);
    GGMGradientEngine engine;
    engine.rebuild(cs, static_cast<size_t>(n), suf_stat, ip, dp);

    auto result = engine.logp_and_gradient(theta);

    return Rcpp::List::create(
        Rcpp::Named("value") = result.first,
        Rcpp::Named("gradient") = Rcpp::wrap(result.second)
    );
}

// [[Rcpp::export]]
Rcpp::List test_ggm_forward_map(
    const arma::vec& theta,
    const arma::imat& edge_indicators)
{
    GraphConstraintStructure cs;
    cs.build(edge_indicators);

    // Minimal engine just for forward map (no suf_stat needed)
    arma::mat dummy_S(edge_indicators.n_rows, edge_indicators.n_rows, arma::fill::zeros);
    CauchyPrior ip(1.0);
    GammaScalePrior dp(1.0, 1.0);
    GGMGradientEngine engine;
    engine.rebuild(cs, 100, dummy_S, ip, dp);

    const ForwardMapResult& fm = engine.forward_map(theta);

    return Rcpp::List::create(
        Rcpp::Named("Phi") = Rcpp::wrap(fm.Phi),
        Rcpp::Named("K") = Rcpp::wrap(fm.K),
        Rcpp::Named("log_det_jacobian") = fm.log_det_jacobian,
        Rcpp::Named("psi") = Rcpp::wrap(fm.psi)
    );
}


// =============================================================================
//   GGM row-block Gibbs sampler
// =============================================================================
//
// Drives the conjugate within-step in isolation, so its full-conditional math
// can be checked without the between-step, edge moves, or warmup machinery.
// =============================================================================


// -----------------------------------------------------------------------------
// test_ggm_gibbs_sweep:
//   Construct a GGM with a Normal slab and Gamma(alpha=1) diagonal prior, then
//   run n_sweeps full row-block Gibbs sweeps via GGMModel::do_one_gibbs_step()
//   -- the same sweep the GibbsSampler drives in a real run. The graph is fixed
//   (no edge selection). Returns the p x p precision matrix K after every sweep.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_ggm_gibbs_sweep")]]
Rcpp::List test_ggm_gibbs_sweep(
    const arma::mat& suf_stat,
    int n,
    const arma::imat& edge_indicators,
    double pairwise_scale,
    double gamma_shape,
    double gamma_rate,
    int n_sweeps,
    int seed)
{
    const int p = edge_indicators.n_rows;
    auto ip = create_parameter_prior("normal", pairwise_scale);
    auto dp = create_scale_prior("gamma", gamma_shape, gamma_rate);

    arma::mat inc_prob(p, p, arma::fill::value(0.5));
    GGMModel model(n, suf_stat, inc_prob, edge_indicators,
                   /*edge_selection=*/false, std::move(ip), std::move(dp));
    model.set_determinant_tilt(0.0);
    model.set_seed(seed);

    if (!model.row_block_gibbs_eligible()) {
        Rcpp::stop("test_ggm_gibbs_sweep: model is not eligible "
                   "(requires Normal slab, Gamma alpha=1, delta=0).");
    }

    arma::cube K_samples(p, p, n_sweeps);
    for (int s = 0; s < n_sweeps; ++s) {
        model.do_one_gibbs_step(s);
        K_samples.slice(s) = model.get_precision_matrix();
    }

    return Rcpp::List::create(
        Rcpp::Named("K_samples") = K_samples
    );
}


// =============================================================================
//   Mixed MRF gradient engine
// =============================================================================
//
// The theta-space logp_and_gradient of the mixed MRF model.
// =============================================================================


// [[Rcpp::export]]
Rcpp::List test_mixed_logp_and_gradient(
    const arma::vec& params,
    const arma::imat& discrete_observations,
    const arma::mat& continuous_observations,
    const arma::ivec& num_categories,
    const arma::uvec& is_ordinal_variable,
    const arma::ivec& baseline_category,
    const arma::imat& edge_indicators,
    double pairwise_scale,
    double main_alpha = 1.0,
    double main_beta = 1.0,
    std::string interaction_prior_type = "cauchy",
    std::string threshold_prior_type = "beta-prime",
    double threshold_scale = 1.0,
    std::string means_prior_type = "normal",
    double means_scale = 1.0,
    std::string diagonal_prior_type = "gamma",
    double diagonal_shape = 1.0,
    double diagonal_rate = 1.0)
{
    size_t p = discrete_observations.n_cols;
    size_t q = continuous_observations.n_cols;
    size_t total = p + q;

    arma::mat inc_prob(total, total, arma::fill::value(0.5));
    bool edge_selection = false;

    MixedMRFModel model(
        discrete_observations, continuous_observations,
        num_categories, is_ordinal_variable, baseline_category,
        inc_prob, edge_indicators, edge_selection,
        create_parameter_prior(interaction_prior_type, pairwise_scale),
        create_parameter_prior(threshold_prior_type, threshold_scale, main_alpha, main_beta),
        create_parameter_prior(means_prior_type, means_scale),
        create_scale_prior(diagonal_prior_type, diagonal_shape, diagonal_rate),
        42
    );

    auto result = model.logp_and_gradient(params);

    return Rcpp::List::create(
        Rcpp::Named("value") = result.first,
        Rcpp::Named("gradient") = Rcpp::wrap(result.second)
    );
}


// =============================================================================
//   Mixed MRF edge-indicator bookkeeping
// =============================================================================
//
// Builds a small model, runs its edge-indicator sweeps, and returns the internal
// (p+q) x (p+q) indicator matrix. The stochastic block edge prior reads full
// columns of this matrix, so tests check that both triangles stay in sync under
// the discrete, continuous, and cross moves.
// =============================================================================


// -----------------------------------------------------------------------------
// test_mixed_edge_indicator_matrix:
//   Construct a MixedMRFModel with all-ones initial indicators (the
//   run_sampler default), run n_sweeps edge-indicator sweeps with edge
//   selection active, and return the internal edge-indicator matrix.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_mixed_edge_indicator_matrix")]]
arma::imat test_mixed_edge_indicator_matrix(
    const arma::imat& discrete_observations,
    const arma::mat& continuous_observations,
    const arma::ivec& num_categories,
    int n_sweeps,
    int seed
) {
    const int p = discrete_observations.n_cols;
    const int q = continuous_observations.n_cols;
    const int d = p + q;

    arma::uvec is_ordinal(p, arma::fill::ones);
    arma::ivec baseline(p, arma::fill::zeros);
    arma::mat inclusion_probability(d, d);
    inclusion_probability.fill(0.5);
    arma::imat initial_indicators(d, d, arma::fill::ones);

    MixedMRFModel model(
        discrete_observations, continuous_observations,
        num_categories, is_ordinal, baseline,
        inclusion_probability, initial_indicators,
        /*edge_selection=*/true,
        create_parameter_prior("cauchy", 2.5, NA_REAL, NA_REAL),
        create_parameter_prior("beta-prime", 1.0, 0.5, 0.5),
        create_parameter_prior("normal", 1.0, NA_REAL, NA_REAL),
        create_scale_prior("gamma", 1.0, 1.0),
        seed
    );
    model.set_edge_selection_active(true);

    for (int iter = 0; iter < n_sweeps; ++iter) {
        model.prepare_iteration();
        model.update_edge_indicators();
    }

    return model.get_edge_indicators();
}


// =============================================================================
//   OMRF residual-matrix invariant
// =============================================================================
//
// For the test that residual_matrix_ == 2 * observations_double_ *
// pairwise_effects_ still holds after a warmup run of tune_proposal_sd().
// =============================================================================


// Build an all-ordinal OMRF model on the given data, set the pairwise
// effects (which rebuilds residual_matrix_ exactly), then run `warmup`
// iterations of tune_proposal_sd(). Returns the residual matrix the model
// holds afterwards alongside the value the invariant requires, so the
// caller can assert they match.
//
// [[Rcpp::export]]
Rcpp::List test_omrf_residual_invariant(
    const arma::imat& observations,
    const arma::ivec& num_categories,
    const arma::mat& pairwise,
    const int warmup,
    const int seed,
    const double target_accept = 0.44,
    const bool enable_selection = true,
    const bool learn_sd = true
) {
    const int p = static_cast<int>(observations.n_cols);

    // All-ordinal so observations_double_ == observations (no BC centering),
    // making the invariant residual == 2 * X * pairwise hold exactly.
    arma::uvec is_ordinal = arma::ones<arma::uvec>(p);
    arma::ivec baseline   = arma::zeros<arma::ivec>(p);
    arma::mat  incl_prob  = 0.5 * arma::ones<arma::mat>(p, p);
    arma::imat edges      = arma::ones<arma::imat>(p, p);
    edges.diag().zeros();

    auto interaction_prior = create_parameter_prior("cauchy", 2.5, NA_REAL, NA_REAL);
    auto threshold_prior   = create_parameter_prior("beta-prime", 1.0, 0.5, 0.5);

    OMRFModel model(
        observations, num_categories, incl_prob, edges,
        is_ordinal, baseline,
        std::move(interaction_prior), std::move(threshold_prior),
        /*edge_selection=*/false);

    model.set_seed(seed);
    model.set_metropolis_target_accept(target_accept);
    model.set_pairwise_effects(pairwise);  // residual now exactly 2*X*pairwise

    WarmupSchedule schedule(warmup, enable_selection, learn_sd);
    model.init_metropolis_adaptation(schedule);

    for (int iter = 0; iter < warmup; ++iter) {
        model.tune_proposal_sd(iter, schedule);
    }

    const arma::mat residual = model.get_residual_matrix();
    const arma::mat pw       = model.get_pairwise_effects();
    const arma::mat obs_d    = arma::conv_to<arma::mat>::from(observations);
    const arma::mat expected = 2.0 * obs_d * pw;

    return Rcpp::List::create(
        Rcpp::Named("residual")            = residual,
        Rcpp::Named("expected")            = expected,
        Rcpp::Named("pairwise_after")      = pw,
        Rcpp::Named("pairwise_before")     = pairwise,
        Rcpp::Named("max_abs_discrepancy") = arma::abs(residual - expected).max(),
        Rcpp::Named("any_move_accepted")   = (arma::abs(pw - pairwise).max() > 0.0)
    );
}


// =============================================================================
//   bgmCompare log-pseudoposterior and gradient
// =============================================================================
//
// The flat-parameter-space (value, gradient) pair, for comparison with an
// independent reference implementation. The sampler does not use this entry; it
// calls logp_and_gradient() directly.
//
// The flat layout is the sampler's own: overall mains, overall pairs, active
// main differences, active pair differences. See
// vectorize_model_parameters_bgmcompare().
// =============================================================================


// [[Rcpp::export]]
Rcpp::List test_bgmCompare_logp_and_gradient(
    const arma::vec& params,
    const arma::imat& observations,
    const arma::imat& group_indices,
    int num_groups,
    const arma::ivec& num_categories,
    const arma::uvec& is_ordinal_variable,
    const arma::ivec& baseline_category,
    const arma::imat& main_effect_indices,
    const arma::imat& pairwise_effect_indices,
    const arma::imat& inclusion_indicator,
    const arma::mat& projection,
    double pairwise_scale = 1.0,
    double difference_scale = 1.0,
    double main_alpha = 1.0,
    double main_beta = 1.0,
    std::string interaction_prior_type = "cauchy",
    std::string difference_prior_type = "cauchy",
    std::string threshold_prior_type = "beta-prime",
    double threshold_scale = 1.0)
{
  const int num_variables = observations.n_cols;
  const int num_main = count_num_main_effects(
    num_categories, is_ordinal_variable
  );
  const int num_pair = num_variables * (num_variables - 1) / 2;

  auto interaction_prior = create_parameter_prior(
    interaction_prior_type, pairwise_scale
  );
  auto difference_prior = create_parameter_prior(
    difference_prior_type, difference_scale
  );
  auto threshold_prior = create_parameter_prior(
    threshold_prior_type, threshold_scale, main_alpha, main_beta
  );

  arma::mat main_effects(num_main, num_groups, arma::fill::zeros);
  arma::mat pairwise_effects(num_pair, num_groups, arma::fill::zeros);

  auto index_maps = build_index_maps(
    main_effects, pairwise_effects, inclusion_indicator,
    main_effect_indices, pairwise_effect_indices,
    num_categories, is_ordinal_variable
  );
  const arma::imat& main_index = index_maps.first;
  const arma::imat& pair_index = index_maps.second;

  const arma::uword expected = total_length(
    num_variables, main_effect_indices, pairwise_effect_indices,
    inclusion_indicator, num_categories, is_ordinal_variable, num_groups
  );
  if (params.n_elem != expected) {
    Rcpp::stop(
      "params has length %d but the active parameter vector has length %d.",
      static_cast<int>(params.n_elem), static_cast<int>(expected)
    );
  }

  unvectorize_model_parameters_bgmcompare(
    params, main_effects, pairwise_effects, inclusion_indicator,
    main_effect_indices, pairwise_effect_indices, num_groups,
    num_categories, is_ordinal_variable
  );

  std::vector<arma::imat> counts_per_category;
  std::vector<arma::imat> blume_capel_stats;
  std::vector<arma::mat> pairwise_stats;
  compute_sufficient_statistics_bgmcompare(
    observations, group_indices, num_categories, is_ordinal_variable,
    counts_per_category, blume_capel_stats, pairwise_stats
  );

  const arma::vec grad_obs = gradient_observed_active(
    main_effect_indices, pairwise_effect_indices, projection,
    observations, group_indices, num_categories, inclusion_indicator,
    counts_per_category, blume_capel_stats, pairwise_stats,
    num_groups, is_ordinal_variable, baseline_category,
    main_index, pair_index
  );

  const arma::mat observations_double = arma::conv_to<arma::mat>::from(
    observations
  );

  auto result = logp_and_gradient(
    main_effects, pairwise_effects, main_effect_indices,
    pairwise_effect_indices, projection, observations_double, group_indices,
    num_categories, counts_per_category, blume_capel_stats, pairwise_stats,
    num_groups, inclusion_indicator, is_ordinal_variable, baseline_category,
    main_index, pair_index, grad_obs,
    *interaction_prior, *difference_prior, *threshold_prior
  );

  return Rcpp::List::create(
    Rcpp::Named("value") = result.first,
    Rcpp::Named("gradient") = Rcpp::wrap(result.second)
  );
}


// =============================================================================
//   Beta-Bernoulli edge prior correction
// =============================================================================
//
// The log C(theta) interpolator and the corrected inverse-CDF theta draw of the
// normalizing-constant correction, for tests against closed forms and
// quadrature without running a chain.
// =============================================================================


// -----------------------------------------------------------------------------
// test_correction_logC_interp:
//   Evaluate the table interpolator (linear inside the grid, linear-slope
//   extension beyond it) at the supplied points.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_correction_logC_interp")]]
arma::vec test_correction_logC_interp(
    const arma::vec& theta_grid,
    const arma::vec& logC,
    const arma::vec& theta_eval
) {
    EdgePriorCorrection correction(theta_grid, logC);
    arma::vec out(theta_eval.n_elem);
    for (arma::uword k = 0; k < theta_eval.n_elem; ++k) {
        out[k] = correction.log_C(theta_eval[k]);
    }
    return out;
}

// -----------------------------------------------------------------------------
// test_corrected_bb_theta_draw:
//   Run the corrected theta draw as a chain of n_draws updates at fixed
//   conjugate shapes (a_post, b_post), starting from theta_init. The draw
//   window is centered at the current value, so consecutive draws form a
//   Markov chain targeting the corrected conditional.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_corrected_bb_theta_draw")]]
arma::vec test_corrected_bb_theta_draw(
    double a_post,
    double b_post,
    const arma::vec& theta_grid,
    const arma::vec& logC,
    int n_draws,
    int seed,
    double theta_init = 0.5
) {
    EdgePriorCorrection correction(theta_grid, logC);
    SafeRNG rng(seed);
    arma::vec draws(n_draws);
    double current = theta_init;
    for (int k = 0; k < n_draws; ++k) {
        current = correction.draw_theta(rng, a_post, b_post, current);
        draws[k] = current;
    }
    return draws;
}


// =============================================================================
//   Stochastic block edge prior corrections
// =============================================================================
//
// The self-consistent per-edge slopes, the mini-TI label-move correction, and
// the corrected new-cluster collapsed marginal. With a constant slope curve all
// three have closed forms, so tests can pin the numerics without running a
// chain. The optional is_continuous mask (0/1 per node, NULL = all continuous)
// exercises the mixed-MRF path, where only continuous-continuous pairs carry
// the tilt.
// =============================================================================


static SBMCorrection make_test_correction(
    const arma::vec& fprime_density,
    const arma::vec& fprime,
    const arma::vec& quad_theta,
    const arma::vec& quad_f,
    const Rcpp::Nullable<Rcpp::IntegerVector>& is_continuous
) {
    arma::uvec mask;
    if (is_continuous.isNotNull()) {
        mask = Rcpp::as<arma::uvec>(Rcpp::IntegerVector(is_continuous.get()));
    }
    return SBMCorrection(fprime_density, fprime, quad_theta, quad_f, mask);
}

// -----------------------------------------------------------------------------
// test_sbm_compute_ce:
//   Self-consistent per-edge slope matrix for given labels (1-based) and
//   block probabilities.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_sbm_compute_ce")]]
arma::mat test_sbm_compute_ce(
    const arma::ivec& cluster_assign,
    const arma::mat& block_probs,
    const arma::vec& fprime_density,
    const arma::vec& fprime,
    const arma::vec& quad_theta,
    const arma::vec& quad_f,
    const Rcpp::Nullable<Rcpp::IntegerVector> is_continuous = R_NilValue
) {
    SBMCorrection correction = make_test_correction(
        fprime_density, fprime, quad_theta, quad_f, is_continuous);
    arma::uvec z = arma::conv_to<arma::uvec>::from(cluster_assign - 1);
    return compute_ce_sbm(z, block_probs, z.n_elem, correction);
}

// -----------------------------------------------------------------------------
// test_sbm_miniti_node:
//   Mini-TI normalizing-constant difference for moving one node (1-based
//   indices) between clusters.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_sbm_miniti_node")]]
double test_sbm_miniti_node(
    int node,
    const arma::ivec& cluster_assign,
    const arma::mat& block_probs,
    int cur,
    int cand,
    const arma::vec& fprime_density,
    const arma::vec& fprime,
    const arma::vec& quad_theta,
    const arma::vec& quad_f,
    const Rcpp::Nullable<Rcpp::IntegerVector> is_continuous = R_NilValue
) {
    SBMCorrection correction = make_test_correction(
        fprime_density, fprime, quad_theta, quad_f, is_continuous);
    arma::uvec z = arma::conv_to<arma::uvec>::from(cluster_assign - 1);
    arma::vec deg_base = degrees_ld_sbm(z, block_probs, z.n_elem, correction);
    return miniti_node_sbm(
        static_cast<arma::uword>(node - 1), z, block_probs, z.n_elem,
        static_cast<arma::uword>(cur - 1), static_cast<arma::uword>(cand - 1),
        deg_base, correction
    );
}

// -----------------------------------------------------------------------------
// test_sbm_miniti_removal:
//   Mini-TI edge-removal contribution for one node (1-based indices).
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_sbm_miniti_removal")]]
double test_sbm_miniti_removal(
    int node,
    const arma::ivec& cluster_assign,
    const arma::mat& block_probs,
    int cur,
    const arma::vec& fprime_density,
    const arma::vec& fprime,
    const arma::vec& quad_theta,
    const arma::vec& quad_f,
    const Rcpp::Nullable<Rcpp::IntegerVector> is_continuous = R_NilValue
) {
    SBMCorrection correction = make_test_correction(
        fprime_density, fprime, quad_theta, quad_f, is_continuous);
    arma::uvec z = arma::conv_to<arma::uvec>::from(cluster_assign - 1);
    arma::vec deg_base = degrees_ld_sbm(z, block_probs, z.n_elem, correction);
    return miniti_removal_sbm(
        static_cast<arma::uword>(node - 1), z, block_probs, z.n_elem,
        static_cast<arma::uword>(cur - 1), deg_base, correction
    );
}

// -----------------------------------------------------------------------------
// test_sbm_corrected_log_marginal:
//   Corrected collapsed log-marginal for assigning a node (1-based) to a new
//   cluster.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_sbm_corrected_log_marginal")]]
double test_sbm_corrected_log_marginal(
    int node,
    const arma::ivec& cluster_assign,
    const arma::imat& indicator,
    double alpha_between,
    double beta_between,
    const arma::vec& fprime_density,
    const arma::vec& fprime,
    const arma::vec& quad_theta,
    const arma::vec& quad_f,
    const Rcpp::Nullable<Rcpp::IntegerVector> is_continuous = R_NilValue
) {
    SBMCorrection correction = make_test_correction(
        fprime_density, fprime, quad_theta, quad_f, is_continuous);
    arma::uvec z = arma::conv_to<arma::uvec>::from(cluster_assign - 1);
    arma::umat ind = arma::conv_to<arma::umat>::from(indicator);
    return corrected_log_marginal_mfm_sbm(
        z, ind, static_cast<arma::uword>(node - 1), z.n_elem,
        alpha_between, beta_between, correction
    );
}


// =============================================================================
//   Rank-1 Cholesky downdate
// =============================================================================
//
// Returns the success flag, so tests can check that a non-positive-definite
// downdate is reported to the caller (the model classes rebuild the factor when
// it is not).
// =============================================================================


// -----------------------------------------------------------------------------
// test_cholesky_downdate:
//   Apply the rank-1 downdate R'R - uu' and return the resulting factor
//   together with the positive-definiteness flag.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_cholesky_downdate")]]
Rcpp::List test_cholesky_downdate(arma::mat R, arma::vec u, double eps = 1e-12) {
    bool ok = cholesky_downdate(R, u, eps);
    return Rcpp::List::create(Rcpp::Named("R") = R, Rcpp::Named("ok") = ok);
}


// =============================================================================
//   Warmup schedule
// =============================================================================
//
// The stage boundaries and the selection gate of WarmupSchedule for a given
// (warmup, edge_selection, learn_sd, select_during_warmup) configuration, so
// the per-sampler warmup staging can be tested without running a chain.
// =============================================================================


// -----------------------------------------------------------------------------
// test_warmup_schedule:
//   Construct a WarmupSchedule and return its stage boundaries plus the
//   selection_enabled() gate evaluated at each of the supplied iterations.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_warmup_schedule")]]
Rcpp::List test_warmup_schedule(
    int warmup,
    bool edge_selection,
    bool learn_sd,
    bool select_during_warmup,
    Rcpp::IntegerVector probe_iterations
) {
    WarmupSchedule schedule(warmup, edge_selection, learn_sd, select_during_warmup);

    Rcpp::LogicalVector selection_enabled(probe_iterations.size());
    for (int k = 0; k < probe_iterations.size(); ++k) {
        selection_enabled[k] = schedule.selection_enabled(probe_iterations[k]);
    }

    return Rcpp::List::create(
        Rcpp::Named("stage1_end") = schedule.stage1_end,
        Rcpp::Named("stage3a_start") = schedule.stage3a_start,
        Rcpp::Named("stage3b_start") = schedule.stage3b_start,
        Rcpp::Named("stage3c_start") = schedule.stage3c_start,
        Rcpp::Named("total_warmup") = schedule.total_warmup,
        Rcpp::Named("stage3b_skipped") = schedule.stage3b_skipped,
        Rcpp::Named("selection_enabled") = selection_enabled
    );
}


// =============================================================================
//   Hierarchical-spec per-edge Z-ratio engine
// =============================================================================
//
// These entries drive ZRatioEngine in isolation, so its saddle map,
// neighbourhood counts, correction, clamp, and cache can be tested without any
// chain machinery.
// =============================================================================


// -----------------------------------------------------------------------------
// test_zratio_eval:
//   Evaluate log J = log( Z(G-)/Z(G+) ) for one or more edges on a fixed
//   graph through a shared engine (and hence a shared cache). `edges` is an
//   n x 2 matrix of 1-based (i, j) pairs. Returns the vector of log ratios
//   plus cache/counter diagnostics.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_zratio_eval")]]
Rcpp::List test_zratio_eval(
    arma::imat G,
    arma::imat edges,
    arma::vec addc,
    arma::vec tg,
    arma::vec ihat,
    arma::vec ghat,
    arma::vec wt,
    double psi0
) {
    ZRatioEngine engine(addc, tg, ihat, ghat, wt, psi0);
    arma::vec out(edges.n_rows);
    for (arma::uword e = 0; e < edges.n_rows; ++e) {
        out[e] = engine.log_zratio(G, edges(e, 0) - 1, edges(e, 1) - 1);
    }
    return Rcpp::List::create(
        Rcpp::_["log_zratio"] = out,
        Rcpp::_["cache_size"] = engine.cache_size(),
        Rcpp::_["n_hit"] = engine.n_hit(),
        Rcpp::_["n_miss"] = engine.n_miss(),
        Rcpp::_["n_pred"] = engine.n_pred(),
        Rcpp::_["n_add"] = engine.n_add()
    );
}

// -----------------------------------------------------------------------------
// test_zratio_reference:
//   Block-local exact reference log R_e for the edge (i, j) (1-based) on G,
//   via block_reference_logR (full-product endpoint transform). Returns the
//   reference, its batch-means MCSE, the deployed log J for the same edge,
//   and block descriptors. Drives the trust-gauge reference in isolation.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_zratio_reference")]]
Rcpp::List test_zratio_reference(
    arma::imat G,
    int i,
    int j,
    arma::vec addc,
    arma::vec tg,
    arma::vec ihat,
    arma::vec ghat,
    arma::vec wt,
    double psi0,
    double delta,
    double eta,
    int n_draws,
    int burn,
    int seed,
    bool slab_cauchy = false,
    double alpha = 1.0
) {
    ZRatioEngine engine(addc, tg, ihat, ghat, wt, psi0);
    SafeRNG rng(seed);
    engine.set_oracle_params(delta, eta, &rng, n_draws, burn, slab_cauchy,
                             alpha);
    ZRatioBlock bl = engine.extract_block(G, i - 1, j - 1);
    if (!bl.valid) {
        return Rcpp::List::create(Rcpp::_["valid"] = false);
    }
    double logR = NA_REAL, mcse = NA_REAL;
    bool ok =
        engine.block_reference_logR(bl.a_blk, bl.si, bl.sj, n_draws, logR, mcse);
    return Rcpp::List::create(
        Rcpp::_["valid"] = true,
        Rcpp::_["ok"] = ok,
        Rcpp::_["logR"] = logR,
        Rcpp::_["mcse"] = mcse,
        Rcpp::_["m"] = bl.m,
        Rcpp::_["maxbd"] = bl.maxbd,
        Rcpp::_["ncn"] = bl.ncn,
        Rcpp::_["log_zratio"] = engine.log_zratio(G, i - 1, j - 1)
    );
}

// -----------------------------------------------------------------------------
// test_zratio_saddle:
//   The bare two-moment saddle map at (s1, s2), for closed-form checks.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_zratio_saddle")]]
double test_zratio_saddle(
    double s1,
    double s2,
    arma::vec addc,
    arma::vec tg,
    arma::vec ihat,
    arma::vec ghat,
    arma::vec wt,
    double psi0
) {
    ZRatioEngine engine(addc, tg, ihat, ghat, wt, psi0);
    return engine.saddle_ratio(s1, s2);
}

// -----------------------------------------------------------------------------
// test_zratio_surface_eval:
//   Drive the surface deploy for one edge (i, j) (1-based) on G. The
//   `surface` list carries cn/bip sublists (c1, c2 = 9 raw-poly coeffs; the
//   size/dens/log-moment hulls; size_min). Returns the summed (S1, S2), the
//   surface logR, the hot-path log_zratio (which routes through the surface
//   branch under the alpha = 1 Normal cell), and the per-component decomposition
//   for validation against the R deploy_surface.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_zratio_surface_eval")]]
Rcpp::List test_zratio_surface_eval(
    arma::imat G,
    int i,
    int j,
    arma::vec addc,
    arma::vec tg,
    arma::vec ihat,
    arma::vec ghat,
    arma::vec wt,
    double psi0,
    Rcpp::List surface,
    double delta,
    double eta,
    bool slab_cauchy = false,
    double alpha = 1.0
) {
    ZRatioEngine engine(addc, tg, ihat, ghat, wt, psi0);
    engine.set_oracle_params(delta, eta, nullptr,
                             ZRatioEngine::default_oracle_n_sweep,
                             ZRatioEngine::default_oracle_burn, slab_cauchy, alpha);
    engine.set_surface(surface_family_from_list(surface["cn"]),
                       surface_family_from_list(surface["bip"]));
    double s1 = NA_REAL, s2 = NA_REAL, logr = NA_REAL;
    std::vector<SurfaceComp> comps;
    bool valid = engine.surface_moments(G, i - 1, j - 1, s1, s2, logr, comps);
    double lz = engine.log_zratio(G, i - 1, j - 1);
    const int nc = static_cast<int>(comps.size());
    Rcpp::IntegerVector fam(nc), sz(nc), ee(nc), na(nc), nb(nc), used(nc);
    Rcpp::NumericVector dens(nc), cs1(nc), cs2(nc);
    for (int k = 0; k < nc; ++k) {
        fam[k] = comps[k].family;
        sz[k] = comps[k].size;
        ee[k] = comps[k].e;
        na[k] = comps[k].na;
        nb[k] = comps[k].nb;
        used[k] = comps[k].used_surface ? 1 : 0;
        dens[k] = comps[k].dens;
        cs1[k] = comps[k].s1;
        cs2[k] = comps[k].s2;
    }
    return Rcpp::List::create(
        Rcpp::_["valid"] = valid,
        Rcpp::_["has_surface"] = engine.has_surface(),
        Rcpp::_["log_zratio"] = lz,
        Rcpp::_["logR"] = logr,
        Rcpp::_["S1"] = s1,
        Rcpp::_["S2"] = s2,
        Rcpp::_["n_slope_floor"] = engine.n_slope_floor(),
        Rcpp::_["comp"] = Rcpp::DataFrame::create(
            Rcpp::_["family"] = fam, Rcpp::_["size"] = sz, Rcpp::_["e"] = ee,
            Rcpp::_["na"] = na, Rcpp::_["nb"] = nb, Rcpp::_["dens"] = dens,
            Rcpp::_["s1"] = cs1, Rcpp::_["s2"] = cs2,
            Rcpp::_["used_surface"] = used));
}

// -----------------------------------------------------------------------------
// test_zratio_spec_eval:
//   Evaluate log_zratio for every edge in `edges` (1-based) on an engine built
//   from the R-side `zratio` spec list, through the same reader the samplers
//   use (zratio_engine_from_spec). The spec that reaches sample_ggm reaches
//   this engine unchanged, so a test here fails when the engine ignores a
//   policy field that R sets.
//
//   A component entry point can take a different branch from the one a fit
//   takes. Tests of what a fit evaluates go through this entry.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_zratio_spec_eval")]]
Rcpp::List test_zratio_spec_eval(
    Rcpp::List zratio_spec,
    arma::imat G,
    arma::imat edges
) {
    std::shared_ptr<ZRatioEngine> engine = zratio_engine_from_spec(zratio_spec);
    arma::vec out(edges.n_rows);
    for (arma::uword e = 0; e < edges.n_rows; ++e) {
        out[e] = engine->log_zratio(G, edges(e, 0) - 1, edges(e, 1) - 1);
    }
    return Rcpp::List::create(
        Rcpp::_["log_zratio"] = out,
        Rcpp::_["has_surface"] = engine->has_surface(),
        Rcpp::_["mediation_off"] = engine->mediation_off(),
        Rcpp::_["gauge_sweeps"] = zratio_gauge_sweeps_from_spec(zratio_spec),
        Rcpp::_["n_pred"] = static_cast<double>(engine->n_pred()),
        Rcpp::_["n_add"] = static_cast<double>(engine->n_add()),
        Rcpp::_["n_isolated"] = static_cast<double>(engine->n_isolated()),
        Rcpp::_["n_collapsed"] = static_cast<double>(engine->n_collapsed()),
        Rcpp::_["max_collapse_size"] =
            static_cast<double>(engine->max_collapse_size()),
        Rcpp::_["n_collapsed_retained"] =
            static_cast<double>(engine->n_collapsed_retained())
    );
}

// -----------------------------------------------------------------------------
// test_zratio_surface_batch:
//   Set the surface once, then evaluate log_zratio for every edge in
//   `edges` (1-based) on a shared engine, so the deploy-time surface cache
//   persists across the sweep exactly as in the sampler. Returns the logR
//   vector and the prediction/cache diagnostics, for parity and timing checks.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_zratio_surface_batch")]]
Rcpp::List test_zratio_surface_batch(
    arma::imat G,
    arma::imat edges,
    arma::vec addc,
    arma::vec tg,
    arma::vec ihat,
    arma::vec ghat,
    arma::vec wt,
    double psi0,
    Rcpp::List surface,
    double delta,
    double eta,
    bool slab_cauchy = false,
    double alpha = 1.0
) {
    ZRatioEngine engine(addc, tg, ihat, ghat, wt, psi0);
    engine.set_oracle_params(delta, eta, nullptr,
                             ZRatioEngine::default_oracle_n_sweep,
                             ZRatioEngine::default_oracle_burn, slab_cauchy, alpha);
    engine.set_surface(surface_family_from_list(surface["cn"]),
                       surface_family_from_list(surface["bip"]));
    arma::vec out(edges.n_rows);
    for (arma::uword e = 0; e < edges.n_rows; ++e) {
        out[e] = engine.log_zratio(G, edges(e, 0) - 1, edges(e, 1) - 1);
    }
    return Rcpp::List::create(
        Rcpp::_["log_zratio"] = out,
        Rcpp::_["n_pred"] = engine.n_pred(),
        Rcpp::_["n_add"] = engine.n_add(),
        Rcpp::_["n_extrap"] = engine.n_extrap(),
        Rcpp::_["max_extrap_size"] = engine.max_extrap_size(),
        Rcpp::_["n_slope_floor"] = engine.n_slope_floor()
    );
}

// -----------------------------------------------------------------------------
// test_zratio_gold_moments:
//   Per-component gold reference logR for the edge (i, j) (1-based) on G: the
//   block-Gibbs oracle on each non-trivial component's own sub-adjacency,
//   summed through the same saddle closure the surface uses. Drives the gold
//   edge-toggle comparison against the deployed surface and the additive
//   baseline.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_zratio_gold_moments")]]
Rcpp::List test_zratio_gold_moments(
    arma::imat G,
    int i,
    int j,
    arma::vec addc,
    arma::vec tg,
    arma::vec ihat,
    arma::vec ghat,
    arma::vec wt,
    double psi0,
    double delta,
    double eta,
    int n_sweep,
    int burn,
    int seed,
    bool slab_cauchy = false,
    double alpha = 1.0
) {
    ZRatioEngine engine(addc, tg, ihat, ghat, wt, psi0);
    SafeRNG rng(seed);
    engine.set_oracle_params(delta, eta, &rng, n_sweep, burn, slab_cauchy,
                             alpha);
    double s1 = NA_REAL, s2 = NA_REAL, logr = NA_REAL;
    bool valid = engine.gold_moments(G, i - 1, j - 1, s1, s2, logr);
    return Rcpp::List::create(
        Rcpp::_["valid"] = valid,
        Rcpp::_["logR"] = logr,
        Rcpp::_["S1"] = s1,
        Rcpp::_["S2"] = s2,
        // Kernel health at a non-unit shape: the off-diagonal accept rate and
        // the pivot slice sampler's cap hits (expected zero).
        Rcpp::_["im_proposed"] = engine.im_proposed(),
        Rcpp::_["im_accepted"] = engine.im_accepted(),
        Rcpp::_["n_slice_cap"] = engine.n_slice_cap()
    );
}

// -----------------------------------------------------------------------------
// test_zratio_precompute:
//   Fill the cache over the bounded count box, then evaluate the requested
//   edges. Returns the log ratios, the cache size after the fill, and the
//   number of cache misses, so tests can check that precomputed and lazily
//   computed values agree and that no cache miss occurs after the fill.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "test_zratio_precompute")]]
Rcpp::List test_zratio_precompute(
    arma::imat G,
    arma::imat edges,
    arma::vec addc,
    arma::vec tg,
    arma::vec ihat,
    arma::vec ghat,
    arma::vec wt,
    double psi0,
    int ncn_max,
    int bre_max
) {
    ZRatioEngine engine(addc, tg, ihat, ghat, wt, psi0);
    engine.precompute_table(ncn_max, bre_max);
    long preload = engine.cache_size();
    arma::vec out(edges.n_rows);
    for (arma::uword e = 0; e < edges.n_rows; ++e) {
        out[e] = engine.log_zratio(G, edges(e, 0) - 1, edges(e, 1) - 1);
    }
    return Rcpp::List::create(
        Rcpp::_["log_zratio"] = out,
        Rcpp::_["preload"] = preload,
        Rcpp::_["n_miss"] = engine.n_miss()
    );
}
