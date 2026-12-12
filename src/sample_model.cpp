// R-facing entries that run a sampler for the OMRF, GGM and mixed MRF models
// and for the GGM prior. Each builds its model, fills the sampler
// configuration, and runs the chains through run_mcmc_sampler(). The three
// model entries take the sampler type and the edge-selection setting from R.
// The prior entry uses NUTS on a fixed graph.

#include <vector>
#include <memory>
#include <RcppArmadillo.h>
#include <RcppParallel.h>
#include <tbb/global_control.h>

#include "models/ggm/ggm_model.h"
#include "models/mixed/mixed_mrf_model.h"
#include "models/omrf/omrf_model.h"
#include "utils/progress_manager.h"
#include "utils/common_helpers.h"
#include "priors/edge_prior.h"
#include "priors/parameter_prior.h"
#include "mcmc/execution/chain_result.h"
#include "mcmc/execution/chain_runner.h"
#include "mcmc/execution/sampler_config.h"


// =============================================================================
//   OMRF (ordinal and Blume-Capel variables)
// =============================================================================

// R-exported function to sample from an OMRF model. Takes the model
// specification list, p x p prior inclusion probabilities and initial edge
// indicators, iteration/warmup/chain counts, the sampler type
// ("adaptive-metropolis" or "nuts") with target acceptance and max tree depth,
// the edge prior ("Bernoulli", "Beta-Bernoulli", "Stochastic-Block") with its
// Beta-Bernoulli/SBM hyperparameters, missing-data options (missing_index:
// n_missing x 2, 0-based), seed, thread count, and progress settings
// (progress_callback is called as callback(completed, total), or R_NilValue).
// Returns a list of per-chain results with samples and diagnostics.
// [[Rcpp::export]]
Rcpp::List sample_omrf(
    const Rcpp::List& inputFromR,
    const arma::mat& prior_inclusion_prob,
    const arma::imat& initial_edge_indicators,
    const int no_iter,
    const int no_warmup,
    const int no_chains,
    const bool edge_selection,
    const std::string& sampler_type,
    const int seed,
    const int no_threads,
    const int progress_type,
    SEXP progress_callback = R_NilValue,
    const std::string& edge_prior = "Bernoulli",
    const bool na_impute = false,
    const Rcpp::Nullable<Rcpp::IntegerMatrix> missing_index_nullable = R_NilValue,
    const double beta_bernoulli_alpha = 1.0,
    const double beta_bernoulli_beta = 1.0,
    const double beta_bernoulli_alpha_between = 1.0,
    const double beta_bernoulli_beta_between = 1.0,
    const double dirichlet_alpha = 1.0,
    const double lambda = 1.0,
    const double target_acceptance = 0.8,
    const int max_tree_depth = 10,
    const bool learn_mass_matrix = true,
    const Rcpp::Nullable<Rcpp::List> initial_parameters = R_NilValue,
    const Rcpp::Nullable<Rcpp::NumericVector> initial_step_sizes = R_NilValue,
    const Rcpp::Nullable<Rcpp::List> initial_inv_mass = R_NilValue
) {
    // Create parameter priors from R input
    double pairwise_scale = Rcpp::as<double>(inputFromR["pairwise_scale"]);
    std::string ipt_str = inputFromR.containsElementNamed("interaction_prior_type")
        ? Rcpp::as<std::string>(inputFromR["interaction_prior_type"]) : "cauchy";
    double ia = inputFromR.containsElementNamed("interaction_alpha")
        ? Rcpp::as<double>(inputFromR["interaction_alpha"]) : NA_REAL;
    double ib = inputFromR.containsElementNamed("interaction_beta")
        ? Rcpp::as<double>(inputFromR["interaction_beta"]) : NA_REAL;
    auto interaction_prior = create_parameter_prior(ipt_str, pairwise_scale, ia, ib);

    std::string tpt_str = inputFromR.containsElementNamed("threshold_prior_type")
        ? Rcpp::as<std::string>(inputFromR["threshold_prior_type"]) : "beta-prime";
    double ta = inputFromR.containsElementNamed("main_alpha")
        ? Rcpp::as<double>(inputFromR["main_alpha"]) : 0.5;
    double tb = inputFromR.containsElementNamed("main_beta")
        ? Rcpp::as<double>(inputFromR["main_beta"]) : 0.5;
    double ts = inputFromR.containsElementNamed("threshold_scale")
        ? Rcpp::as<double>(inputFromR["threshold_scale"]) : 1.0;
    auto threshold_prior = create_parameter_prior(tpt_str, ts, ta, tb);

    // Create model from R input
    OMRFModel model = createOMRFModelFromR(
        inputFromR, prior_inclusion_prob, initial_edge_indicators,
        std::move(interaction_prior), std::move(threshold_prior),
        edge_selection);

    // Forward target_accept to the model's MH proposal-SD tuner.
    //   - Under "adaptive-metropolis": user's target_accept goes through
    //     directly (default 0.44 = componentwise RW MH optimum).
    //   - Under "nuts": user's target_accept (default 0.80) is the
    //     HMC step-size dual-averaging target and should not govern the
    //     between-model MH proposal SDs, which are still 1-D componentwise
    //     RW MH. Hardcode 0.44 there to keep the Robbins-Monro proposal-SD
    //     adaptation in warmup stage 3b on the right fixed point.
    const double mh_target = (sampler_type == "nuts") ? 0.44 : target_acceptance;
    model.set_metropolis_target_accept(mh_target);

    // Set up missing data imputation
    if (na_impute && missing_index_nullable.isNotNull()) {
        arma::imat missing_index = Rcpp::as<arma::imat>(
            Rcpp::IntegerMatrix(missing_index_nullable.get()));
        model.set_missing_data(missing_index);
    }

    // Create edge prior
    EdgePrior edge_prior_enum = edge_prior_from_string(edge_prior);
    auto edge_prior_obj = create_edge_prior(
        edge_prior_enum,
        beta_bernoulli_alpha, beta_bernoulli_beta,
        beta_bernoulli_alpha_between, beta_bernoulli_beta_between,
        dirichlet_alpha, lambda
    );

    // Configure sampler
    SamplerConfig config;
    config.sampler_type = sampler_type;
    config.no_iter = no_iter;
    config.no_warmup = no_warmup;
    config.edge_selection = edge_selection;
    config.seed = seed;
    config.target_acceptance = target_acceptance;
    config.max_tree_depth = max_tree_depth;
    config.learn_mass_matrix = learn_mass_matrix;
    config.na_impute = na_impute;

    // Set up progress manager
    ProgressManager pm(no_chains, no_iter, no_warmup, 50, progress_type, true, progress_callback);

    // Optional per-chain warm start (final state of a previous fit).
    std::vector<arma::vec> init_params;
    if (initial_parameters.isNotNull()) {
        Rcpp::List ip(initial_parameters.get());
        init_params.reserve(ip.size());
        for (int c = 0; c < ip.size(); ++c) {
            init_params.push_back(Rcpp::as<arma::vec>(ip[c]));
        }
    }
    std::vector<double> init_step_sizes;
    if (initial_step_sizes.isNotNull()) {
        init_step_sizes = Rcpp::as<std::vector<double>>(
            Rcpp::NumericVector(initial_step_sizes.get()));
    }
    std::vector<arma::vec> init_inv_mass;
    if (initial_inv_mass.isNotNull()) {
        Rcpp::List im(initial_inv_mass.get());
        init_inv_mass.reserve(im.size());
        for (int c = 0; c < im.size(); ++c) {
            init_inv_mass.push_back(Rcpp::as<arma::vec>(im[c]));
        }
    }

    // A warm-start list is per chain: an empty list means cold, otherwise it
    // must carry exactly one entry per chain (each is indexed by chain id).
    auto require_per_chain = [&](std::size_t n, const char* what) {
        if (n != 0 && n != static_cast<std::size_t>(no_chains)) {
            Rcpp::stop("%s has %d entries but there are %d chains; a warm-start "
                       "list must be empty or one entry per chain.",
                       what, static_cast<int>(n), no_chains);
        }
    };
    require_per_chain(init_params.size(), "initial_parameters");
    require_per_chain(init_step_sizes.size(), "initial_step_sizes");
    require_per_chain(init_inv_mass.size(), "initial_inv_mass");

    // Run MCMC using unified infrastructure
    std::vector<ChainResult> results = run_mcmc_sampler(
        model, *edge_prior_obj, config, no_chains, no_threads, pm,
        init_params, init_step_sizes, init_inv_mass);

    // Convert to R list format
    Rcpp::List output = convert_results_to_list(results);

    pm.finish();

    return output;
}


// =============================================================================
//   GGM (continuous variables)
// =============================================================================

// [[Rcpp::export]]
Rcpp::List sample_ggm(
    const Rcpp::List& inputFromR,
    const arma::mat& prior_inclusion_prob,
    const arma::imat& initial_edge_indicators,
    const int no_iter,
    const int no_warmup,
    const int no_chains,
    const bool edge_selection,
    const std::string& sampler_type,
    const int seed,
    const int no_threads,
    const int progress_type,
    SEXP progress_callback = R_NilValue,
    const std::string& edge_prior = "Bernoulli",
    const double beta_bernoulli_alpha = 1.0,
    const double beta_bernoulli_beta = 1.0,
    const double beta_bernoulli_alpha_between = 1.0,
    const double beta_bernoulli_beta_between = 1.0,
    const double dirichlet_alpha = 1.0,
    const double lambda = 1.0,
    const double target_acceptance = 0.8,
    const int max_tree_depth = 10,
    const bool learn_mass_matrix = true,
    const bool na_impute = false,
    const Rcpp::Nullable<Rcpp::IntegerMatrix> missing_index_nullable = R_NilValue,
    const double delta = 0.0,
    const Rcpp::Nullable<Rcpp::List> edge_prior_correction = R_NilValue,
    const Rcpp::Nullable<Rcpp::List> zratio_spec = R_NilValue
) {

    // Create parameter priors from R input
    double pairwise_scale = Rcpp::as<double>(inputFromR["pairwise_scale"]);
    std::string ipt_str = inputFromR.containsElementNamed("interaction_prior_type")
        ? Rcpp::as<std::string>(inputFromR["interaction_prior_type"]) : "cauchy";
    double ia = inputFromR.containsElementNamed("interaction_alpha")
        ? Rcpp::as<double>(inputFromR["interaction_alpha"]) : NA_REAL;
    double ib = inputFromR.containsElementNamed("interaction_beta")
        ? Rcpp::as<double>(inputFromR["interaction_beta"]) : NA_REAL;

    auto interaction_prior = create_parameter_prior(
        ipt_str, pairwise_scale, ia, ib);

    // Scale prior on precision diagonal
    std::string spt_str = inputFromR.containsElementNamed("scale_prior_type")
        ? Rcpp::as<std::string>(inputFromR["scale_prior_type"]) : "gamma";
    double s_shape = inputFromR.containsElementNamed("scale_shape")
        ? Rcpp::as<double>(inputFromR["scale_shape"]) : 1.0;
    double s_rate = inputFromR.containsElementNamed("scale_rate")
        ? Rcpp::as<double>(inputFromR["scale_rate"]) : 1.0;

    auto diagonal_prior = create_scale_prior(spt_str, s_shape, s_rate);

    // Create model from R input
    GGMModel model = createGGMModelFromR(
        inputFromR, prior_inclusion_prob, initial_edge_indicators,
        edge_selection, std::move(interaction_prior),
        std::move(diagonal_prior), na_impute);

    // Forward target_accept to the model's between-model MH proposal-SD tuner,
    // as in sample_omrf() above. Only adaptive-metropolis and nuts run the
    // componentwise RW edge move that consumes it; the gibbs within-step and
    // its full-conditional edge move are exact and tune nothing, so the gibbs
    // path must not set an MH target.
    if (sampler_type != "gibbs") {
        const double mh_target =
            (sampler_type == "adaptive-metropolis") ? target_acceptance : 0.44;
        model.set_metropolis_target_accept(mh_target);
    }

    // Determinant-tilt prior on |K|: shifts both NUTS and MH targets by
    // delta * log|K|. delta = 0 is the default (untilted). Consumed by
    // both gradient paths and all four MH ratios in GGMModel.
    model.set_determinant_tilt(delta);

    // The row-block Gibbs sampler covers a Normal or Cauchy slab on the
    // off-diagonals and a Gamma prior on the precision diagonal. Fail fast
    // with a clear message rather than let update_row_block_gibbs cast a
    // mismatched prior.
    if (sampler_type == "gibbs" && !model.row_block_gibbs_eligible()) {
        Rcpp::stop(
            "update_method = \"gibbs\" needs a Normal or Cauchy interaction "
            "(slab) prior and a Gamma scale prior on the precision diagonal. "
            "The current priors do not meet this; use another update method "
            "or adjust the priors.");
    }


    // Hierarchical prior specification: attach the per-edge Z-ratio engine
    // so the between-edge moves target p(K | Gamma) = rho_Gamma(K)/Z(Gamma).
    // The constants are resolved at R spec-build (zratio_constants); each
    // chain clone deep-copies the engine with its cache.
    // The spec carries the whole deployment policy R resolved (constants,
    // absolute-moment surfaces, isolated-edge routing, gauge sweeps).
    // zratio_engine_from_spec is the one place that reads it, shared with the
    // mixed sampler and test_zratio_spec_eval() so the routes cannot diverge.
    // The rng pointer is rebound per chain clone by GGMModel.
    int zratio_gauge_sweeps = 0;
    if (zratio_spec.isNotNull()) {
        Rcpp::List zs(zratio_spec.get());
        zratio_gauge_sweeps = zratio_gauge_sweeps_from_spec(zs);
        model.set_zratio_engine(zratio_engine_from_spec(zs));
    }

    // Set up missing data imputation (same pattern as OMRF)
    if (na_impute && missing_index_nullable.isNotNull()) {
        arma::imat missing_index = Rcpp::as<arma::imat>(
            Rcpp::IntegerMatrix(missing_index_nullable.get()));
        model.set_missing_data(missing_index);
    }

    // Configure sampler
    SamplerConfig config;
    config.sampler_type = sampler_type;
    config.no_iter = no_iter;
    config.no_warmup = no_warmup;
    config.edge_selection = edge_selection;
    config.seed = seed;
    config.target_acceptance = target_acceptance;
    config.max_tree_depth = max_tree_depth;
    config.learn_mass_matrix = learn_mass_matrix;
    config.na_impute = na_impute;
    config.zratio_gauge_sweeps = zratio_gauge_sweeps;

    // Set up progress manager
    ProgressManager pm(no_chains, no_iter, no_warmup, 50, progress_type, true, progress_callback);

    // Create edge prior
    EdgePrior edge_prior_enum = edge_prior_from_string(edge_prior);
    auto edge_prior_obj = create_edge_prior(
        edge_prior_enum,
        beta_bernoulli_alpha, beta_bernoulli_beta,
        beta_bernoulli_alpha_between, beta_bernoulli_beta_between,
        dirichlet_alpha, lambda
    );

    // Attach the normalizing-constant correction (curves built from the
    // tilted prior sampler at fit setup) so the hyperparameter updates
    // target the corrected conditionals.
    attach_edge_prior_correction(
        edge_prior_obj.get(), edge_prior_correction, "sample_ggm");

    // Run MCMC using unified infrastructure
    std::vector<ChainResult> results = run_mcmc_sampler(
        model, *edge_prior_obj, config, no_chains, no_threads, pm);

    // Convert to R list format
    Rcpp::List output = convert_results_to_list(results);

    pm.finish();

    return output;
}


// =============================================================================
//   Mixed MRF (discrete and continuous variables)
// =============================================================================

// R-exported function to sample from a Mixed MRF model. Takes the model
// specification list (discrete_observations: integer n x p,
// continuous_observations: numeric n x q, num_categories /
// is_ordinal_variable / baseline_category: length-p vectors, main_alpha,
// main_beta, pairwise_scale), (p+q) x (p+q) prior inclusion probabilities and
// initial edge indicators, iteration/warmup/chain counts, the sampler type
// ("adaptive-metropolis" or "nuts") with target acceptance and max tree
// depth, the edge prior with its Beta-Bernoulli/SBM hyperparameters,
// missing-data indices (n_miss x 2, 0-based, per block), the
// determinant-tilt exponent delta on |Kyy|, the normalizing-constant
// correction list for hierarchical edge priors (see R/correction_tables.R,
// or R_NilValue), and the Z-ratio spec for the continuous block (constants +
// surfaces, or R_NilValue for the joint spec). Progress_callback
// is called as callback(completed, total), or R_NilValue.
// Returns a list of per-chain results with samples and diagnostics.
// [[Rcpp::export]]
Rcpp::List sample_mixed_mrf(
    const Rcpp::List& inputFromR,
    const arma::mat& prior_inclusion_prob,
    const arma::imat& initial_edge_indicators,
    const int no_iter,
    const int no_warmup,
    const int no_chains,
    const bool edge_selection,
    const int seed,
    const int no_threads,
    const int progress_type,
    SEXP progress_callback = R_NilValue,
    const std::string& edge_prior = "Bernoulli",
    const double beta_bernoulli_alpha = 1.0,
    const double beta_bernoulli_beta = 1.0,
    const double beta_bernoulli_alpha_between = 1.0,
    const double beta_bernoulli_beta_between = 1.0,
    const double dirichlet_alpha = 1.0,
    const double lambda = 1.0,
    const std::string& sampler_type = "adaptive-metropolis",
    const double target_acceptance = 0.80,
    const int max_tree_depth = 10,
    const bool learn_mass_matrix = true,
    const bool na_impute = false,
    const Rcpp::Nullable<Rcpp::IntegerMatrix> missing_index_discrete_nullable = R_NilValue,
    const Rcpp::Nullable<Rcpp::IntegerMatrix> missing_index_continuous_nullable = R_NilValue,
    const double delta = 0.0,
    const Rcpp::Nullable<Rcpp::List> edge_prior_correction = R_NilValue,
    const Rcpp::Nullable<Rcpp::List> zratio_spec = R_NilValue
) {
    // Extract model inputs from R list
    arma::imat discrete_obs = Rcpp::as<arma::imat>(inputFromR["discrete_observations"]);
    arma::mat continuous_obs = Rcpp::as<arma::mat>(inputFromR["continuous_observations"]);
    arma::ivec num_categories = Rcpp::as<arma::ivec>(inputFromR["num_categories"]);
    arma::uvec is_ordinal = Rcpp::as<arma::uvec>(inputFromR["is_ordinal_variable"]);
    arma::ivec baseline_cat = Rcpp::as<arma::ivec>(inputFromR["baseline_category"]);

    // Create parameter priors from R input
    double pairwise_scale = Rcpp::as<double>(inputFromR["pairwise_scale"]);
    std::string ipt_str = inputFromR.containsElementNamed("interaction_prior_type")
        ? Rcpp::as<std::string>(inputFromR["interaction_prior_type"]) : "cauchy";
    double ia = inputFromR.containsElementNamed("interaction_alpha")
        ? Rcpp::as<double>(inputFromR["interaction_alpha"]) : NA_REAL;
    double ib = inputFromR.containsElementNamed("interaction_beta")
        ? Rcpp::as<double>(inputFromR["interaction_beta"]) : NA_REAL;
    auto interaction_prior = create_parameter_prior(ipt_str, pairwise_scale, ia, ib);

    // Threshold prior
    std::string tpt_str = inputFromR.containsElementNamed("threshold_prior_type")
        ? Rcpp::as<std::string>(inputFromR["threshold_prior_type"]) : "beta-prime";
    double ta = inputFromR.containsElementNamed("main_alpha")
        ? Rcpp::as<double>(inputFromR["main_alpha"]) : 0.5;
    double tb = inputFromR.containsElementNamed("main_beta")
        ? Rcpp::as<double>(inputFromR["main_beta"]) : 0.5;
    double ts = inputFromR.containsElementNamed("threshold_scale")
        ? Rcpp::as<double>(inputFromR["threshold_scale"]) : 1.0;
    auto threshold_prior = create_parameter_prior(tpt_str, ts, ta, tb);

    // Means prior (continuous means)
    std::string mpt_str = inputFromR.containsElementNamed("means_prior_type")
        ? Rcpp::as<std::string>(inputFromR["means_prior_type"]) : "normal";
    double ms = inputFromR.containsElementNamed("means_scale")
        ? Rcpp::as<double>(inputFromR["means_scale"]) : 1.0;
    double ma = inputFromR.containsElementNamed("means_alpha")
        ? Rcpp::as<double>(inputFromR["means_alpha"]) : NA_REAL;
    double mb = inputFromR.containsElementNamed("means_beta")
        ? Rcpp::as<double>(inputFromR["means_beta"]) : NA_REAL;
    auto means_prior = create_parameter_prior(mpt_str, ms, ma, mb);

    // Diagonal prior (precision diagonal)
    std::string spt_str = inputFromR.containsElementNamed("scale_prior_type")
        ? Rcpp::as<std::string>(inputFromR["scale_prior_type"]) : "gamma";
    double s_shape = inputFromR.containsElementNamed("scale_shape")
        ? Rcpp::as<double>(inputFromR["scale_shape"]) : 1.0;
    double s_rate = inputFromR.containsElementNamed("scale_rate")
        ? Rcpp::as<double>(inputFromR["scale_rate"]) : 1.0;
    auto diagonal_prior = create_scale_prior(spt_str, s_shape, s_rate);

    // Create model
    MixedMRFModel model(
        discrete_obs, continuous_obs,
        num_categories, is_ordinal, baseline_cat,
        prior_inclusion_prob, initial_edge_indicators,
        edge_selection,
        std::move(interaction_prior), std::move(threshold_prior),
        std::move(means_prior), std::move(diagonal_prior),
        seed
    );

    // Forward target_accept to the model's MH proposal-SD tuner, as in
    // sample_omrf() above.
    const double mh_target = (sampler_type == "nuts") ? 0.44 : target_acceptance;
    model.set_metropolis_target_accept(mh_target);

    // Determinant-tilt prior on |Kyy|: shifts both NUTS and MH targets by
    // delta * log|Kyy|. delta = 0 is the default (untilted). Consumed by
    // both gradient paths and the continuous-block MH ratios in
    // MixedMRFModel.
    model.set_determinant_tilt_yy(delta);

    // Hierarchical prior specification on the continuous block: attach the
    // per-edge Z-ratio engine so the Gamma_yy between-edge moves target
    // p(K_yy | Gamma_yy) = rho/Z(Gamma_yy). The constants are resolved at R
    // spec-build (zratio_constants); each chain clone deep-copies the engine.
    // Same spec reader as the GGM path (zratio_engine_from_spec), so the
    // continuous block deploys whatever R resolved on either sampler. The rng
    // pointer is rebound per chain clone by MixedMRFModel.
    int zratio_gauge_sweeps = 0;
    if (zratio_spec.isNotNull()) {
        Rcpp::List zs(zratio_spec.get());
        zratio_gauge_sweeps = zratio_gauge_sweeps_from_spec(zs);
        model.set_zratio_engine(zratio_engine_from_spec(zs));
    }

    // Set up missing data imputation
    if(na_impute) {
        arma::imat missing_disc, missing_cont;
        if(missing_index_discrete_nullable.isNotNull()) {
            missing_disc = Rcpp::as<arma::imat>(
                Rcpp::IntegerMatrix(missing_index_discrete_nullable.get()));
        }
        if(missing_index_continuous_nullable.isNotNull()) {
            missing_cont = Rcpp::as<arma::imat>(
                Rcpp::IntegerMatrix(missing_index_continuous_nullable.get()));
        }
        model.set_missing_data(missing_disc, missing_cont);
    }

    // Create edge prior
    EdgePrior edge_prior_enum = edge_prior_from_string(edge_prior);
    auto edge_prior_obj = create_edge_prior(
        edge_prior_enum,
        beta_bernoulli_alpha, beta_bernoulli_beta,
        beta_bernoulli_alpha_between, beta_bernoulli_beta_between,
        dirichlet_alpha, lambda
    );

    // Attach the normalizing-constant correction for the |Kyy| tilt so the
    // hyperparameter updates target the corrected conditionals. The list's
    // is_continuous mask restricts the tilt terms to continuous-continuous
    // pairs; the table is built for the continuous block alone.
    attach_edge_prior_correction(
        edge_prior_obj.get(), edge_prior_correction, "sample_mixed_mrf");

    // Configure sampler
    SamplerConfig config;
    config.sampler_type = sampler_type;
    config.no_iter = no_iter;
    config.no_warmup = no_warmup;
    config.edge_selection = edge_selection;
    config.seed = seed;
    config.na_impute = na_impute;
    config.target_acceptance = target_acceptance;
    config.max_tree_depth = max_tree_depth;
    config.learn_mass_matrix = learn_mass_matrix;
    config.zratio_gauge_sweeps = zratio_gauge_sweeps;

    // Set up progress manager
    ProgressManager pm(no_chains, no_iter, no_warmup, 50, progress_type, true, progress_callback);

    // Run MCMC using unified infrastructure
    std::vector<ChainResult> results = run_mcmc_sampler(
        model, *edge_prior_obj, config, no_chains, no_threads, pm);

    // Convert to R list format
    Rcpp::List output = convert_results_to_list(results);

    pm.finish();

    return output;
}


// =============================================================================
//   GGM prior
// =============================================================================

// -----------------------------------------------------------------------------
// sample_ggm_prior: Sample from the GGM prior (K_yy = -K/2 partial-association
//                   scale; output reported as K) using NUTS.
// -----------------------------------------------------------------------------
// Uses the Cholesky parameterization. By setting n=0 and S=0,
// the likelihood vanishes and the sampler targets the prior:
//   -K_ij/2 | graph ~ Cauchy(0, scale) or Normal(0, scale)       (included edges)
//   K_ij = 0                                                      (excluded edges)
//   K_ii/2 ~ Gamma(gamma_shape, gamma_rate)                       (diagonal)
//
// Note on convention: both `interaction_prior` and `diagonal_prior` are
// applied on the partial-association scale K_yy = -K/2 (consistent with the
// mixed-MRF continuous block), not on the precision entries directly.
// A `Normal(0, scale)` prior therefore constrains K_yy off-diagonals with
// standard deviation `scale`, equivalent to Normal(0, 2*scale) on K_{ij}.
// A `Gamma(shape, rate)` diagonal prior is applied to -K_yy_{ii} = K_{ii}/2,
// so the implied prior on K_{ii} is Gamma(shape, rate/2).
//
// edge_indicators: p x p integer matrix with 1 = edge included, 0 = excluded.
//   Defaults to all-ones (full graph). For edge selection SBC, pass the
//   graph drawn from the edge prior so K is sampled conditional on that graph.
//
// The density the sampler targets in theta is the product of the element-wise
// priors, |K|^delta, and the Jacobian determinant of the map theta -> K of the
// Cholesky parameterization.
//
// Uses the same NUTS infrastructure (windowed warmup, dual-averaging step-size
// adaptation, Welford diagonal mass-matrix adaptation) as sample_ggm and bgm.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "sample_ggm_prior_cpp")]]
Rcpp::List sample_ggm_prior(
    int p,
    int n_samples,
    int n_warmup = 1000,
    double pairwise_scale = 2.5,
    const std::string& interaction_prior_type = "cauchy",
    const std::string& scale_prior_type = "gamma",
    double gamma_shape = 1.0,
    double gamma_rate = 1.0,
    int max_depth = 10,
    int seed = 1,
    bool verbose = true,
    Rcpp::Nullable<Rcpp::IntegerMatrix> edge_indicators_nullable = R_NilValue,
    double delta = 0.0)
{
    // Build edge indicators (default: full graph, no constraints)
    arma::imat edge_indicators;
    if(edge_indicators_nullable.isNotNull()) {
        edge_indicators = Rcpp::as<arma::imat>(
            Rcpp::IntegerMatrix(edge_indicators_nullable.get()));
    } else {
        edge_indicators.ones(p, p);
    }

    auto ip = create_parameter_prior(interaction_prior_type, pairwise_scale);
    auto dp = create_scale_prior(scale_prior_type, gamma_shape, gamma_rate);

    // Create model with n=0, S=0 so likelihood is flat (prior-only).
    // edge_selection=false ensures the graph stays fixed throughout:
    // no update_edge_indicators() calls, required for constraint-projection correctness
    // when the graph is sparse.
    arma::mat suf_stat(p, p, arma::fill::zeros);
    arma::mat inc_prob(p, p, arma::fill::value(0.5));
    GGMModel model(0, suf_stat, inc_prob, edge_indicators,
                   false, std::move(ip), std::move(dp));
    model.set_determinant_tilt(delta);

    // NUTS with the windowed warmup described above this function.
    SamplerConfig config;
    config.sampler_type = "nuts";
    config.no_iter = n_samples;
    config.no_warmup = n_warmup;
    config.edge_selection = false;
    config.seed = seed;
    config.target_acceptance = 0.8;
    config.max_tree_depth = max_depth;
    config.na_impute = false;

    // Edge prior is required by the API but is never consulted because
    // edge_selection=false. Use a cheap Bernoulli placeholder.
    auto edge_prior_obj = create_edge_prior(
        Bernoulli, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0);

    // Progress manager: progress_type 2 = full bar (when verbose), 0 = silent.
    int progress_type = verbose ? 2 : 0;
    ProgressManager pm(1, n_samples, n_warmup, 10, progress_type,
                       verbose, R_NilValue);

    // Run a single chain.
    std::vector<ChainResult> results = run_mcmc_sampler(
        model, *edge_prior_obj, config, /*no_chains=*/1, /*no_threads=*/1, pm);
    pm.finish();

    if(results.empty() || results[0].error) {
        std::string msg = results.empty() ? "empty result" : results[0].error_msg;
        Rcpp::stop("sample_ggm_prior: chain failed (%s)", msg.c_str());
    }

    // Samples are stored as the upper triangle of K (p(p+1)/2 elements per
    // iteration, column-wise iteration index): see GGMModel::extract_upper_triangle.
    // Layout: for i in 0..p-1, for j in i..p-1, entry K(i,j).
    const arma::mat& samples = results[0].samples;  // dim x no_iter

    int n_edges = p * (p - 1) / 2;
    arma::mat K_offdiag_samples(n_samples, n_edges);
    arma::mat K_diag_samples(n_samples, p);

    for(int s = 0; s < n_samples; ++s) {
        const arma::vec& upper = samples.col(s);
        size_t e = 0;
        int off_idx = 0;
        for(int i = 0; i < p; ++i) {
            for(int j = i; j < p; ++j) {
                if(i == j) {
                    K_diag_samples(s, i) = upper(e);
                } else {
                    K_offdiag_samples(s, off_idx++) = upper(e);
                }
                ++e;
            }
        }
    }

    // Build column names
    Rcpp::CharacterVector offdiag_names(n_edges);
    int idx = 0;
    for(int i = 0; i < p - 1; ++i) {
        for(int j = i + 1; j < p; ++j) {
            offdiag_names[idx++] = "K_" + std::to_string(i + 1) + "_" +
                                   std::to_string(j + 1);
        }
    }

    Rcpp::CharacterVector diag_names(p);
    for(int i = 0; i < p; ++i) {
        diag_names[i] = "K_" + std::to_string(i + 1) + "_" +
                        std::to_string(i + 1);
    }

    return Rcpp::List::create(
        Rcpp::Named("K_offdiag") = K_offdiag_samples,
        Rcpp::Named("K_diag") = K_diag_samples,
        Rcpp::Named("offdiag_names") = offdiag_names,
        Rcpp::Named("diag_names") = diag_names,
        Rcpp::Named("edge_indicators") = Rcpp::wrap(edge_indicators)
    );
}
