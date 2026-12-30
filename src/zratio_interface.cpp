// -----------------------------------------------------------------------------
// zratio_interface.cpp
//
// R-facing entry for the hierarchical-spec per-edge Z-ratio engine that the fit
// itself calls. The test_zratio_* entries in test_functions.cpp drive the
// engine in isolation for tests.
// -----------------------------------------------------------------------------

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

#include "models/ggm/zratio_engine.h"

// -----------------------------------------------------------------------------
// zratio_block_oracle_moments:
//   Weighted block moments (S1, S2) from the block-Gibbs oracle on a mediating
//   component without a host graph. R/zratio_surfaces.R calls it at fit setup
//   to generate the anchors for the absolute-moment surfaces, on every
//   hierarchical fit whose precision shape is in the validated range. For a CN
//   cluster every node is a common neighbour, so si = sj = all block rows. For
//   a bipartite bridge structure si = side-A rows and sj = side-B rows (both
//   0-based into `a_blk`). Reuses the Schur+rank-2-SMW kernel, so the anchors
//   are drawn from the same law the sampler uses. q_mean and q_var are NA at
//   Gamma shape 1; see ZRatioEngine::shape_averages. addc/tg/ihat/ghat/wt/psi0 are
//   unused by the moment recipe (it reads only delta, eta, sigma = 1), but the
//   engine constructor requires them, so pass the fit-time constants for the
//   cell.
// -----------------------------------------------------------------------------

// [[Rcpp::export(name = "zratio_block_oracle_moments")]]
Rcpp::List zratio_block_oracle_moments(
    arma::imat a_blk,
    arma::uvec si,
    arma::uvec sj,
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
    double s1 = NA_REAL, s2 = NA_REAL;
    arma::vec av(4, arma::fill::value(NA_REAL));
    bool ok;
    if (std::abs(alpha - 1.0) > 1e-12) {
        ok = engine.shape_averages(a_blk, si, sj, av);
        s1 = av[0];
        s2 = av[1];
    } else {
        ok = engine.block_oracle_moments(a_blk, si, sj, s1, s2);
    }
    return Rcpp::List::create(
        Rcpp::_["ok"] = ok,
        Rcpp::_["S1"] = s1,
        Rcpp::_["S2"] = s2,
        Rcpp::_["q_mean"] = av[2],
        Rcpp::_["q_var"] = av[3],
        Rcpp::_["im_proposed"] = engine.im_proposed(),
        Rcpp::_["im_accepted"] = engine.im_accepted(),
        Rcpp::_["n_slice_cap"] = engine.n_slice_cap()
    );
}
