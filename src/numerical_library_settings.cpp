#include "math/explog_macros.h"
#include "Rcpp.h"

#ifndef _WIN32
#include <dlfcn.h>
#endif

// [[Rcpp::export]]
Rcpp::String get_explog_switch() {
#if USE_CUSTOM_LOG
      return "custom";
  #else
      return "standard";
  #endif
}

// [[Rcpp::export]]
Rcpp::NumericVector rcpp_ieee754_exp(Rcpp::NumericVector x) {
  Rcpp::NumericVector y(x.size());
  for (int i = 0; i < x.size(); i++) {
    y[i] = MY_EXP(x[i]);
  }
  return y;
}

// [[Rcpp::export]]
Rcpp::NumericVector rcpp_ieee754_log(Rcpp::NumericVector x) {
  Rcpp::NumericVector y(x.size());
  for (int i = 0; i < x.size(); i++) {
    y[i] = MY_LOG(x[i]);
  }
  return y;
}

// Sets the thread count of OpenBLAS and returns the previous count. On
// Windows, and where R uses another BLAS, it changes nothing and returns NA.
// A count below 1, NA included, is ignored, so the returned value can be
// passed back to restore the previous count.
//
// The samplers invert matrices and solve triangular systems whose size is at
// most the number of variables. A multi-threaded OpenBLAS runs those LAPACK
// routines (dpotri, dtrtrs) on its thread pool even for small matrices, and
// its idle threads busy-wait, so they compete with parallel chains and forked
// workers for the cores. The R functions that run a sampler or simulate
// continuous variables set the count to one while they run.
// [[Rcpp::export]]
int set_openblas_threads(int num_threads) {
#ifndef _WIN32
  auto get_threads = reinterpret_cast<int (*)()>(
    dlsym(RTLD_DEFAULT, "openblas_get_num_threads"));
  auto set_threads = reinterpret_cast<void (*)(int)>(
    dlsym(RTLD_DEFAULT, "openblas_set_num_threads"));
  if (get_threads != nullptr && set_threads != nullptr) {
    const int previous = get_threads();
    if (num_threads >= 1) set_threads(num_threads);
    return previous;
  }
#endif
  return NA_INTEGER;
}
