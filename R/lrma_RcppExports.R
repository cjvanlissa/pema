# Generated wrapper names are package-specific because pema and lrma each
# register their own native routines.
lrma_path_cpp <- function(X, y, vi, lambda, beta_start, tau2_start,
                          intercept = TRUE, maxit = 200L, tol = 1e-7,
                          cd_maxit = 10000L, cd_tol = 1e-8,
                          tau2_upper = 100.0, tau_grid = 128L) {
  .Call(`_pema_lrma_path_cpp`, X, y, vi, lambda, beta_start, tau2_start,
        intercept, maxit, tol, cd_maxit, cd_tol, tau2_upper, tau_grid)
}

#' Data-derived Lambda Sequence
#'
#' Generate a lambda sequence for LASSO meta-regression.
#' @param x Moderator matrix.
#' @param y Vector of observed effect sizes.
#' @param vi Vector of sampling variances.
#' @param standardize Whether to standardize moderators.
#' @param intercept Whether to include an unpenalized intercept.
#' @param lambda_min_ratio Minimum penalty relative to lambda.max.
#' @param lambda_max_ratio Multiplier for the maximum penalty.
#' @param nlambda Number of lambda values to return.
#' @param tau2 Optional fixed between-study variance.
#' @return Numeric vector of lambda values.
#' @export
lambda_range <- function(x, y, vi, standardize = TRUE, intercept = TRUE,
                         lambda_min_ratio = NULL, lambda_max_ratio = 1.1,
                         nlambda = 100L, tau2 = NULL) {
  .Call(`_pema_lambda_range`, x, y, vi, standardize, intercept,
        lambda_min_ratio, lambda_max_ratio, nlambda, tau2)
}
