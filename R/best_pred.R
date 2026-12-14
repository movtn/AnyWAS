#' Select the best model by CV and refit on full data
#' @param X_full Full design matrix (covariates + SNPs).
#' @param X_high High-dimensional SNP matrix.
#' @param C_cov Covariate matrix.
#' @param y Phenotype vector.
#' @param models Candidate models.
#' @return List with elements `model` (name) and `y_pred` (numeric vector).
#' @keywords internal
.best.pred <- function(X_full, X_high, C_cov, y,
                      models = c("lasso", "ridge", "blup",
                                 "pcr", "top1", "bvsr", "enet"),
                      seed) {
  n_cov  <- ncol(C_cov)
  n_high <- ncol(X_high)
  cv_res <- .cv_compare(X_full, X_high, C_cov, y, models = models, seed = seed)
  if (nrow(cv_res) == 0) stop("All models failed during CV.")
  best <- cv_res$Method[1]

  pf <- c(rep(0, n_cov), rep(1, n_high))
  tr <- seq_along(y)
  te <- tr

  y_pred <- switch(best,
                   lasso = .fit.lasso(X_full, y, tr, te, pf, seed=seed),
                   ridge = .fit.ridge(X_full, y, tr, te, pf, seed=seed),
                   enet  = .fit.enet(X_full, y, tr, te, pf, seed=seed),
                   blup  = .fit.blup(X_high, C_cov, y, tr, te),
                   bvsr  = .fit.bvsr(X_high, C_cov, y, tr, te, seed=seed),
                   top1  = .fit.top1(X_high, C_cov, y, tr, te),
                   pcr   = .fit.pca(X_high, C_cov, y, tr, te),
                   stop("Unknown model: ", best)
  )
  list(model = best, y_pred = y_pred)
}
