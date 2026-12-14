#' Lasso regression (glmnet, alpha = 1)
#' @keywords internal
.fit.lasso <- function(X, Y, tr = NA, te = NA, pf = NA, nfolds = 5, seed) {
  tryCatch({
    set.seed(seed)
    cv <- glmnet::cv.glmnet(X[tr, , drop = FALSE], Y[tr], alpha = 1,
                            penalty.factor = pf, nfolds = nfolds)
    as.numeric(stats::predict(cv, newx = X[te, , drop = FALSE],
                              s = "lambda.min"))
  }, error = function(e) rep(NA_real_, length(te)))
}

#' Ridge regression (glmnet, alpha = 0)
#' @keywords internal
.fit.ridge <- function(X, Y, tr, te, pf, nfolds = 5, seed) {
  tryCatch({
    set.seed(seed)
    cv <- glmnet::cv.glmnet(X[tr, , drop = FALSE], Y[tr], alpha = 0,
                            penalty.factor = pf, nfolds = nfolds)
    as.numeric(stats::predict(cv, newx = X[te, , drop = FALSE],
                              s = "lambda.min"))
  }, error = function(e) rep(NA_real_, length(te)))
}

#' Elastic net (glmnet, alpha = 0.5)
#' @keywords internal
.fit.enet <- function(X, Y, tr, te, pf, nfolds = 5, seed) {
  tryCatch({
    set.seed(seed)
    cv <- glmnet::cv.glmnet(X[tr, , drop = FALSE], Y[tr], alpha = 0.5,
                            penalty.factor = pf, nfolds = nfolds)
    as.numeric(stats::predict(cv, newx = X[te, , drop = FALSE],
                              s = "lambda.min"))
  }, error = function(e) rep(NA_real_, length(te)))
}

#' Bayesian variable selection regression
#'
#' @param X High-dimensional genotype matrix (samples x SNPs).
#' @param C Covariate matrix (samples x covariates).
#' @param Y Phenotype vector.
#' @param tr Integer vector of training indices.
#' @param te Integer vector of test indices.
#' @param logodds Prior log-odds for inclusion.
#' @return Numeric vector of predictions for `te`; `NA` on failure.
#' @keywords internal
.fit.bvsr <- function(X, C, Y, tr=NA, te=NA,
                     logodds = log(0.001 / (1 - 0.001)), seed) {
  .need("varbvs")
  tryCatch({
    set.seed(seed)
    bvsr <- varbvs::varbvs(
      X = X[tr, , drop = FALSE],
      Z = C[tr, , drop = FALSE],
      y = Y[tr],
      family = "gaussian",
      verbose = FALSE,
      logodds = rep(logodds, ncol(X))
    )
    as.numeric(stats::predict(bvsr,
                              X = X[te, , drop = FALSE],
                              Z = C[te, , drop = FALSE]))
  }, error = function(e) rep(NA_real_, length(te)))
}

#' Genomic BLUP (rrBLUP)
#' @keywords internal
.fit.blup <- function(X, C, Y, tr, te) {
  tryCatch({
    fit <- rrBLUP::mixed.solve(
      y = Y[tr],
      Z = X[tr, , drop = FALSE],
      X = cbind(1, C[tr, , drop = FALSE])
    )
    as.numeric(
      cbind(1, C[te, , drop = FALSE]) %*% fit$beta +
        X[te, , drop = FALSE] %*% fit$u
    )
  }, error = function(e) rep(NA_real_, length(te)))
}

#' Single top SNP after covariate adjustment
#' @keywords internal
.fit.top1 <- function(X, C, y, tr, te) {
  tryCatch({
    df_tr    <- data.frame(y = y[tr], C[tr, , drop = FALSE])
    resid_y  <- stats::residuals(stats::lm(y ~ ., data = df_tr))
    best_var <- which.max(abs(stats::cor(resid_y, X[tr, , drop = FALSE])))
    fit <- stats::lm(y ~ .,
                     data = data.frame(y    = y[tr],
                                       C[tr, , drop = FALSE],
                                       top1 = X[tr, best_var]))
    newd <- data.frame(C[te, , drop = FALSE], top1 = X[te, best_var])
    as.numeric(stats::predict(fit, newdata = newd))
  }, error = function(e) rep(NA_real_, length(te)))
}

#' Principal component regression (1 PC)
#' @keywords internal
.fit.pca <- function(X, C, y, tr, te, n_pc = 1) {
  tryCatch({
    pca <- stats::prcomp(X[tr, , drop = FALSE],
                         center = TRUE, scale. = TRUE)
    pc_tr <- pca$x[, seq_len(n_pc), drop = FALSE]
    pc_te <- stats::predict(pca, newdata = X[te, , drop = FALSE])[
      , seq_len(n_pc), drop = FALSE]

    fit <- stats::lm(y ~ .,
                     data = data.frame(y = y[tr],
                                       C[tr, , drop = FALSE],
                                       pc_tr))
    newd <- data.frame(C[te, , drop = FALSE], pc_te)
    as.numeric(stats::predict(fit, newdata = newd))
  }, error = function(e) rep(NA_real_, length(te)))
}
