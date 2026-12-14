#' K-fold cross-validation comparison of prediction models
#'
#' @param X_full Full design matrix (covariates + SNPs).
#' @param X_high High-dimensional SNP matrix.
#' @param C_cov Covariate matrix.
#' @param y Phenotype vector.
#' @param K Number of folds.
#' @param models Character vector; subset of
#'   `c("lasso","ridge","blup","pcr","top1","bvsr","enet")`.
#' @return Data frame of RMSE / R2 sorted by RMSE.
#' @keywords internal
.cv_compare <- function(X_full, X_high, C_cov, y, K = 5,
                       models = c("lasso", "ridge", "blup",
                                  "pcr", "top1", "bvsr", "enet"),
                       seed) {
  n_cov  <- ncol(C_cov)
  n_high <- ncol(X_high)
  set.seed(seed)
  folds <- caret::createFolds(y, k = K, returnTrain = TRUE)

  preds <- stats::setNames(vector("list", length(models)), models)
  for (m in models) preds[[m]] <- rep(NA_real_, length(y))

  for (i in seq_len(K)) {
    tr <- folds[[i]]
    te <- setdiff(seq_along(y), tr)
    pf <- c(rep(0, n_cov), rep(1, n_high))

    if ("top1" %in% models)
      preds$top1[te] <- .fit.top1(X_high, C_cov, y, tr, te)
    if ("lasso" %in% models)
      preds$lasso[te] <- .fit.lasso(X_full, y, tr, te, pf, seed=seed)
    if ("ridge" %in% models)
      preds$ridge[te] <- .fit.ridge(X_full, y, tr, te, pf, seed=seed)
    if ("enet" %in% models)
      preds$enet[te] <- .fit.enet(X_full, y, tr, te, pf, seed=seed)
    if ("blup" %in% models)
      preds$blup[te] <- .fit.blup(X_high, C_cov, y, tr, te)
    if ("pcr" %in% models)
      preds$pcr[te] <- .fit.pca(X_high, C_cov, y, tr, te)
    if ("bvsr" %in% models)
      preds$bvsr[te] <- .fit.bvsr(X_high, C_cov, y, tr, te, seed=seed)
  }

  ok <- vapply(preds, function(p) all(!is.na(p)), logical(1))
  if (any(!ok)) {
    warning("Models with NA predictions removed: ",
            paste(names(preds)[!ok], collapse = ", "), call. = FALSE)
  }
  preds_ok <- preds[ok]
  if (length(preds_ok) == 0) {
    return(data.frame(Method = character(0),
                      RMSE = numeric(0),
                      R2   = numeric(0)))
  }
  res <- data.frame(
    Method = names(preds_ok),
    RMSE   = vapply(preds_ok, function(p) .rmse(y, p), numeric(1)),
    R2     = vapply(preds_ok, function(p) .r2(y, p), numeric(1)),
    row.names = NULL
  )
  res[order(res$RMSE), , drop = FALSE]
}
