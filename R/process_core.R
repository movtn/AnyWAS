#' Fit and predict a single molecular
#' @return A list with `molName`, `failed` flag and (if not failed)
#'   a one-row data frame `pred` (wide format).
#' @keywords internal
.process_core <- function(molName, df, snpVCF, expMat, covMat,
                         models = c("lasso", "ridge", "enet",
                                    "blup", "bvsr", "pcr", "top1"),
                         seed) {
  tryCatch({
    keep_idx <- which(snpVCF$id %in% df[df[['molName']] == molName, ][['snp']])

    gt <- snpVCF[["gt"]][keep_idx, , drop = FALSE]
    X_high <- t(gt)
    rownames(X_high) <- snpVCF$samples
    colnames(X_high) <- snpVCF$id[keep_idx]

    y_mat <- expMat[ , molName, drop = FALSE]
    y <- as.numeric(y_mat)

    best <- .best.pred(cbind(covMat, X_high),
                      X_high,
                      covMat,
                      y, models = models, seed = seed)

    dftmp <- data.frame(as.numeric(best[[2]]))
    colnames(dftmp) <- paste0(molName, "_", best[[1]])
    dftmp <- data.frame(t(dftmp))
    colnames(dftmp) <- snpVCF$samples
    dftmp$id <- rownames(dftmp)
    dftmp <- dftmp[, c("id", snpVCF$samples), drop = FALSE]

    list(molName = molName, failed = F, pred = dftmp)
  }, error = function(e) {
    list(molName = molName, failed = TRUE, pred = NULL)
    print(e)} )
}
