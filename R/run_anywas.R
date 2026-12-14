#' Run AnyWAS against a phenotype
#'
#' @param df predict expression.
#' @param covMat Covariate matrix.
#' @param phenoMat Phenotype matrix.
#' @param verbose Print progress every 1000s.
#' @return the results data frame.
#' @export
run_anywas <- function(df, covMat, phenoMat, verbose = TRUE) {
  stopifnot("samples not identical!" =
              identical(rownames(df), rownames(covMat)) ||
              identical(rownames(df), rownames(phenoMat)) )

  lmdf <- cbind(phenoMat, covMat); colnames(lmdf) <- c("pheno", colnames(covMat))
  form    <- stats::as.formula(paste("pheno", "~", paste(colnames(covMat), collapse = " + ")))
  y_resid <- stats::resid(stats::lm(form, data = lmdf))

  resdflist <- vector("list", ncol(df))
  for (i in seq_len(ncol(df))) {
    smr <- summary(stats::lm(y_resid ~ df[, i]))
    resdf <- data.frame(smr[["coefficients"]][2, , drop = FALSE])
    resdf$molName <- colnames(df)[i]
    resdflist[[i]] <- resdf
    if (verbose && i %% 1000L == 0L)
      message("Processed ", i, " / ", ncol(df), " peaks")
  }
  res <- do.call(rbind, resdflist)
  colnames(res) <- c("beta", "beta.sd", "tval", "p.anywas", "molName")
  return(res)
}
