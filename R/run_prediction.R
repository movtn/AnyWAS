#' Run molecular phenotype prediction
#'
#' @param df molacule -> SNP mapping.
#' @param expMat molecular phenotype matrix.
#' @param covMat Covariate matrix.
#' @param snpVCF `vcfppR`-style object with `id`, `samples`, `gt`.
#' @param out Output file for predictions.
#' @param models Candidate models.
#' @param ncores Number of workers; default = 1.
#' @param seed random seed; default = 123.
#' @param ... Further arguments forwarded to [.process_core()].
#' @return Invisibly, the list of per-molacule results.
#' @export
run_prediction <- function(df, expMat, covMat, snpVCF,
                                out = "out.pred.txt",
                                models = c("lasso", "ridge", "enet",
                                           "blup", "bvsr", "pcr", "top1"),
                                ncores = 1L,
                                seed = 123,
                                ...) {
  stopifnot("df is not a data frame!" = is.data.frame(df) )
  stopifnot("expMat or covMat is not a matrix!" = all(is.matrix(covMat), is.matrix(expMat)) )
  stopifnot("snpVCF is not a vcftable (vcfppR)!" = class(snpVCF) == "vcftable" )
  stopifnot("samples not identical!" =
              identical(rownames(expMat), rownames(covMat)) ||
              identical(rownames(expMat), snpVCF$samples) )

  message(paste('Detected cores:', parallel::detectCores(logical = TRUE),
        'Using:', ncores, 'cores.'))
  molNames <- unique(df$molName)

  res_list <- parallel::mclapply(
    molNames, .process_core,
    df = df, snpVCF = snpVCF, expMat = expMat, covMat = covMat,
    models = models, seed = seed, ...,
    mc.cores = ncores, mc.preschedule = FALSE, mc.set.seed = TRUE
  )

  first_write <- !file.exists(out)
  for (i in seq_along(res_list)) {
    r <- res_list[[i]]
    if (r$failed==T) {
      next
    }
    utils::write.table(r$pred, out, sep = "\t",
                       row.names = FALSE, quote = FALSE,
                       col.names = first_write, append = !first_write)
    first_write <- FALSE
  }
  invisible(res_list)
}
