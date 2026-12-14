#' Root mean squared error
#' @keywords internal
.rmse <- function(obs, pred) sqrt(mean((obs - pred)^2, na.rm = TRUE))

#' Squared correlation
#' @keywords internal
.r2 <- function(obs, pred) stats::cor(obs, pred, use = "complete.obs")^2

#' Check that a suggested package is available
#' @keywords internal
.need <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package '%s' is required for this function.", pkg),
         call. = FALSE)
  }
}
#' Read VCF
#' @param vcffile to the VCF/BCF file
#' @param region region to subset in bcftools-like style: "chr1", "chr1:1-10000000"
#' @param samples samples to subset in bcftools-like style. comma separated list of samples to include (or exclude with "^" prefix). e.g. "id01,id02", "^id01,id02".
#' @param vartype restrict to specific type of variants. supports "snps","indels", "sv", "multisnps","multiallelics"
#' @param format the FORMAT tag to extract. default "GT" is extracted.
#' @param ids character vector. restrict to sites with ID in the given vector. default NULL won't filter any sites.
#' @param qual numeric. restrict to variants with QUAL > qual.
#' @param pass logical. restrict to variants with FILTER = "PASS".
#' @param info logical. drop INFO column in the returned list.
#' @param collapse logical. It acts on the FORMAT. If the FORMAT to extract is "GT", the dim of raw genotypes matrix of diploid is (M, 2 * N), where M is #markers and N is #samples. default TRUE will collapse the genotypes for each sample such that the matrix is (M, N). Set this to FALSE if one wants to maintain the phasing order, e.g. "1|0" is parsed as c(1, 0) with collapse=FALSE. If the FORMAT to extract is not "GT", then with collapse=TRUE it will try to turn a list of the extracted vector into a matrix. However, this raises issues when one variant is mutliallelic resulting in more vaules than others.
#' @param setid logical. reset ID column as CHR_POS_REF_ALT.
#' @param mac integer. restrict to variants with minor allele count higher than the value.
#' @param rmdup logical. remove duplicated sites by keeping the first occurrence of POS. (default: FALSE)
#' @export
readVCF <- function(vcffile,
                    ids = NULL,
                    samples = "-",
                    region = "",
                    vartype = "all",
                    format = "GT",
                    qual = 0,
                    pass = FALSE,
                    info = TRUE,
                    collapse = TRUE,
                    setid = FALSE,
                    mac = 0,
                    rmdup = FALSE
                    ){
  snp_all <- vcfppR::vcftable(vcffile = vcffile,
                              ids = ids,
                              samples = samples,
                              region = region,
                              vartype = vartype,
                              format = format,
                              qual = qual,
                              pass = pass,
                              info = info,
                              collapse = collapse,
                              setid = setid,
                              mac = mac,
                              rmdup = rmdup)
}
