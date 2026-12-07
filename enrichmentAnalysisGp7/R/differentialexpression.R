#' differentialExpression
#'
#' @description
#' Performs differential expression analysis using edgeR
#' with TMM normalization and a quasi-likelihood F-test.
#' Accounts for individual differences in partially paired samples.
#'
#' @param countTable Filtered RNA-seq count matrix or data frame.
#' @param sampleTable Data frame containing individual and disease columns.
#' Disease labels must be normal and carcinoma.
#' Sample identifiers must match the count table columns in order.
#'
#' @return
#' Data frame containing logFC, logCPM, F, PValue and FDR.
#'
#' @export
differentialExpression <- function(countTable, sampleTable) {

  #check that sample identifiers match
  if (!identical(colnames(countTable), rownames(sampleTable))) {
    stop("Sample identifiers do not match.")
  }

  #check required sample information
  if (!all(c("individual", "disease") %in% colnames(sampleTable))) {
    stop("Sample table must contain individual and disease columns.")
  }

  #convert disease and individual into factors
  sampleTable$disease <- factor(
    sampleTable$disease,
    levels = c("normal", "carcinoma")
  )

  sampleTable$individual <- factor(sampleTable$individual)

  #create DGEList object
  dge <- edgeR::DGEList(
    counts = countTable,
    samples = sampleTable,
    group = sampleTable$disease
  )

  #perform TMM normalization
  dge <- edgeR::calcNormFactors(dge, method = "TMM")

  #create design matrix
  design <- stats::model.matrix(~ individual + disease,
                                data = dge$samples)

  #check whether the design matrix is full rank
  if (qr(design)$rank != ncol(design)) {
    stop("Design matrix is not full rank.")
  }

  #estimate dispersion
  dge <- edgeR::estimateDisp(dge, design, robust = TRUE)

  #fit the generalized linear model
  fit <- edgeR::glmQLFit(dge, design, robust = TRUE)

  #perform quasi-likelihood F-test
  qlf <- edgeR::glmQLFTest(fit, coef = "diseasecarcinoma")

  #extract differential expression results
  topRes <- edgeR::topTags(qlf, n = Inf)

  #return the results table
  return(topRes$table)
}


#' filterDEGs
#'
#' @description
#' Filters differentially expressed genes based on FDR
#' and absolute log2 fold change.
#'
#' @param results Data frame containing differential expression results.
#' @param fdr FDR threshold. Default is 0.05.
#' @param logFCcutoff Absolute log2 fold change threshold. Default is 1.
#'
#' @return
#' Data frame containing significant differentially expressed genes.
#'
#' @export
filterDEGs <- function(results, fdr = 0.05, logFCcutoff = 1) {

  #validate thresholds
  if (fdr < 0 | fdr > 1) {
    stop("FDR must be between 0 and 1.")
  }

  if (logFCcutoff < 0) {
    stop("Log2 fold change cutoff must be non-negative.")
  }

  #filter significant genes
  DEGs <- subset(results, FDR < fdr & abs(logFC) > logFCcutoff)

  #return significant genes
  return(DEGs)
}

