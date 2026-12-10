#' imp_counts
#'
#' @description
#' Imports the counts dataset chosen by the user.
#'
#' @param data_counts dataset from the user, must use the full path to the file
#'
#' @return dataframe with the counts table
#'
#' @export
#'

# Create folder for datasets
imp_counts <- function(data_counts) {

  #Import processed data
  countTable <- read.table(data_counts,
                           header=TRUE, as.is=TRUE, row.names=1, sep="\t")

  # return the counts table
  return(countTable)
}


#' imp_sample
#'
#' @description
#' Imports the sample dataset chosen by the user.
#'
#' @param data_sample dataset from the user, must use the full path to the file
#'
#' @return dataframe with the sample table
#'
#' @export
#'

imp_sample <- function(data_sample){

  # import the dataset
  sampleTable <- read.table(data_sample,
                            header=TRUE, as.is=TRUE,
                            row.names=1, sep="\t")

  # return the sample table
  return(sampleTable)
}


#' filt_count
#'
#' @description Calculates the row means for each rows in the countTable
#' and filters the countTable by removing every row that has a sum
#' below 1. Returns the filtered table. Uses the package EdgeR.
#'
#' @param countTable table produced in the function above, from the user's dataset
#'
#' @return dataframe with the filtered counts
#'
#' @export
#'

filt_count <- function(countTable) {

  #Filter low counts
  meanLog2CPM <- rowMeans(log2(edgeR::cpm(countTable) + 1))
  sum(meanLog2CPM <= 1)

  countTable <- countTable[meanLog2CPM > 1, ]

  # return the filtered countTable
  return(countTable)
}

#countTable <- filt_count(countTable)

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
#'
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
  DEGs <- subset(results, results$FDR < fdr & abs(results$logFC) > logFCcutoff)

  #return significant genes
  return(DEGs)
}

#' ora
#'
#' @description
#' Performs two over-representation analysis, with erichKEGG and enrichGO.
#' The genes' symbols are converted to EntrezID symbols prior to the analysis.
#' The pAdjustMethod and pvalueCutoff, among other parameters, are left to the
#' default ones, set to Benjamini-Hochberg and 0.05 respectively. Uses teh packages
#' org.Hs.eg.db and clusterProfiler.
#'
#' @param DEGs data-frame containing the significant genes to analyse.
#'
#' @return
#' Two S4 object of class enrichResult, containing the metadata of the
#' over-representation analysis.
#'
#' @export

ora <- function(DEGs) {


  # sets the key
  genes <- rownames(DEGs)

  library(org.Hs.eg.db)
  # convert the genes symbol to Entrez
  entrez_genes <- clusterProfiler::bitr(geneID= genes, fromType = "SYMBOL",
                       toType = "ENTREZID", OrgDb = "org.Hs.eg.db", drop = TRUE)
  # Perform first over-represetnation analysis with enrichKEGG
  kegg <- clusterProfiler::enrichKEGG(entrez_genes$ENTREZID, organism = "human",
                     keyType = "kegg")

  # Perform second over-representation analysis, with enrichGO
  go <- clusterProfiler::enrichGO(entrez_genes$ENTREZID, OrgDb = "org.Hs.eg.db",
                 keyType = "ENTREZID", ont = "ALL")

  # return both of the ORA
  return(list(kegg, go))
}


#' exportDEGs
#'
#' @description
#' Saves the differentially expressed genes to an Excel file.
#'
#' @param DEGs Data frame containing significant DEGs.
#' @param file Name and path of the Excel file to save.
#'
#' @return
#' An Excel workbook object. The results are saved to the specified file.
#'
#' @export

#create a function to export DEGs to Excel
exportDEGs <- function(DEGs, file) {

  #export differentially expressed genes to Excel
  openxlsx::write.xlsx(DEGs, file, rowNames = TRUE)

}


#' plotDotplot
#'
#' @description
#' Creates a dotplot of GO or KEGG results.
#'
#' @param enrichmentResults Enrichment results.
#' @param showCategory Number of terms to show (default is 10).
#'
#' @return A dotplot.
#'
#' @export

#create a dotplot function
plotDotplot <- function(enrichmentResults, showCategory = 10) {

  #create the plot
  plot <- enrichplot::dotplot(
    enrichmentResults,
    x = "GeneRatio",
    showCategory = showCategory
  )

  #return the plot
  return(plot)
}


#' plotCnetplot
#'
#' @description
#' Creates a cnetplot of GO or KEGG results.
#'
#' @param enrichmentResults Enrichment results.
#' @param showCategory Number of terms to show (default is 5).
#'
#' @return A cnetplot.
#'
#' @export

#create a cnetplot function
plotCnetplot <- function(enrichmentResults, showCategory = 5) {

  #create the plot
  plot <- enrichplot::cnetplot(
    enrichmentResults,
    showCategory = showCategory
  )

  #return the plot
  return(plot)
}

#' plotBarplot
#'
#' @description
#' Creates a barplot of GO or KEGG results.
#'
#' @param enrichmentResults Enrichment results.
#' @param showCategory Number of terms to show (default is 10).
#'
#' @return A barplot.
#'
#' @export

#create a barplot function
plotBarplot <- function(enrichmentResults, showCategory = 10) {

  #create the plot
  plot <- graphics::barplot(
    enrichmentResults,
    showCategory = showCategory
  )

  #return the plot
  return(plot)
}

#' fullAnalysis
#'
#' @description
#' Calls on all the function, to perform the full analysis of the datasets given
#' by the user as parameters. Prints the dot, Cnet, and bar plots.
#' Returns all the objects created as a list, so the user is able to access each
#' part individually if needed.
#'
#' @param count_dataset the full path to the count dataset chosen by the user
#' @param sample_dataset the full path to the sample dataset chosen by the user
#'
#' @return countTable, sampleTable, results, DEGs, kegg, go,
#' dot_go, dot_kegg, Cnet_go, Cnet_kegg, bar_go, bar_kegg in order
#'
#' @export

fullAnalysis <- function(count_dataset, sample_dataset){

  # imports the dataset and filter on low counts
  countTable <- imp_counts(count_dataset)
  sampleTable <- imp_sample(sample_dataset)
  countTable <- filt_count(countTable)

  # Perform differential expression and filter results
  results <- differentialExpression(countTable, sampleTable)
  DEGs <- filterDEGs(results)

  # Perform the two over-representation analysis
  ora_results <- ora(DEGs)
  kegg <- ora_results[[1]]
  go <- ora_results[[2]]

  # Export the differentially expressed genes
  exportDEGs(DEGs, "DEGs.xlsx")

  # create and print dot plots for GO and KEGG ORA
  dot_go <- plotDotplot(go)
  print(dot_go)
  dot_kegg <- plotDotplot(kegg)
  print(dot_kegg)

  # Creates and print Cnet plots for GO and KEGG ORA
  Cnet_go <- plotCnetplot(go)
  print(Cnet_go)
  Cnet_kegg <- plotCnetplot(kegg)
  print(Cnet_kegg)

  # Create and print bar plots for GO and KEGG ORA
  bar_go <- plotBarplot(go)
  print(bar_go)
  bar_kegg <- plotBarplot(kegg)
  print(bar_kegg)

  # return list with all the objects created that the user can access
  return(list(countTable, sampleTable, results, DEGs, kegg, go,
              dot_go, dot_kegg, Cnet_go, Cnet_kegg, bar_go, bar_kegg))
}




# Install devtools if not already installed
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}

# Load devtools
library(devtools)

# Install the package from GitHub
install_github("Thish1997/SeminarRpackage-Group-7")

library(enrichmentAnalysisGp7)
