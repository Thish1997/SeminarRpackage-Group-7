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

#call the export function
exportDEGs(DEGs, "DEGs.xlsx")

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

#call the dotplot function for GO
print(plotDotplot(go))

#call the dotplot function for KEGG
print(plotDotplot(kegg))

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

#call the cnetplot function for GO
print(plotCnetplot(go))

#call the cnetplot function for KEGG
print(plotCnetplot(kegg))

#' plotTreeplot
#'
#' @description
#' Creates a treeplot of GO or KEGG results.
#'
#' @param enrichmentResults Enrichment results.
#' @param showCategory Number of terms to show (default is 10).
#'
#' @return A treeplot.
#'
#' @export

#create a treeplot function
plotTreeplot <- function(enrichmentResults, showCategory = 10) {

  #calculate term similarity
  sim <- enrichplot::pairwise_termsim(enrichmentResults)

  #create the plot
  plot <- enrichplot::treeplot(
    sim,
    showCategory = showCategory
  )

  #return the plot
  return(plot)
}

#call the treeplot function for GO
print(plotTreeplot(go))

#call the treeplot function for KEGG
print(plotTreeplot(kegg))
