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
