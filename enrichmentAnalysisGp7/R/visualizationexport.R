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
