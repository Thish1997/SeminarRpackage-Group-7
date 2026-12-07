#create a function to export DEGs to Excel
exportDEGs <- function(DEGs, file) {

  #export differentially expressed genes to Excel
  openxlsx::write.xlsx(DEGs, file, rowNames = TRUE)

}
