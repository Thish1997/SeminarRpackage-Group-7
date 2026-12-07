#load the  package
library(openxlsx)

#export differential expressed genes to Excel
write.xlsx(DEGs, "DEGs.xlsx", rowNames = TRUE)

#import excel to check the content and dimentions
exportedDEGs <- openxlsx::read.xlsx("DEGs.xlsx")

dim(exportedDEGs)
head(exportedDEGs)
