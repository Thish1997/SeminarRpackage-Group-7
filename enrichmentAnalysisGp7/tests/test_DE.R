library(enrichmentAnalysisGp7)
library(testthat)

# Test 1
# Test the datasets import

test_counts <- data.frame(
  Gene = c("Gene1", "Gene2", "Gene3"),
  Sample1 = c(10, 20, 30),
  Sample2 = c(15, 25, 35)
)

temp_file <- tempfile(fileext = ".tsv")

write.table(
  test_counts,
  file = temp_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

count_table <- imp_counts(temp_file)

stopifnot(nrow(count_table) == 3)
stopifnot(ncol(count_table) == 2)

print("import function test passed")


# Test 2
# Test filetring on low counts function

countTbl <- imp_counts(system.file("extdata", "counts.txt",
                                   package = "enrichmentAnalysisGp7"))

filtTable <- filt_count(countTbl)

stopifnot(nrow(countTbl[meanLog2CPM < 1, ]) == 0)

print("Filtering low counts function passed")


#Test 3
#test differentialExpression function
countTable <- imp_counts(system.file("extdata", "counts.txt",
                                     package = "enrichmentAnalysisGp7"))

sampleTable <- imp_sample(system.file("extdata", "samples.txt",
                                      package = "enrichmentAnalysisGp7"))
countTable <- filt_count(countTable)

results <- differentialExpression(countTable, sampleTable)

stopifnot(nrow(results) == nrow(countTable))
stopifnot(ncol(results) == 5)

print("Differential expression test passed")

#Test 4
#test filterDEGs function
test_results <- data.frame(
  logFC = c(2, 0.5, 3),
  FDR = c(0.01, 0.01, 0.10)
)

DEGs <- filterDEGs(test_results)

stopifnot(nrow(DEGs) == 1)
stopifnot(DEGs$logFC == 2)

print("DEG filtering test passed")

#Test 5
#Excel export
test_file <- tempfile(fileext = ".xlsx")

exportDEGs(DEGs, test_file)

stopifnot(file.exists(test_file))

unlink(test_file)

print("Excel export test passed")


# Test 6
# Test the over representation analysis

# preparing the DEGS (d)
d <- filterDEGs(results)
oraResults <- ora(d)
go <- oraResults[[2]]

stopifnot(class(go) == "enrichResult")

print("ORA function test passed")

#prepare enrichment results
DEGs <- filterDEGs(results)
ora_results <- ora(DEGs)
go <- ora_results[[2]]

#Test 7
#Dotplot
dot <- plotDotplot(go)
stopifnot(inherits(dot, "ggplot"))

print("Dotplot test passed")

#Test 8
#Cnetplot
cnet <- plotCnetplot(go)
stopifnot(inherits(cnet, "ggplot"))

print("Cnetplot test passed")

#Test 9
#Barplot
bar <- plotBarplot(go)
stopifnot(inherits(bar, "ggplot"))

print("Barplot test passed")



# Test 10
# Testing the final call function
c <- system.file("extdata", "counts.txt", package = "enrichmentAnalysisGp7")
s <- system.file("extdata", "samples.txt", package = "enrichmentAnalysisGp7")
all <- fullAnalysis(c, s)

countTable <- imp_counts(system.file("extdata", "counts.txt",
                                     package = "enrichmentAnalysisGp7"))
countTable <- filt_count(countTable)

object <- all[[1]]

stopifnot(nrow(object) == nrow(countTable))
stopifnot(object[2,3] == countTable[2,3])

print("Call function test passed")
