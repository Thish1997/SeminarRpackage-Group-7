library(enrichmentAnalysisGp7)

#Test 1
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

#Test 2
#test filterDEGs function
test_results <- data.frame(
  logFC = c(2, 0.5, 3),
  FDR = c(0.01, 0.01, 0.10)
)

DEGs <- filterDEGs(test_results)

stopifnot(nrow(DEGs) == 1)
stopifnot(DEGs$logFC == 2)

print("DEG filtering test passed")

#Test 3
#Excel export
test_file <- tempfile(fileext = ".xlsx")

exportDEGs(DEGs, test_file)

stopifnot(file.exists(test_file))

unlink(test_file)

print("Excel export test passed")

#prepare enrichment results
DEGs <- filterDEGs(results)
ora_results <- ora(DEGs)
go <- ora_results[[2]]

#Test 4
#Dotplot
dot <- plotDotplot(go)
stopifnot(inherits(dot, "ggplot"))

print("Dotplot test passed")

#Test 5
#Cnetplot
cnet <- plotCnetplot(go)
stopifnot(inherits(cnet, "ggplot"))

print("Cnetplot test passed")

#Test 6
#Barplot
bar <- plotBarplot(go)
stopifnot(inherits(bar, "ggplot"))

print("Barplot test passed")
