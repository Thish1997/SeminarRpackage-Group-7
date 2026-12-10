library(enrichmentAnalysisGp7)

#Test 1
#test differentialExpression function
countTable <- imp_counts("../../data/E-MTAB-2523.counts.txt")
sampleTable <- imp_sample("../../data/E-MTAB-2523_sample_table.txt")
countTable <- filt_count(countTable)

results <- differentialExpression(countTable, sampleTable)

stopifnot(nrow(results) == nrow(countTable))
stopifnot(ncol(results) == 5)

print("Differential expression test passed")

