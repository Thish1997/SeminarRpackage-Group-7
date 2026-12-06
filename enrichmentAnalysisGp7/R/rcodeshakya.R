#Differential expression analysis
library(edgeR)

#Inspect the sample information
sampleTable

#Check column names
colnames(sampleTable)

#Check that sample identifiers match
identical(colnames(countTable), rownames(sampleTable))

#check the disease groups
table(sampleTable$disease)

#check the number of individuals
table(sampleTable$individual)

#Identify paired and unpaired samples
table(sampleTable$individual, sampleTable$disease)

#Examine sex distribution
table(sampleTable$sex, sampleTable$disease)

#Convert disease and individual into factors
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

#inspect the object
dim(dge)
head(dge$samples)

#perform TMM normalization
dge <- edgeR::calcNormFactors(dge, method = "TMM")

#check normalization factors
dge$samples
