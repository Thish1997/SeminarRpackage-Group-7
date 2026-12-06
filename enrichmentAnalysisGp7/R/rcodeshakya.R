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

#prepare factors
dge$samples$individual <- factor(dge$samples$individual)

dge$samples$disease <- factor(dge$samples$disease,
                              levels = c("normal", "carcinoma"))

#create design matrix
design <- model.matrix(~ individual + disease,
                       data = dge$samples)

#inspect design matrix
design
dim(design)
colnames(design)

#check whether the design matrix is full rank
qr(design)$rank == ncol(design)

#estimate dispersion
dge <- edgeR::estimateDisp(dge, design, robust = TRUE)

#fit the generalized linear model
fit <- edgeR::glmQLFit(dge, design, robust = TRUE)

#perform quasi-likelihood F-test to compare carcinoma and normal samples
qlf <- edgeR::glmQLFTest(fit, coef = "diseasecarcinoma")

#extract differential expression results for all genes
topRes <- edgeR::topTags(qlf, n = Inf)

#view the first six rows of the results table
head(topRes$table)

#check the number of genes and columns in the results table
dim(topRes$table)

#filter significant differential expressed genes
DEGs <- subset(topRes$table, abs(logFC) > 1 & FDR < 0.05)

#check the number of significant genes
nrow(DEGs)

#view the first six significant genes
head(DEGs)

#identify upregulated genes
upregulated <- subset(DEGs, logFC > 1)

#identify downregulated genes
downregulated <- subset(DEGs, logFC < -1)

#check the number of upregulated genes
nrow(upregulated)

#check the number of downregulated genes
nrow(downregulated)

