# Hello, world!
#
# This is an example function named 'hello'
# which prints 'Hello, world!'.
#
# You can learn more about package authoring with RStudio at:
#
#   https://r-pkgs.org
#
# Some useful keyboard shortcuts for package authoring:
#
#   Install Package:           'Cmd + Shift + B'
#   Check Package:             'Cmd + Shift + E'
#   Test Package:              'Cmd + Shift + T'

# Create folder for datasets
dir.create("data")



#Import processed data
countTable <- read.table("data/E-MTAB-2523.counts.txt",
                         header=TRUE, as.is=TRUE, row.names=1, sep="\t")
sampleTable <- read.table("data/E-MTAB-2523_sample_table.txt",
                          header=TRUE, as.is=TRUE, row.names=1, sep="\t")


#Filter low counts
library(edgeR)
meanLog2CPM <- rowMeans(log2(cpm(countTable) + 1))
hist(meanLog2CPM)
sum(meanLog2CPM <= 1)

countTable <- countTable[meanLog2CPM > 1, ]
dim(countTable)
