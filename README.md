# SeminarRpackage-Group-7

This is an R package performing Enrichment analysis on counts data. It takes as an input two files, one comprising the counts data, and the other comprising the sample data. 
It returns all the different elements and tables, such as the filtered counts data, the differentially expressed genes, the two different enrichment analysis and three different kinds of plots. those plots are automatically printed to the user. 

To use the package, the user can either call on separate functions, for each steps of the analysis, or call on fullAnalysis(), with the two files mentioned above as input, for the full analysis to take place. 

All the dependencies are given in the description. 

## Installation

The package can be installed from GitHub using:

```r
remotes::install_github("Thish1997/SeminarRpackage-Group-7",
                        subdir = "enrichmentAnalysisGp7")
```

Load the package:

```r
library(enrichmentAnalysisGp7)
```

## Example of usage

To perform the complete analysis:

```r
results <- fullAnalysis("counts.txt", "samples.txt")
```

The function also exports the significant differentially expressed genes
to an Excel file named `DEGs.xlsx`.

## Documentation

Function reference documentation is available through the R help function.

```r
help(fullAnalysis)
```

A detailed [user manual](enrichmentAnalysisGp7/vignettes/userManual.Rmd)
is available in the vignettes folder.

## Authors

1.Thishakya Herath
2.Agathe Marie Louise Corrégé
