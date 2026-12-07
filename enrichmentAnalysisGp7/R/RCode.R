
#' imp_counts
#'
#' @description
#' Imports the counts dataset chosen by the user.
#' The Table is returned by the function and set in the
#' global space thereafter
#'
#' @param data_counts dataset from the user, must use the full path to the file
#'
#' @return dataframe with the counts table
#'
#' @export
#'


# Create folder for datasets
imp_counts <- function(data_counts) {

  #Import processed data
  countTable <- read.table(data_counts,
                           header=TRUE, as.is=TRUE, row.names=1, sep="\t")

  # return the two tables
  return(countTable)

}

# calling the function and setting the two tables
countTable <- imp_counts("data/E-MTAB-2523.counts.txt")

#' imp_sample
#'
#' @description
#' Imports the sample dataset chosen by the user.
#' The Table is returned by the function and set in the
#' global space thereafter
#'
#' @param data_sample dataset from the user, must use the full path to the file
#'
#' @return dataframe with the sample table
#'
#' @export
#'

imp_sample <- function(data_sample){

  # import the dataset
  sampleTable <- read.table(data_sample,
                            header=TRUE, as.is=TRUE,
                            row.names=1, sep="\t")

  return(sampleTable)
}

# calling the function and setting the two tables
sampleTable <- imp_sample("data/E-MTAB-2523_sample_table.txt")

#' filt_count
#'
#' @description Calculates teh row means for each rows in the countTable
#' and filters the countTable by removing every row that has a sum
#' below 1. Returns the filtered table. The function is called in the global space.
#'
#' @param countTable table produced in the function above, from the user's dataset
#'
#' @return dataframe with the filtered counts
#'
#' @export
#'

filt_count <- function(countTable) {

  #Filter low counts
  library(edgeR)
  meanLog2CPM <- rowMeans(log2(cpm(countTable) + 1))
  sum(meanLog2CPM <= 1)

  countTable <- countTable[meanLog2CPM > 1, ]
  # if want to inspect countTable
  # dim(countTable)

  # return the filtered countTable
  return(countTable)
}

countTable <- filt_count(countTable)


