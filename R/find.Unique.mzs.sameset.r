#' Find Unique Features Within the Same Dataset
#'
#' Identify features that are unique (non-duplicated) within a dataset by comparing
#' it to itself to find and remove duplicate features based on m/z and optionally retention time.
#'
#' @param dataA Feature table for the dataset to analyze
#' @param dataB Feature table that should be identical to dataA (used for comparison)
#' @param mz.thresh Maximum m/z difference in ppm (parts per million). Default is 10
#' @param time.thresh Maximum retention time difference in seconds. Default is NA (m/z only matching)
#' @param alignment.tool Name of the feature alignment tool. Options: "apLCMS", "XCMS", or NA.
#'   Use NA if the input matrix includes only m/z or both m/z and retention time values.
#'
#' @details This function identifies unique (non-duplicate) features within a single dataset.
#' It does this by comparing the dataset to itself using \code{\link{find.Overlapping.mzs}}.
#' 
#' The function:
#' \itemize{
#'   \item Finds overlapping features between dataA and dataB (which should be the same dataset)
#'   \item Filters out matches where the indices differ (removes duplicates)
#'   \item Returns only features that are truly unique within the dataset
#' }
#'
#' This is useful for removing redundant features that appear multiple times in the dataset,
#' potentially due to technical replicates or data processing artifacts.
#'
#' @return A list containing:
#' \itemize{
#'   \item uniqueA: Unique features in the dataset (after removing duplicates)
#' }
#'
#' @author Karan Uppal <kuppal2@emory.edu>
#'
#' @seealso \code{\link{find.Overlapping.mzs}}, \code{\link{find.Unique.mzs}}
#'
#' @examples
#' \dontrun{
#' # Find unique features in a dataset
#' unique_features <- find.Unique.mzs.sameset(my_data, my_data, mz.thresh = 10)
#' unique_data <- unique_features$uniqueA
#' }
#'
#'
#' @export find.Unique.mzs.sameset
find.Unique.mzs.sameset = function(dataA, dataB, mz.thresh = 10, time.thresh = NA, alignment.tool = NA) {
    
    # Convert input data to data frames and remove duplicate rows
    data_a = as.data.frame(dataA)
    data_b = as.data.frame(dataB)
    data_a = unique(data_a)
    rm(dataA)
    rm(dataB)
    data_b = unique(data_b)

    # Find the m/z and retention time columns
    report_generic_columns(time.thresh, alignment.tool)
    data_a = standardize_mz_time(data_a, time.thresh, alignment.tool)
    data_b = standardize_mz_time(data_b, time.thresh, alignment.tool)

    # Find overlapping features between the two datasets
    overlap_res = find.Overlapping.mzs(dataA = data_a, dataB = data_b, mz.thresh, time.thresh, alignment.tool)

    # Filter to find matches where indices differ (these are potential duplicates)
    # When comparing a dataset to itself, same indices indicate perfect matches (not duplicates)
    filt_ind = which(overlap_res$index.A != overlap_res$index.B)

    # Extract unique features by removing those identified as duplicates
    if (length(filt_ind) > 0) {
        uniqueA = data_a[-c(filt_ind), ]
    } else {
        uniqueA = data_a
    }

    # Return unique features
    return(list("uniqueA" = uniqueA))
}
