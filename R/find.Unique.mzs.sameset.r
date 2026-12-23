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

    # Initialize variables (not all used in this function)
    com_mz_num = 1
    unique_mz = {}
    ppm_v = {}
    rt_v = {}
    commat = {}

    # Store original column names
    col.names.dataA = colnames(data_a)
    col.names.dataB = colnames(data_b)

    # Extract and rename m/z and retention time columns based on alignment tool
    if (is.na(alignment.tool) == FALSE) {
        if (alignment.tool == "apLCMS") {
            # apLCMS format: columns 1-2 are m/z and retention time
            sample.col.start = 5
            data_a = data_a[, c(1, 2)]
            data_b = data_b[, c(1, 2)]
            col.names.dataA = col.names.dataA[1:2]
            col.names.dataB = col.names.dataB[1:2]
            col.names.dataA[1] = "mz"
            col.names.dataA[2] = "time"
            col.names.dataB[1] = "mz"
            col.names.dataB[2] = "time"
            colnames(data_a) = col.names.dataA
            colnames(data_b) = col.names.dataB
        } else {
            if (alignment.tool == "XCMS") {
                # XCMS format: columns 1 and 4 are m/z and retention time
                sample.col.start = 9
                data_a = data_a[, c(1, 4)]
                data_b = data_b[, c(1, 4)]
                col.names.dataA = col.names.dataA[1:2]
                col.names.dataB = col.names.dataB[1:2]
                col.names.dataA[1] = "mz"
                col.names.dataA[2] = "time"
                col.names.dataB[1] = "mz"
                col.names.dataB[2] = "time"
                colnames(data_a) = col.names.dataA
                colnames(data_b) = col.names.dataB
            }
        }
    } else {
        # Generic format: assume first column is m/z, second column (if exists) is retention time
        col.names.dataA[1] = "mz"
        col.names.dataB[1] = "mz"
        
        if (is.na(time.thresh) == FALSE) {
            col.names.dataA[2] = "time"
            col.names.dataB[2] = "time"
            print("Using the 1st column as \"mz\" and 2nd column as \"retention time\"")
        } else {
            print("Using the 1st column as \"mz\"")
        }
        colnames(data_a) = col.names.dataA
        colnames(data_b) = col.names.dataB
    }

    # Ensure data frames and set column names
    data_a = as.data.frame(data_a)
    data_b = as.data.frame(data_b)
    colnames(data_a) = col.names.dataA
    colnames(data_b) = col.names.dataB

    # Define column names for overlapping features (used by find.Overlapping.mzs)
    if (is.na(time.thresh) == FALSE) {
        mznames = c("index.A", "mz.data.A", "time.data.A", "index.B", "mz.data.B", "time.data.B", "time.difference")
    } else {
        mznames = c("index.A", "mz.data.A", "index.B", "mz.data.B")
    }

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
