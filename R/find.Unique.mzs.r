#' Find Unique Features Between Two Datasets
#'
#' Identify features that are unique to each dataset by finding features that do not
#' overlap between the two datasets based on m/z and optionally retention time.
#'
#' @param dataA apLCMS or XCMS feature table for dataset A
#' @param dataB apLCMS or XCMS feature table for dataset B
#' @param mz.thresh Maximum m/z difference in ppm (parts per million). Default is 10
#' @param time.thresh Maximum retention time difference in seconds. Default is NA (m/z only matching)
#' @param alignment.tool Name of the feature alignment tool. Options: "apLCMS", "XCMS", or NA.
#'   Use NA if the input matrix includes only m/z or both m/z and retention time values.
#'
#' @details This function identifies features that exist in one dataset but not the other.
#' It operates by first finding overlapping features between the two datasets using
#' \code{\link{find.Overlapping.mzs}}, then returns the complement set of unique features.
#' 
#' The function:
#' \itemize{
#'   \item Finds overlapping features between dataset A and B
#'   \item Returns features in A that don't have matches in B (uniqueA)
#'   \item Returns features in B that don't have matches in A (uniqueB)
#' }
#'
#' Duplicate rows are automatically removed from both datasets before comparison.
#'
#' @return A list containing:
#' \itemize{
#'   \item uniqueA: Features unique to dataset A (rows from dataA with no match in dataB)
#'   \item uniqueB: Features unique to dataset B (rows from dataB with no match in dataA)
#' }
#'
#' @author Karan Uppal <kuppal2@emory.edu>
#'
#' @seealso \code{\link{find.Overlapping.mzs}}
#'
#' @examples
#' \dontrun{
#' # Find unique features using m/z only (10 ppm tolerance)
#' unique_features <- find.Unique.mzs(dataA, dataB, mz.thresh = 10)
#' uniqueA_features <- unique_features$uniqueA
#' uniqueB_features <- unique_features$uniqueB
#'
#' # Find unique features using both m/z and retention time
#' unique_features <- find.Unique.mzs(dataA, dataB, mz.thresh = 10, time.thresh = 300)
#' }
#'
#'
#' @export find.Unique.mzs
find.Unique.mzs = function(dataA, dataB, mz.thresh = 10, time.thresh = NA, alignment.tool = NA) {
    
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

    # Extract unique features in dataset A (features not found in dataset B)
    if (length(overlap_res$index.A) > 0) {
        uniqueA = data_a[-c(overlap_res$index.A), ]
    } else {
        uniqueA = data_a
    }

    # Extract unique features in dataset B (features not found in dataset A)
    if (length(overlap_res$index.B) > 0) {
        uniqueB = data_b[-c(overlap_res$index.B), ]
    } else {
        uniqueB = data_b
    }
    
    # Return both sets of unique features
    return(list("uniqueA" = uniqueA, "uniqueB" = uniqueB))
}