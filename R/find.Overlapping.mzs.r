#' Find Overlapping Features Between Two Datasets
#'
#' Match features between two datasets based on m/z and optionally retention time,
#' using user-defined tolerance thresholds for both criteria.
#'
#' @param dataA apLCMS or XCMS feature table for dataset A
#' @param dataB apLCMS or XCMS feature table for dataset B
#' @param mz.thresh Maximum m/z difference in ppm (parts per million). Default is 10
#' @param time.thresh Maximum retention time difference in seconds. Default is NA (m/z only matching)
#' @param alignment.tool Name of the feature alignment tool. Options: "apLCMS", "XCMS", or NA.
#'   Use NA if the input matrix includes only m/z or both m/z and retention time values.
#'
#' @details This function iterates over all m/z values in dataset A to find matching features
#' in dataset B that are within the specified m/z (ppm) and optionally retention time (sec)
#' thresholds. For each feature in A:
#' \itemize{
#'   \item Calculate m/z tolerance window
#'   \item Find all features in B within m/z tolerance
#'   \item If time.thresh is specified, select the feature with closest retention time within threshold
#'   \item If time.thresh is NA, return all features within m/z tolerance
#' }
#'
#' When matching based on both m/z and retention time, the function selects the best match
#' based on smallest time difference if multiple features are within the m/z threshold.
#'
#' @return A data frame of overlapping features with columns:
#' \itemize{
#'   \item index.A: Index of feature in dataset A
#'   \item mz.data.A: m/z value in dataset A
#'   \item time.data.A: Retention time in dataset A (if time.thresh is not NA)
#'   \item index.B: Index of matching feature in dataset B
#'   \item mz.data.B: m/z value in dataset B
#'   \item time.data.B: Retention time in dataset B (if time.thresh is not NA)
#'   \item time.difference: Difference in retention time (if time.thresh is not NA)
#' }
#'
#' @author Karan Uppal <kuppal2@emory.edu>
#'
#' @seealso \code{\link{find.Unique.mzs}}, \code{\link{getVenn}}
#'
#' @examples
#' \dontrun{
#' # Match features based on m/z only (10 ppm tolerance)
#' overlapping <- find.Overlapping.mzs(dataA, dataB, mz.thresh = 10)
#'
#' # Match features based on both m/z and retention time
#' overlapping <- find.Overlapping.mzs(dataA, dataB, mz.thresh = 10, time.thresh = 300)
#' }
#'
#'
#' @export find.Overlapping.mzs
find.Overlapping.mzs = function(dataA, dataB, mz.thresh = 10, time.thresh = NA, alignment.tool = NA){
    
    # Convert input data to data frames and clean up original variables
    data_a = as.data.frame(dataA)
    data_b = as.data.frame(dataB)
    rm(dataA)
    rm(dataB)

    # Find the m/z and retention time columns
    report_generic_columns(time.thresh, alignment.tool)
    data_a = standardize_mz_time(data_a, time.thresh, alignment.tool)
    data_b = standardize_mz_time(data_b, time.thresh, alignment.tool)

    # Define column names for output matrix based on whether retention time is used
    if (is.na(time.thresh) == FALSE) {
        mznames = c("index.A", "mz.data.A", "time.data.A", "index.B", "mz.data.B", "time.data.B", "time.difference")
    } else {
        mznames = c("index.A", "mz.data.A", "index.B", "mz.data.B")
    }

    # Step 1: Find the m/z range matching each feature of dataset A in dataset B sorted by m/z,
    # and list all matching pairs, ordered by index in A and then by index in B
    index_a = which(!is.na(data_a$mz))
    sorted_b = order(data_b$mz, na.last = NA)
    windows = mz_windows(data_a$mz[index_a], data_b$mz[sorted_b], mz.thresh)
    num_matches = pmax(windows$hi - windows$lo + 1, 0)
    if (sum(num_matches) == 0) {
        return(data.frame())
    }
    index_a = rep(index_a, num_matches)
    index_b = sorted_b[sequence(num_matches, from = windows$lo)]
    if (is.unsorted(sorted_b)) {
        # Dataset B was not sorted by m/z, so put the matches of each feature in index order
        ord = order(index_a, index_b)
        index_a = index_a[ord]
        index_b = index_b[ord]
    }

    # Position of each match among the matches of the same feature in A
    match_num = sequence(num_matches[num_matches > 0])

    # Step 2: Format the matching pairs
    if (is.na(time.thresh) == FALSE) {
        # Of the matches within the time threshold, keep those at least as close in retention
        # time as every earlier match of the same feature
        timediff = abs(data_a[index_a, 2] - data_b[index_b, 2])
        keep = which(timediff < time.thresh & timediff <= 10000)
        if (length(keep) == 0) {
            return(data.frame())
        }
        keep = keep[timediff[keep] <= ave(timediff[keep], index_a[keep], FUN = cummin)]
        index_a = index_a[keep]
        index_b = index_b[keep]
        commat = data.frame(
            as.numeric(index_a), data_a[index_a, 1], data_a[index_a, 2],
            as.numeric(index_b), data_b[index_b, 1], data_b[index_b, 2], timediff[keep]
        )
        match_num = match_num[keep]
    } else {
        # m/z only matching: return all features within m/z tolerance
        commat = data.frame(as.numeric(index_a), data_a[index_a, 1], as.numeric(index_b), data_b[index_b, 1])
    }
    colnames(commat) = mznames
    rownames(commat) = paste("mz", index_a, "_", match_num, sep = "")

    # Return matrix of overlapping features
    return(commat)
}
