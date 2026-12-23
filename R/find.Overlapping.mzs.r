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
find.Overlapping.mzs = function(dataA, dataB, mz.thresh = 10, time.thresh = NA, alignment.tool = NA){
    
    # Convert input data to data frames and clean up original variables
    data_a = as.data.frame(dataA)
    data_b = as.data.frame(dataB)
    rm(dataA)
    rm(dataB)

    # Initialize variables for storing results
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
        sample.col.start = 3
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

    # Define column names for output matrix based on whether retention time is used
    if (is.na(time.thresh) == FALSE) {
        mznames = c("index.A", "mz.data.A", "time.data.A", "index.B", "mz.data.B", "time.data.B", "time.difference")
    } else {
        mznames = c("index.A", "mz.data.A", "index.B", "mz.data.B")
    }

    # Step 1: Find features in dataset B matching each feature in dataset A
    # For each feature in A, calculate m/z tolerance and find matching features in B
    mz_groups = lapply(1:dim(data_a)[1], function(j) {
        commat = {}
        commzA = new("list")
        commzB = new("list")
        
        # Calculate m/z tolerance window in Da (not ppm)
        ppmb = (mz.thresh) * (data_a$mz[j] / 1000000)

        # Find all features in B within m/z tolerance of current feature in A
        getbind_same = which(abs(data_b$mz - data_a$mz[j]) <= ppmb)

        # If retention time matching is requested
        if (is.na(time.thresh) == FALSE) {
            if (length(getbind_same) > 0) {
                # Find the best matching feature based on retention time
                nearest_time_diff = 10000
                bestmatch = {}
                rnames = {}
                temp = {}
                commat = {}
                
                for (comindex in 1:length(getbind_same)){
                    # Combine index and values from both datasets
                    tempA = cbind(j, data_a[j, c(1, 2)])
                    tempB = cbind(getbind_same[comindex], data_b[getbind_same[comindex], c(1, 2)])
                    temp = cbind(tempA, tempB)

                    # Calculate retention time difference
                    timediff = abs(data_a[j, 2] - data_b[getbind_same[comindex], 2])
                    temp = cbind(temp, timediff)

                    # Keep only matches within time threshold and track the best match
                    if (timediff < time.thresh && timediff <= nearest_time_diff) {
                        bestmatch = as.data.frame(temp)
                        nearest_time_diff = timediff
                        temp = as.data.frame(temp)
                        commat = rbind(commat, temp)
                        rnamestemp = paste("mz", j, "_", comindex, sep = "")
                        rnames = c(rnames, rnamestemp)
                    }
                }

                # Set row names if there are matches
                if (length(commat) >= 4) {
                    rownames(commat) = rnames
                }
            }
        } else {
            # m/z only matching: return all features within m/z tolerance
            if (length(getbind_same) > 0) {
                temp1 = {}
                for (comindex in 1:length(getbind_same))
                {
                    tempA = cbind(j, data_a[j, c(1)])
                    tempB = cbind(getbind_same[comindex], data_b[getbind_same[comindex], c(1)])
                    temp = cbind(tempA, tempB)
                    temp1 = rbind(temp1, temp)
                }
                commat = as.data.frame(temp1)
                rnames = paste("mz", j, "_", seq(1, length(getbind_same)), sep = "")
                rownames(commat) = rnames
            }
        }
        return(as.data.frame(commat))
    })

    # Step 2: Combine all matching features into a single data frame
    # Extract results from the mz_groups list and format into final output
    uniqueinA = {}
    uniqueinB = {}
    commat = data.frame()

    if (length(mz_groups) > 0) {
        for (j in 1:length(mz_groups)){
            temp_diff = {}

            # Extract data from current group
            if (is.list(mz_groups) == TRUE) {
                tempdata = mz_groups[[j]]
            } else {
                tempdata = mz_groups[j]
            }

            # If matches were found for this feature
            if (length(tempdata) > 1) {
                # Set column names and transpose for consistent formatting
                colnames(tempdata) = mznames
                tempdata = as.data.frame(t(tempdata))
                temp = tempdata
                temp = as.data.frame(temp)

                # Add to cumulative results matrix
                if (is.null(commat) == TRUE) {
                    commat = t(temp)
                } else {
                    commat = rbind(commat, t(temp))
                }
            }
        }

        # Convert to data frame if valid dimensions exist
        if (is.null(dim(commat)) == FALSE) {
            commat = as.data.frame(commat)
        }
    }

    # Return matrix of overlapping features
    return(commat)
}