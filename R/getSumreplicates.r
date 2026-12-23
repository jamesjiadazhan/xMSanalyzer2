#' Summarize Technical Replicates
#'
#' Aggregate technical replicates for each biological sample by calculating mean or median
#' intensities. Missing values can be handled using various replacement strategies.
#'
#' @param curdata Feature alignment output matrix from apLCMS or XCMS with sample intensities
#' @param alignment.tool Name of the feature alignment tool ("apLCMS" or "XCMS")
#' @param numreplicates Number of technical replicates per sample
#' @param numcluster Kept for compatibility; the calculation is vectorized and needs no cluster
#' @param rep.num.max.missing.thresh Maximum number of missing replicates allowed per sample.
#'   If exceeded, the summary value is set to missing.val
#' @param summary.method Method for summarizing replicates: "mean" or "median". Default is "mean"
#' @param summary.na.replacement How to handle NA values in final output. Options: "zeros",
#'   "halfsamplemin", "halfdatamin", "halffeaturemin". Default is "zeros"
#' @param missing.val Value to use when too many replicates are missing. Default is 0
#'
#' @details This function processes technical replicates for each biological sample:
#' \itemize{
#'   \item Groups replicates by biological sample
#'   \item Calculates mean or median of non-missing replicates
#'   \item Returns missing.val if more than rep.num.max.missing.thresh replicates are missing
#'   \item Applies final NA replacement strategy based on summary.na.replacement parameter
#' }
#'
#' @return A data frame with summarized intensities, one column per biological sample
#'
#' @author Karan Uppal <kuppal2@emory.edu>
#'
#' @examples
#' \dontrun{
#' # Summarize replicates using mean
#' summary_data <- getSumreplicates(curdata, alignment.tool = "apLCMS", 
#'                                  numreplicates = 3, numcluster = 4,
#'                                  rep.num.max.missing.thresh = 1)
#' 
#' # Summarize using median with half-minimum NA replacement
#' summary_data <- getSumreplicates(curdata, alignment.tool = "XCMS",
#'                                  numreplicates = 2, numcluster = 4,
#'                                  summary.method = "median",
#'                                  summary.na.replacement = "halfdatamin")
#' }
#'
#'
#' @export getSumreplicates
getSumreplicates = function(curdata, alignment.tool, numreplicates, numcluster, rep.num.max.missing.thresh, summary.method = "mean", summary.na.replacement = "zeros", missing.val = 0) {
    
    # Determine number of metadata columns based on alignment tool
    if (alignment.tool == "apLCMS") {
        col_end = 2
    } else {
        if (alignment.tool == "XCMS") {
            col_end = 2
        } else {
            stop(paste("Invalid value for alignment.tool. Please use either \"apLCMS\" or \"XCMS\"", sep = ""))
        }
    }

    # Separate metadata from intensity data
    curdata = as.matrix(curdata[, -c(1:col_end)])

    numfeats = dim(curdata)[1]
    numsamp = dim(curdata)[2]

    # Summarize the replicates of one sample (rows: features, columns: replicates)
    summarize_sample = function(intensities) {
        num_values = rowSums(!is.na(intensities))
        if (summary.method == "mean") {
            res = row_means_na(intensities)
        } else {
            # Median of the non-missing replicates
            sorted = sort_rows(intensities)
            offset = (seq_len(numfeats) - 1) * numreplicates
            res = sorted[offset + pmax(floor((num_values + 1) / 2), 1)]
            even = which(num_values > 0 & num_values %% 2 == 0)
            if (length(even) > 0) {
                res[even] = row_means_na(cbind(res[even], sorted[offset[even] + num_values[even] / 2 + 1]))
            }
        }
        # If too many missing values, return missing.val
        res[numreplicates - num_values > rep.num.max.missing.thresh] = missing.val
        res
    }

    final_set = sapply(seq(1, numsamp, numreplicates), function(i) {
        summarize_sample(curdata[, i:(i + numreplicates - 1), drop = FALSE])
    })
    final_set = matrix(final_set, nrow = numfeats)
    colnames_data = colnames(curdata)
    colnames_data = colnames_data[seq(1, (numsamp), numreplicates)]
    colnames(final_set) = colnames_data

    # Apply NA replacement strategy
    if (summary.na.replacement == "zeros") {
        # Replace NA with zeros
        final_set = replace(final_set, which(is.na(final_set) == TRUE), 0)
    } else {
        if (summary.na.replacement == "halfsamplemin") {
            # Replace NA with half the minimum value within each sample
            final_set = apply(final_set, 2, function(x) {
                naind = which(is.na(x) == TRUE)
                if (length(naind) > 0) {
                    x[naind] = min(x, na.rm = TRUE) / 2
                }
                return(x)
            })
        } else {
            if (summary.na.replacement == "halfdatamin") {
                # Replace NA with half the minimum value across entire dataset
                min_val = min(final_set, na.rm = TRUE) * 0.5
                final_set = replace(final_set, which(is.na(final_set) == TRUE), min_val)
            } else {
                if (summary.na.replacement == "halffeaturemin") {
                    # Replace NA with half the minimum value within each feature
                    final_set = apply(final_set, 1, function(x) {
                        naind = which(is.na(x) == TRUE)
                        if (length(naind) > 0) {
                            x[naind] = min(x, na.rm = TRUE) / 2
                        }
                        return(x)
                    })
                    final_set = t(final_set)
                }
            }
        }
    }

    # Return summarized data
    return(final_set)
}