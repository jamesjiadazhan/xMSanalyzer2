#' Summarize Technical Replicates
#'
#' Aggregate technical replicates for each biological sample by calculating mean or median
#' intensities. Missing values can be handled using various replacement strategies.
#'
#' @param curdata Feature alignment output matrix from apLCMS or XCMS with sample intensities
#' @param alignment.tool Name of the feature alignment tool ("apLCMS" or "XCMS")
#' @param numreplicates Number of technical replicates per sample
#' @param numcluster Number of cores to use for parallel processing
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
#' The function uses parallel processing to speed up calculations across many features.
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
getSumreplicates = function(curdata, alignment.tool, numreplicates, numcluster, rep.num.max.missing.thresh, summary.method = "mean", summary.na.replacement = "zeros", missing.val = 0) {
    
    # Initialize variables
    mean_replicate_difference = {}
    sd_range_duplicate_pairs = {}
    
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
    curdata_mz_rt_info = curdata[, c(1:col_end)]
    curdata = curdata[, -c(1:col_end)]

    # Set up parallel processing cluster
    cl = parallel::makeCluster(numcluster)
    numfeats = dim(curdata)[1]
    numsamp = dim(curdata)[2]

    # Child function to summarize replicates for a single sample
    getSumreplicateschild = function(curdata, alignment.tool, numreplicates, rep.num.max.missing.thresh, method = "mean", missing.val) {

        numfeats = dim(curdata)[1]
        numsamp = dim(curdata)[2]

        # Process each feature
        resvec_1 = lapply(1:numfeats, function(r) {
            newrow = {}
            finalmat = {}

            # Extract intensities for current feature across all replicates
            curdata_int = curdata[r, ]
            check_zeros = which(is.na(curdata_int) == TRUE)
            na_thresh = rep.num.max.missing.thresh 

            # If too many missing values, return missing.val
            if (length(check_zeros) > na_thresh) {
                meanval = missing.val
            } else {
                # Calculate summary statistic using non-missing replicates
                if (length(check_zeros) > 0) {
                    # Use only non-missing replicates
                    if (method == "mean") {
                        meanval = mean(t(curdata_int[-check_zeros]), na.rm = TRUE)
                    } else {
                        meanval = median(t(curdata_int[-check_zeros]), na.rm = TRUE)
                    }
                } else {
                    # No missing values: use all replicates
                    if (method == "mean") {
                        meanval = mean(t(curdata_int), na.rm = TRUE)
                    } else {
                        meanval = median(t(curdata_int), na.rm = TRUE)
                    }
                }
            }
            newrow = cbind(newrow, meanval)
            
            finalmat = rbind(finalmat, newrow)
            return(finalmat)
        })

        return(resvec_1)
    }

    # Export child function to cluster
    clusterEvalQ(cl, "getSumreplicateschild")
    
    # Create list of sample sub-matrices (each containing replicates for one biological sample)
    sub_samp_list = list()

    sampcount = 1
    for (samp in seq(1, (numsamp), numreplicates))
    {
        i = samp
        j = i + numreplicates - 1
        if (dim(curdata[, c(i:j)])[1] > 0) {
            sub_samp_list[[sampcount]] = curdata[, c(i:j)]
        }
        sampcount = sampcount + 1
    }

    # Process all samples in parallel
    avg.res = parSapply(cl, sub_samp_list, getSumreplicateschild, alignment.tool = alignment.tool, numreplicates = numreplicates, rep.num.max.missing.thresh = rep.num.max.missing.thresh, method = summary.method, missing.val = missing.val)

    # Stop parallel cluster
    parallel::stopCluster(cl)

    # Convert results to data frame and set column names
    final_set = as.data.frame(avg.res)
    colnames_data = colnames(curdata)
    colnames_data = colnames_data[seq(1, (numsamp), numreplicates)]
    colnames(final_set) = colnames_data
    rownames(final_set) = NULL

    # Convert to numeric
    final_set = apply(final_set, 2, as.numeric)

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