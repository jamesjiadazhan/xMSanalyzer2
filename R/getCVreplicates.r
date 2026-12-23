#' Calculate Coefficient of Variation for Technical Replicates
#'
#' Evaluate feature consistency based on coefficient of variation (CV = sd/mean) across
#' technical replicates. Only calculates CV for samples where signal is detected in at least
#' the specified percentage of technical replicates. Missing values can be imputed using
#' the mean of non-missing replicates when appropriate.
#'
#' @param curdata Feature alignment output matrix from apLCMS or XCMS with sample intensities
#' @param alignment.tool Name of the feature alignment tool ("apLCMS" or "XCMS")
#' @param numreplicates Number of technical replicates per sample
#' @param min.samp.percent Minimum proportion of replicates that must have a signal for CV
#'   calculation. If signal is detected in at least this proportion, missing values are replaced
#'   by mean intensity. Default is 0.6
#' @param impute.bool Should missing values be replaced by mean of non-missing replicates?
#'   Default is TRUE
#' @param missingvalue How missing values are represented (e.g., 0 or NA). Default is 0
#' @param peak_scores Optional peak quality scores for each feature. Default is NA
#'
#' @details This function calculates CV statistics for each feature across all samples:
#' \itemize{
#'   \item Only calculates CV when at least min.samp.percent of replicates have signal
#'   \item Imputes missing values with mean of non-missing replicates (when impute.bool = TRUE)
#'   \item For 3 replicates with imputation: checks if difference between non-missing replicates
#'         is < 20% before imputing
#'   \item Computes summary statistics (min, quartiles, median, mean, max) of CV values
#'   \item Calculates a quality score (Qscore) based on CV median, sample coverage, and peak scores
#' }
#'
#' The function uses parallel processing to speed up calculations across many features.
#'
#' @return A data frame with columns:
#' \itemize{
#'   \item min: Minimum CV across all samples
#'   \item first_quartile: 25th percentile CV
#'   \item median: 50th percentile CV
#'   \item mean: Mean CV across all samples
#'   \item third_quartile: 75th percentile CV
#'   \item max: Maximum CV across all samples
#'   \item numgoodsamples: Number of samples meeting the min.samp.percent threshold
#'   \item Qscore: Quality score (higher is better)
#'   \item peak_scores: Original peak quality scores
#' }
#'
#' @author Karan Uppal <kuppal2@emory.edu>
#'
#' @examples
#' \dontrun{
#' # Calculate CV statistics for features
#' cv_results <- getCVreplicates(curdata, alignment.tool = "apLCMS", numreplicates = 3)
#' 
#' # With custom imputation settings
#' cv_results <- getCVreplicates(curdata, alignment.tool = "XCMS", numreplicates = 2,
#'                                min.samp.percent = 0.7, impute.bool = FALSE)
#' }
#'
getCVreplicates = function(curdata, alignment.tool, numreplicates, min.samp.percent = 0.6, impute.bool = TRUE, missingvalue = 0, peak_scores = NA) {
    
    # Initialize variables
    mean_replicate_difference = {}
    sd_range_duplicate_pairs = {}

    # Determine number of metadata columns based on alignment tool
    if (alignment.tool == "apLCMS") {
        col_end = 4
    } else {
        if (alignment.tool == "XCMS") {
            col_end = 8
        } else {
            col_end = 2
            print("**Using the first two columns as mz and retention time for PID calculation**")
        }
    }

    # Separate metadata from intensity data
    curdata_mz_rt_info = curdata[, c(1:col_end)]
    curdata = curdata[, -c(1:col_end)]

    # Get dimensions and clean sample names
    numfeats = dim(curdata)[1]
    numsamp = dim(curdata)[2]
    rnames = colnames(curdata)
    rnames = gsub(".cdf", "", rnames, ignore.case = TRUE)
    quantcolnames = c("min", "first_quartile", "median", "mean", "third_quartile", "max", "sampleCount")

    # Initialize results storage
    newrow = {}
    finalmat = {}

    # Set up parallel processing cluster
    cl = makeSOCKcluster(5)

    print(numsamp)
    print(min.samp.percent)
    print(curdata[2, 1:5])

    # Child function to calculate CV for a single feature across all samples
    getCVreplicates.child = function(curdata, numsamp, numreplicates, min.samp.percent, impute.bool, missingvalue) {
        newrow = {}
        goodsamps = 0
        
        # Process each sample (iterate through groups of replicates)
        for (samp in seq(1, numsamp, numreplicates)){
            i = samp
            j = i + numreplicates - 1

            # Extract intensities for current sample's replicates
            curdata_int = as.numeric(curdata[c(i:j)])

            # Identify missing and non-missing values
            if (is.na(missingvalue) == TRUE) {
                check_zeros = which(is.na(curdata_int) == TRUE)
                check_values = which(is.na(curdata_int) == FALSE)
            } else {
                check_zeros = which(curdata_int == missingvalue)
                check_values = which(curdata_int != missingvalue)
            }

            # Calculate threshold for minimum number of non-missing replicates
            na_thresh = round(min.samp.percent * numreplicates)

            # Skip if not enough replicates have values
            if (length(check_values) < 2) {
                cvval = NA
            } else {
                print(na_thresh)
                print(length(check_zeros))
                print(curdata_int)
                
                # Skip if too many missing values
                if (length(check_zeros) >= na_thresh) {
                    cvval = NA
                } else {
                    # Handle missing values for CV calculation
                    if (length(check_zeros) > 0) {
                        if (impute.bool == TRUE) {
                            # For 3 replicates: impute only if remaining replicates are consistent
                            if (numreplicates == 3) {
                                # Check if difference between non-missing replicates is < 20%
                                replicate_diff = 100 * (diff(curdata_int[-c(check_zeros)], na.rm = TRUE)) / mean(t(curdata_int[-c(check_zeros)]), na.rm = TRUE)
                                if (replicate_diff < 20) {
                                    # Impute missing value with mean of non-missing replicates
                                    curdata_int[check_zeros] = mean(t(curdata_int[-c(check_zeros)]), na.rm = TRUE)
                                } else {
                                    curdata_int[check_zeros] = NA
                                }
                            } else {
                                curdata_int[check_zeros] = NA
                            }

                            # Calculate SD and mean including imputed values
                            sdval = sd(curdata_int, na.rm = TRUE)
                            meanval = mean(t(curdata_int), na.rm = TRUE)
                        } else {
                            # Calculate SD and mean excluding missing values
                            sdval = sd(curdata_int[-c(check_zeros)], na.rm = TRUE)
                            meanval = mean(t(curdata_int[-c(check_zeros)]), na.rm = TRUE)
                        }
                    } else {
                        # No missing values: calculate SD and mean directly
                        sdval = sd(curdata_int, na.rm = TRUE)
                        meanval = mean(t(curdata_int), na.rm = TRUE)
                    }

                    # Calculate CV as percentage
                    cvval = 100 * (sdval / meanval)
                    newrow = cbind(newrow, cvval)

                    goodsamps = goodsamps + 1
                }
            }
        }
        # Calculate summary statistics for CV values
        if (length(newrow) > 0) {
            na_ind = which(is.na(newrow) == TRUE)

            if (length(na_ind) > 0) {
                sumrow = summary(as.vector(newrow[-na_ind]), na.rm = TRUE)
            } else {
                sumrow = summary(as.vector(newrow), na.rm = TRUE)
            }
        } else {
            sumrow = {}
        }
        
        # Default to high CV if no valid samples
        if (length(sumrow) < 6) {
            for (i in 1:6){
                sumrow[i] = 200
            }
        }
        finalmat = {}

        # Combine summary statistics with number of good samples
        finalmat = rbind(finalmat, c(unlist(sumrow), goodsamps))

        return(finalmat)
    }

    # Export child function to cluster and run parallel processing
    clusterExport(cl, "getCVreplicates.child")
    if (numreplicates > 1) {
        # Calculate CV for all features in parallel
        cv.res = parApply(cl, curdata, 1, getCVreplicates.child,
            numsamp = numsamp, numreplicates = numreplicates, min.samp.percent = min.samp.percent, impute.bool = impute.bool,
            missingvalue = missingvalue
        )

        dim(cv.res) = dim(matrix(nrow = 7, ncol = numfeats))

        # Stop cluster and reformat results
        stopCluster(cl)
        final_set = as.data.frame(cv.res)
        rownames(final_set) = NULL
        final_set = apply(final_set, 2, as.numeric)
        final_set = as.data.frame(t(final_set))
        numsamp = numsamp / numreplicates
        colnames(final_set) = c("min", "first_quartile", "median", "mean", "third_quartile", "max", "numgoodsamples")

        # Extract m/z min and max values for quality scoring
        mz_min_max = cbind(curdata_mz_rt_info[, 1], curdata_mz_rt_info[, 1])
        if (alignment.tool == "apLCMS") {
            mz_min_max = cbind(curdata_mz_rt_info[, 3], curdata_mz_rt_info[, 4])
        } else {
            if (alignment.tool == "XCMS") {
                mz_min_max = cbind(curdata_mz_rt_info[, 2], curdata_mz_rt_info[, 3])
            }
        }
        mz_min_max = as.data.frame(mz_min_max)

        # Calculate mass accuracy error
        deltappm_res = apply(mz_min_max, 1, get_deltappm)
        delta_cv_range = 1

        # Count number of non-zero values per feature
        if (is.na(missingvalue) == TRUE) {
            num_tot_nonzeros = apply(curdata, 1, function(x) {
                length(which(is.na(x) == FALSE))
            })
        } else {
            num_tot_nonzeros = apply(curdata, 1, function(x) {
                length(which(x > missingvalue))
            })
        }

        # Calculate quality score: combines CV consistency, sample coverage, and peak scores
        termA = final_set$median + 0.01 + 1
        
        # Calculate percentage of samples with missing values
        percent_samp_zeros = 100 - (100 * (num_tot_nonzeros / dim(curdata)[2]))
        
        # Coverage term: penalizes features with many missing values
        termB = (final_set$numgoodsamples * numreplicates) / (percent_samp_zeros + 1)

        # Peak quality term: uses provided peak scores or defaults
        termC = replace(peak_scores, which(is.na(peak_scores) == TRUE), 0.1)
        termC = replace(termC, which(termC == "Inf"), 1)
        termC = replace(termC, which(termC == "-Inf"), 1)

        # Quality score: higher is better (combines low CV, good coverage, high peak quality)
        Qscore = 100 * (termC) * (termB) * (1 / termA)

        # Add quality scores to results
        final_set = cbind(final_set, Qscore, peak_scores)
    } else {
        # No replicates: set all values to 1
        final_set = matrix(1, nrow = dim(curdata)[1], ncol = 9)
        colnames(final_set) = c("min", "first_quartile", "median", "mean", "third_quartile", "max", "numgoodsamples", "Qscore", "peak_scores")
    }

    final_set = as.data.frame(final_set)

    # Return CV statistics and quality scores
    return(final_set)
}