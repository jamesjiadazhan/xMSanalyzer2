#' Evaluate feature consistency within technical replicates
#'
#' Calculates Percent Intensity Difference (PID) for duplicates or Coefficient of Variation (CV)
#' for triplicates or more. Reports quantile distribution of PID/CV across all samples and computes
#' a quantitative reproducibility score (Qscore) which combines reproducibility with detection frequency.
#'
#' @param curdata Feature table matrix with m/z, retention time, and sample intensity columns.
#' @param numreplicates Number of technical replicates per sample (typically 2 or 3).
#' @param min.samp.percent Minimum proportion of replicates required for imputation (default: 0.6).
#' @param alignment.tool Name of alignment tool: "apLCMS", "XCMS", or NA for generic format.
#' @param impute.bool Logical. If TRUE, missing values are imputed using mean of non-missing replicates
#'   when at least min.samp.percent of replicates have values.
#' @param missingvalue Value representing missing data: 0 or NA (default: 0).
#' @param peak_scores Optional vector of peak quality scores (default: NA).
#' @return A data frame with feature consistency statistics:
#'   \item{min}{Minimum PID/CV}
#'   \item{first_quartile}{25th percentile}
#'   \item{median}{Median PID/CV}
#'   \item{mean}{Mean PID/CV}
#'   \item{third_quartile}{75th percentile}
#'   \item{max}{Maximum PID/CV}
#'   \item{numgoodsamples}{Number of samples with valid PID/CV}
#'   \item{Qscore}{Quality score: 100 * peak_scores * percent_good_samples / median_PID_CV}
#'   \item{peak_scores}{Original peak quality scores}
#' @details
#' PID = 100 * |int1 - int2| / mean(int1, int2) for duplicate pairs
#' CV = 100 * sd(replicates) / mean(replicates) for triplicates or more
#' @export
evaluate.Features = function(curdata, numreplicates, min.samp.percent = 0.6, 
                              alignment.tool, impute.bool, missingvalue = 0, peak_scores = NA) {

    # Overview: Nested helper function to calculate Percent Intensity Difference (PID) for duplicate pairs
    # Only samples with complete replicate pairs (no missing values) are used
    getPID = function(curdata, alignment.tool, missingvalue, numreplicates, peak_scores = NA) {
        # Overview: Determine metadata column extent based on alignment tool
        if (alignment.tool == "apLCMS") {
            col_end = 4
        } else if (alignment.tool == "XCMS") {
            col_end = 8
        } else {
            col_end = 2
            print("**Using the first two columns as mz and retention time for PID calculation**")
        }
        
        # Separate metadata from intensity data
        curdata_mz_rt_info = curdata[, c(1:col_end)]
        curdata = curdata[, -c(1:col_end)]
        numfeats = dim(curdata)[1]
        numsamp = dim(curdata)[2]

        # Calculate log10 of maximum intensity for each feature
        maxint = apply(curdata, 1, function(x) {
            max(x, na.rm = TRUE)
        })
        maxint = log(maxint, 10)

        # Clean up sample names
        rnames = colnames(curdata)
        rnames = gsub(".cdf", "", rnames, ignore.case = TRUE)
        quantcolnames = c("min", "first_quartile", "median", "mean", "third_quartile", "max")

        # Overview: Calculate PID for each feature across all duplicate pairs
        if (numreplicates > 1) {
            resvec_1 = lapply(1:numfeats, function(r) {
                newrow = c()
                finalmat = c()
                no_value = 0
                goodsamps = 0
                
                # Iterate through duplicate pairs (assuming pairs are consecutive)
                for (samp in seq(1, numsamp, 2)) {
                    i = samp
                    j = i + 1
                    int1 = curdata[r, i]
                    int2 = curdata[r, j]

                    curdata_int = curdata[r, c(i:j)]
                    
                    # Check for missing values in the pair
                    if (is.na(missingvalue) == TRUE) {
                        check_zeros = which(is.na(curdata_int) == TRUE)
                    } else {
                        check_zeros = which(curdata_int == missingvalue)
                    }

                    if (length(check_zeros) > 0) {
                        # Set PID to NA if any replicate is missing
                        replicate_diff = NA
                        no_value = no_value + 1
                    } else {
                        # Calculate PID: 100 * |int1 - int2| / mean(int1, int2)
                        replicate_diff = 100 * (abs(int1 - int2) / mean(c(int1, int2)))
                        goodsamps = goodsamps + 1
                    }
                    newrow = cbind(newrow, replicate_diff)
                }

                # Get indices of NA PIDs
                na_ind = which(is.na(newrow) == TRUE)

                # Get quantile summary of PID using only non-NA values
                if (length(na_ind) > 0) {
                    sumrow = summary(as.vector(newrow[-na_ind]))
                } else {
                    sumrow = summary(as.vector(newrow))
                }

                # Set default value if insufficient data
                if (length(sumrow) < 6) {
                    for (i in 1:6) {
                        sumrow[i] = 200
                    }
                }
                names(sumrow) = quantcolnames

                finalmat = rbind(finalmat, c(unlist(sumrow), goodsamps))
                return(finalmat)
            })

            # Combine results from all features
            final_set = c()
            for (i in 1:length(resvec_1)) {
                if (length(resvec_1[[i]]) > 1) {
                    final_set = rbind(final_set, resvec_1[[i]])
                }
            }

            # Clean up results data frame
            final_set = as.data.frame(final_set)
            rownames(final_set) = NULL
            final_set = apply(final_set, 2, as.numeric)
            final_set = as.data.frame(final_set)

            colnames(final_set) = c("min", "first_quartile", "median", "mean", "third_quartile", "max", "numgoodsamples")
            numsamp = numsamp / 2
            
            # Overview: Extract m/z range information based on alignment tool
            mz_min_max = cbind(curdata_mz_rt_info[, 1], curdata_mz_rt_info[, 1])
            if (alignment.tool == "apLCMS") {
                mz_min_max = cbind(curdata_mz_rt_info[, 3], curdata_mz_rt_info[, 4])
            } else if (alignment.tool == "XCMS") {
                mz_min_max = cbind(curdata_mz_rt_info[, 2], curdata_mz_rt_info[, 3])
            }
            mz_min_max = as.data.frame(mz_min_max)

            # Calculate m/z delta ppm
            deltappm_res = apply(mz_min_max, 1, get_deltappm)
            delta_cv_range = as.numeric(final_set$max) - as.numeric(final_set$min) + 0.1

            # Overview: Count non-missing values for each feature
            if (is.na(missingvalue) == TRUE) {
                num_tot_nonzeros = apply(curdata, 1, function(x) {
                    length(which(is.na(x) == FALSE))
                })
            } else {
                num_tot_nonzeros = apply(curdata, 1, function(x) {
                    length(which(x > missingvalue))
                })
            }

            # Overview: Calculate Qscore as quality metric combining reproducibility and detection frequency
            # Qscore = 100 * peak_scores * percent_good_samples / median_PID
            termA = final_set$median + 0.01 + 1
            
            # Calculate percent of samples with zeros
            percent_samp_zeros = 100 - (100 * (num_tot_nonzeros / dim(curdata)[2]))
            
            # Calculate proportion of good samples accounting for missing data
            termB = (final_set$numgoodsamples * numreplicates) / (percent_samp_zeros + 1)
            
            # Clean up peak scores (replace NA, Inf, -Inf with defaults)
            termC = replace(peak_scores, which(is.na(peak_scores) == TRUE), 0.1)
            termC = replace(termC, which(termC == "Inf"), 1)
            termC = replace(termC, which(termC == "-Inf"), 1)

            # Calculate final Qscore
            Qscore = 100 * (termC) * (termB) * (1 / termA)
            final_set = cbind(final_set, Qscore, peak_scores)
        } else {
            # Return default values if only one replicate per sample
            final_set = matrix(1, nrow = dim(curdata)[1], ncol = 9)
            colnames(final_set) = c("min", "first_quartile", "median", "mean", "third_quartile", "max", "numgoodsamples", "Qscore", "peak_scores")
        }

        final_set = as.data.frame(final_set)
        return(final_set)
    }

    # Overview: Choose evaluation method based on number of replicates
    if (numreplicates == 2) {
        # Use PID for duplicate pairs
        print("**calculating percent intensity difference**")
        eval.feat.results = getPID(curdata, alignment.tool, missingvalue, numreplicates, peak_scores = peak_scores)
    } else if (numreplicates > 2) {
        # Use CV for triplicates or more
        print("**calculating CV**")
        eval.feat.results = getCVreplicates(
            curdata, 
            alignment.tool, 
            min.samp.percent = min.samp.percent, 
            numreplicates = numreplicates, 
            impute.bool = impute.bool, 
            missingvalue = missingvalue, 
            peak_scores = peak_scores
        )
    } else {
        # Return default values if only one replicate
        eval.feat.results = matrix(1, nrow = dim(curdata)[1], ncol = 9)
        colnames(eval.feat.results) = c("min", "first_quartile", "median", "mean", "third_quartile", "max", "numgoodsamples", "Qscore", "peak_scores")
        eval.feat.results = as.data.frame(eval.feat.results)
    }
    
    return(eval.feat.results)
}
