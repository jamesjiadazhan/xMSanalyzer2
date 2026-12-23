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
#'
#' @export getCVreplicates
getCVreplicates = function(curdata, alignment.tool, numreplicates, min.samp.percent = 0.6, impute.bool = TRUE, missingvalue = 0, peak_scores = NA) {
    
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
    curdata = curdata[, -c(1:col_end)]

    # Get dimensions and clean sample names
    numfeats = dim(curdata)[1]
    numsamp = dim(curdata)[2]

    print(numsamp)
    print(min.samp.percent)
    print(curdata[2, 1:5])

    # Calculate the CV of every feature within one sample (rows: features, columns: replicates).
    # Features without enough detected replicates get NA in 'cv' and FALSE in 'good'.
    get_sample_cv = function(intensities) {
        if (is.na(missingvalue) == TRUE) {
            is_missing = is.na(intensities)
            has_value = !is_missing
        } else {
            is_missing = !is.na(intensities) & intensities == missingvalue
            has_value = !is.na(intensities) & intensities != missingvalue
        }
        num_missing = rowSums(is_missing)

        # Threshold for the number of missing replicates
        na_thresh = round(min.samp.percent * numreplicates)
        good = rowSums(has_value) >= 2 & num_missing < na_thresh

        intensities[is_missing] = NA

        # For 3 replicates: impute the missing one with the mean of the other two, but only if
        # their (signed) difference is < 20%
        if (impute.bool == TRUE && numreplicates == 3) {
            to_impute = which(good & num_missing > 0)
            if (length(to_impute) > 0) {
                present = intensities[to_impute, , drop = FALSE]
                first_value = ifelse(is.na(present[, 1]), present[, 2], present[, 1])
                last_value = ifelse(is.na(present[, 3]), present[, 2], present[, 3])
                present_mean = row_means_na(present)
                consistent = which(100 * (last_value - first_value) / present_mean < 20)
                fill = which(is.na(present), arr.ind = TRUE)
                fill = fill[fill[, 1] %in% consistent, , drop = FALSE]
                present[fill] = present_mean[fill[, 1]]
                intensities[to_impute, ] = present
            }
        }

        meanval = row_means_na(intensities)
        cv = 100 * (row_sds_na(intensities, meanval) / meanval)
        cv[!good] = NA
        list(cv = cv, good = good)
    }

    if (numreplicates > 1) {
        # Calculate the CV of each feature in each sample, then summarize across samples
        curdata = as.matrix(curdata)
        first_rep = seq(1, numsamp, numreplicates)
        cv_mat = matrix(NA_real_, nrow = numfeats, ncol = length(first_rep))
        goodsamps = rep(0, numfeats)
        for (s in seq_along(first_rep)) {
            res = get_sample_cv(curdata[, first_rep[s]:(first_rep[s] + numreplicates - 1), drop = FALSE])
            cv_mat[, s] = res$cv
            goodsamps = goodsamps + res$good
        }
        final_set = row_summary(cv_mat)

        # Default to high CV if no valid samples
        final_set[goodsamps == 0, ] = 200
        final_set = as.data.frame(cbind(final_set, unname(goodsamps)))
        colnames(final_set) = c("min", "first_quartile", "median", "mean", "third_quartile", "max", "numgoodsamples")
        rownames(final_set) = paste("V", seq_len(numfeats), sep = "")

        # Count number of non-zero values per feature
        if (is.na(missingvalue) == TRUE) {
            num_tot_nonzeros = rowSums(!is.na(curdata))
        } else {
            num_tot_nonzeros = rowSums(curdata > missingvalue, na.rm = TRUE)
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