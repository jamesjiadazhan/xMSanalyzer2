#' Evaluate Sample Consistency Based on Correlation
#'
#' Calculate Pearson or Spearman correlation coefficients between technical replicates
#' within each biological sample to assess sample quality and consistency.
#'
#' @param curdata Feature alignment output matrix from apLCMS or XCMS with intensities
#' @param numreplicates Number of technical replicates per sample
#' @param alignment.tool Name of the feature alignment tool (e.g., "apLCMS" or "XCMS")
#' @param cormethod Correlation method to use ("pearson" or "spearman"). Default is "pearson"
#' @param missingvalue How missing values are represented (e.g., 0 or NA). Default is 0
#' @param ignore.missing Should missing values be ignored while computing correlation? Default is TRUE
#' @param replace.bad.replicates Should poorly correlated replicates be replaced by the average
#'   of the good ones? When numreplicates > 2 and one replicate has poor correlation (< 0.7)
#'   with others, it is replaced by the mean of good replicates. Default is TRUE
#'
#' @details For each biological sample with at least two technical replicates, this function
#' calculates pairwise correlation coefficients between replicates. Only features with no
#' missing values are used for correlation calculation (when ignore.missing = TRUE).
#' Technical replicates refer to multiple injections from the same biological sample.
#'
#' @return A list containing:
#'   \item{cor.matrix}{Matrix of correlation coefficients with samples as rows and replicate
#'         pairs as columns. For 2 replicates: single mean correlation column. For >2 replicates:
#'         individual pairwise correlations plus mean correlation column.}
#'   \item{feature.table}{Updated feature intensity matrix with bad replicates potentially
#'         replaced by their means (if replace.bad.replicates = TRUE)}
#'
#' @author Karan Uppal <kuppal2@emory.edu>
#'
#' @examples
#' \dontrun{
#' result <- evaluate.Samples(data_matrix, numreplicates = 3, alignment.tool = "apLCMS")
#' cor_matrix <- result$cor.matrix
#' updated_data <- result$feature.table
#' }
#'
#'
#' @export evaluate.Samples
evaluate.Samples = function(curdata, numreplicates, alignment.tool, cormethod = "pearson", missingvalue = 0, ignore.missing = TRUE, replace.bad.replicates = TRUE) {
    
    # Determine the number of metadata columns based on alignment tool
    if (is.na(alignment.tool) == FALSE) {
        if (alignment.tool == "apLCMS") {
            col_end = 4
        } else {
            if (alignment.tool == "XCMS") {
                col_end = 8
            } else {
                stop(paste("Invalid value for alignment.tool. Please use either \"apLCMS\" or \"XCMS\"", sep = ""))
            }
        }
    } else {
        col_end = NA
    }

    # Extract sample names from column headers
    rnames = colnames(curdata)
    if (is.na(col_end) == FALSE) {
        rnames = rnames[-c(1:col_end)]
    }
    # Get only the first replicate name per sample for row names
    rnames = rnames[seq(1, length(rnames), numreplicates)]
    finalmat = {}

    # Extract intensity data (excluding metadata columns)
    if (is.na(col_end) == FALSE) {
        curdata_int = curdata[, -c(1:col_end)]
    } else {
        curdata_int = curdata
    }
    numsamp = dim(curdata_int)[2]
    curdata_int = as.matrix(curdata_int)

    # Convert all data to numeric
    curdata = apply(curdata, 2, as.numeric)

    # Process each sample and calculate correlations between its replicates
    for (samp in seq(1, numsamp, numreplicates))
    {
        # Get the column range for all replicates of current sample
        samp_rep_last = samp + numreplicates - 1
        subdata = curdata_int[, samp:samp_rep_last]

        # Handle missing values by converting to NA if requested
        if (ignore.missing == TRUE) {
            if (is.na(missingvalue) == FALSE) {
                subdata = replace(as.matrix(subdata), which(subdata == missingvalue), NA)
            }
        }
        
        # Calculate correlation matrix between replicates
        rmat = cor(subdata, method = cormethod, use = "pairwise.complete.obs")

        # Extract upper triangle of correlation matrix (unique pairs)
        rmat_upper = rmat[upper.tri(rmat)]

        # Identify well-correlated replicate pairs (threshold: 0.7)
        good_reppairs = which(rmat_upper > 0.7)
        check_bad_rep = length(good_reppairs)

        # Identify poorly correlated replicates
        rmat2 = rmat
        diag(rmat2) = 0
        bad_reppair = apply(rmat2, 2, max)
        num_bad_reps = length(which(bad_reppair < 0.7))

        # Replace bad replicate with mean of good replicates if applicable
        replaced = FALSE
        if (numreplicates > 2) {
            if (num_bad_reps == 1) {
                bad_rep = which(bad_reppair == min(bad_reppair))

                # Replace bad replicate with mean of remaining good replicates
                subdata[, c(bad_rep)] = row_means_na(subdata[, -c(bad_rep), drop = FALSE])
                replaced = TRUE
            }
        }

        # Update the intensity data with corrected replicates if requested
        if (replace.bad.replicates == TRUE) {
            curdata_int[, samp:samp_rep_last] = subdata
            # Recalculate correlation after replacement
            if (replaced == TRUE) {
                rmat = cor(subdata, method = cormethod, use = "pairwise.complete.obs")
                rmat_upper = rmat[upper.tri(rmat)]
            }
        }
        
        # Store correlation results based on number of replicates
        if (numreplicates == 2) {
            finalmat = rbind(finalmat, mean(rmat_upper, na.rm = TRUE))
        } else {
            if (numreplicates > 2) {
                rmat_vec = c(rmat_upper, mean(rmat_upper, na.rm = TRUE))
                finalmat = rbind(finalmat, rmat_vec)
            }
        }
    }
    
    # Generate column names for the correlation matrix
    if (numreplicates == 2) {
        colnames(finalmat) = c(paste(cormethod, "Correlation", sep = ""))
        cnames = "PearsonCorrelation"
    } else {
        if (numreplicates > 2) {
            cnames = {}
            # Create names for all pairwise comparisons
            for (repnum in seq(1, numreplicates - 1, 1))
            {
                for (r1 in seq(repnum + 1, numreplicates, 1))
                {
                    cnames = c(cnames, paste("rep", repnum, "vs", "rep", r1, sep = ""))
                }
            }
            cnames = c(cnames, paste("mean", "Correlation", sep = ""))
        }
    }
    
    # Update feature table with corrected replicate data
    if (replace.bad.replicates == TRUE) {
        if (is.na(col_end) == FALSE) {
            curdata = cbind(curdata[, c(1:col_end)], curdata_int)
        } else {
            curdata = curdata_int
        }
        # Replace any NA values with 0
        curdata = replace(as.matrix(curdata), which(is.na(curdata) == TRUE), 0)
    }

    # Set row and column names for the correlation matrix
    colnames(finalmat) = cnames
    rownames(finalmat) = rnames
    
    # Return both correlation matrix and updated feature table
    return(list("cor.matrix" = finalmat, "feature.table" = curdata))
}