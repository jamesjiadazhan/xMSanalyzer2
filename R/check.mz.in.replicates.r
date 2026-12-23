#' Check features present across samples based on replicate detections
#'
#' Identifies features present in at least 'min.samps' samples where, within each
#' qualifying sample, the feature is detected (> 0 intensity) in at least
#' 'min.reps' of its 'num_replicates' technical replicates. Useful for finding
#' rare but consistent features across replicates.
#'
#' @param dataA Numeric matrix of feature intensities (features x samples). Columns should be only samples.
#' @param min.samps Integer, minimum number of samples that must satisfy the replicate rule.
#' @param min.reps Integer, minimum number of within-sample replicates with detected signal (> 0).
#' @param num_replicates Integer, number of replicate injections per sample (e.g., 2 or 3).
#' @return A matrix containing only the features that meet the replicate-based criterion.
#' @author Karan Uppal <kuppal2@emory.edu>
#' @keywords replicates
#' @export
check.mz.in.replicates = function(dataA, min.samps = 2, min.reps = 2, num_replicates = 3) {
    # Alias to a working variable to avoid accidental modification of inputs
    curdata = dataA

    # Compute dimensions of the input matrix
    numfeats = dim(curdata)[1]
    numsamp = dim(curdata)[2]

    # Count, per feature, the samples in which at least 'min.reps' replicates have signal (> 0)
    detected = as.matrix(curdata) > 0
    num.samps.check = rep(0, numfeats)
    for (samp in seq(1, numsamp, num_replicates)) {
        reps = detected[, samp:(samp + num_replicates - 1), drop = FALSE]
        num.samps.check = num.samps.check + (rowSums(reps, na.rm = TRUE) >= min.reps)
    }

    # Subset features that qualify in at least 'min.samps' samples
    final_set = curdata[which(num.samps.check >= min.samps), ]

    # Return the filtered matrix
    return(final_set)
}