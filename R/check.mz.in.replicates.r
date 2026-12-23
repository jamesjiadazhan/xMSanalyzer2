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
#' @importFrom snow makeSOCKcluster stopCluster clusterExport parApply
#' @export
check.mz.in.replicates = function(dataA, min.samps = 2, min.reps = 2, num_replicates = 3) {
    # Alias to a working variable to avoid accidental modification of inputs
    curdata = dataA

    # Compute dimensions of the input matrix
    numfeats = dim(curdata)[1]
    numsamp = dim(curdata)[2]

    # Overview: Create a socket cluster and evaluate the replicate rule in parallel per feature (row)
    cl = makeSOCKcluster(10)

    # Overview: Child function that checks one feature vector across all samples grouped by 'num_replicates'
    check.mz.in.replicates.child = function(curdata, min.samps, min.reps, num_replicates) {
        # Number of sample-columns (replicates included)
        numsamp = length(curdata)

        # Track how many samples satisfy the replicate criterion
        num.samps.check = 0

        # Iterate samples in blocks of 'num_replicates' to gather replicate intensities for each sample
        for (samp in seq(1, numsamp, num_replicates)) {
            # Collect intensities for all replicates of the current sample
            intvec = c()
            for (replicate in 1:num_replicates) {
                i = samp + replicate - 1
                intvec = c(intvec, curdata[i])
            }

            # Check if at least 'min.reps' replicates have detected signal (> 0)
            if (length(which(intvec > 0)) >= min.reps) {
                num.samps.check = num.samps.check + 1
            }
        }

        # Return 1 if the feature qualifies in at least 'min.samps' samples; else 0
        if (num.samps.check >= min.samps) {
            return(1)
        } else {
            return(0)
        }
    }

    # Make the child function available to workers
    clusterExport(cl, "check.mz.in.replicates.child")

    # Overview: Apply the child function to each feature (row) in parallel
    cv.res = parApply(cl, curdata, 1, check.mz.in.replicates.child,
                      min.samps = min.samps, min.reps = min.reps, num_replicates = num_replicates)

    # Always stop the cluster to free resources
    stopCluster(cl)

    # Subset features that met the criterion (cv.res == 1)
    final_set = curdata[which(cv.res == 1), ]

    # Return the filtered matrix
    return(final_set)
}