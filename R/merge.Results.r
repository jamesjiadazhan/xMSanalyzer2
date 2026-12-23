#' Merge results from different parameter settings
#'
#' This function merges features from different parameter settings using a four-step process:
#' 1. Combine features detected at settings P1 and P2 into one list
#' 2. Group features by m/z tolerance (ppm)
#' 3. Sub-group features by retention time tolerance
#' 4. Use paired t-test and correlation tests to compare intensity profiles of redundant features
#'
#' Features with minimum median PID (or median CV for >2 technical replicates) are chosen
#' as representatives of each sub-group. This scheme allows identification of unique features
#' and selection of the most consistent feature as a representative for overlapping features.
#'
#' @param dataA Feature alignment output matrix from apLCMS or XCMS with intensities at parameter settings P1
#' @param dataB Feature alignment output matrix from apLCMS or XCMS with intensities at parameter settings P2
#' @param feat.eval.A Feature evaluations results from evaluate.Features for results at parameter settings P1
#' @param feat.eval.B Feature evaluations results from evaluate.Features for results at parameter settings P2
#' @param max.mz.diff +/- m/z tolerance in ppm for feature matching (default: 15)
#' @param max.rt.diff Retention time tolerance for feature matching (default: 300)
#' @param merge.eval.pvalue Threshold for defining significance level of the paired t-test or Pearson correlation
#'   during the merge stage. Used to determine whether two features with same m/z and retention time have
#'   identical intensity profiles (default: 0.05)
#' @param mergecorthresh Correlation threshold to be used during the merge stage to determine whether two
#'   features with same m/z and retention time have identical intensity profiles (default: 0.7)
#' @param alignment.tool Name of the feature alignment tool: "apLCMS" or "XCMS" (default: "apLCMS")
#' @param numnodes Number of parallel workers to use (default: 1)
#' @param mult.test.cor Should Bonferroni multiple testing correction method be applied for comparing
#'   intensities of overlapping m/z? (default: FALSE)
#' @param missingvalue How are missing values represented, e.g., 0 or NA (default: 0)
#'
#' @return Returns a matrix with columns of unique m/z values, elution times, and signal strengths
#'   in each spectrum after merging results
#'
#' @author Karan Uppal <kuppal2@emory.edu>
#'
#' @keywords merge
#'
#' @usage
#'   merge.Results(dataA, dataB, feat.eval.A, feat.eval.B, max.mz.diff = 15, max.rt.diff = 300,
#'   merge.eval.pvalue = 0.05, alignment.tool = "apLCMS", numnodes = 1, mult.test.cor = FALSE,
#'   mergecorthresh = 0.7, missingvalue = 0)
#' @export merge.Results
merge.Results = function(
    dataA, dataB, feat.eval.A, feat.eval.B, max.mz.diff = 15, max.rt.diff = 300, 
    merge.eval.pvalue = 0.05, alignment.tool = "apLCMS", numnodes = 1, 
    mult.test.cor = FALSE, mergecorthresh = 0.7, missingvalue = 0) {

    # Sort input data by m/z for both datasets and their evaluations
    dataA = dataA[order(dataA$mz), ]
    dataB = dataB[order(dataB$mz), ]
    feat.eval.A = feat.eval.A[order(feat.eval.A$mz), ]
    feat.eval.B = feat.eval.B[order(feat.eval.B$mz), ]

    # Combine datasets based on alignment tool type
    if (alignment.tool == "apLCMS") {
        sample.col.start = 5

        # Merge feature data with their evaluations
        dataA = cbind(dataA, feat.eval.A[, c(sample.col.start:(dim(feat.eval.A)[2]))])
        dataB = cbind(dataB, feat.eval.B[, c(sample.col.start:(dim(feat.eval.B)[2]))])
        if (identical(dataA, dataB)) {
            curdata = unique_rows(dataA)
        } else {
            curdata = unique_rows(rbind(dataA, dataB))
        }
        curdata = as.data.frame(curdata[order(curdata$mz), ])

        # Count peaks per feature
        npeaks = unname(rowSums(curdata[, sample.col.start:(dim(curdata)[2] - 8)] > 0, na.rm = TRUE))
        curdata = cbind(curdata[, c(1:4)], npeaks, curdata[, sample.col.start:dim(curdata)[2]])
        sample.col.start = 6
    } else if (alignment.tool == "XCMS") {
        sample.col.start = 9

        # Standardize column names for XCMS format
        cnames = colnames(dataA)
        cnames[1] = "mz"
        cnames[4] = "time"
        colnames(dataA) = cnames
        colnames(dataB) = cnames

        # Merge feature data with their evaluations
        dataA = cbind(dataA, feat.eval.A[, c(sample.col.start:(dim(feat.eval.A)[2]))])
        dataB = cbind(dataB, feat.eval.B[, c(sample.col.start:(dim(feat.eval.B)[2]))])
        curdata = rbind(dataA, dataB)

        curdata = as.data.frame(curdata[order(curdata$mz), ])
        curdata[, dim(curdata)[2]] = 1
        curdata = unique_rows(curdata)
    } else {
        stop(paste("Invalid value for alignment.tool. Please use either \"apLCMS\" or \"XCMS\"", sep = ""))
    }

    # From here on the features are rows of one numeric matrix
    curdata = as.matrix(curdata)
    end_ind = dim(curdata)[2] - 9

    # First merge step. Features are processed in blocks separated by gaps of more than
    # 500 ppm; a block with a single feature is passed on as it is.
    mz_blocks = chain_mz_groups(curdata[, "mz"], 500)
    final.res = merge_redundant_features(curdata, mz_blocks,
        max.mz.diff = max.mz.diff, max.rt.diff = max.rt.diff,
        merge.eval.pvalue = merge.eval.pvalue, mult.test.cor = mult.test.cor,
        mergecorthresh = mergecorthresh, sample.cols = sample.col.start:end_ind,
        missingvalue = missingvalue, numnodes = numnodes
    )
    final.res = final.res[order(final.res[, "mz"]), , drop = FALSE]

    # Secondary merge step: features correlated with another feature of similar m/z and
    # retention time go through the merge once more, now as a single block
    correlated = has_correlated_neighbor(final.res, sample.col.start:end_ind, max.mz.diff)
    if (any(correlated)) {
        final.res2 = merge_redundant_features(final.res[correlated, , drop = FALSE], rep(1, sum(correlated)),
            max.mz.diff = max.mz.diff, max.rt.diff = max.rt.diff,
            merge.eval.pvalue = merge.eval.pvalue, mult.test.cor = mult.test.cor,
            mergecorthresh = mergecorthresh, sample.cols = sample.col.start:end_ind,
            missingvalue = missingvalue, numnodes = numnodes
        )
        final.res = rbind(final.res2, final.res[!correlated, , drop = FALSE])
        final.res = final.res[order(final.res[, "mz"]), , drop = FALSE]
    }

    # Replace NA values with the specified missing value representation
    if (is.na(missingvalue) == FALSE) {
        final.res[is.na(final.res)] = missingvalue
    }

    final.res = unique_rows(as.data.frame(final.res))

    print("dim of final res")
    print(dim(final.res))

    return(final.res)
}

# Merge redundant features within groups of similar m/z.
#
# 'features' is a numeric matrix sorted by m/z (rows: features) and 'blocks' numbers its
# independent blocks of features. Within a block, features are grouped by m/z tolerance.
# Within a group, features are visited by decreasing Qscore; each is compared with the
# features of similar retention time, and the best representative is kept. Returns the
# selected rows.
merge_redundant_features = function(
    features, blocks, max.mz.diff, max.rt.diff, merge.eval.pvalue, mult.test.cor,
    mergecorthresh, sample.cols, missingvalue, numnodes = 1) {

    # Replace missing values with NA, except in blocks with a single feature
    block_size = tabulate(blocks)[blocks]
    if (is.na(missingvalue) == FALSE) {
        features[which(features == missingvalue & block_size > 1)] = NA
    }

    # STEP 1: Group features by m/z with user-defined tolerance
    groups = chain_mz_groups(features[, "mz"], max.mz.diff)
    groups = cumsum(c(TRUE, diff(groups) != 0 | diff(blocks) != 0))
    group_size = tabulate(groups)

    # Significance threshold per block, corrected for the number of comparisons if requested
    pvalue_thresh = rep(merge.eval.pvalue, max(blocks))
    if (mult.test.cor == TRUE) {
        group_block = blocks[!duplicated(groups)]
        num_comparisons = rowsum((group_size * (group_size - 1)) / 2, group_block)
        pvalue_thresh[as.numeric(rownames(num_comparisons))] = merge.eval.pvalue / num_comparisons[, 1]
    }

    # STEP 2: Within each group, compare features of similar retention time. Only groups with
    # several features need work; they are visited by decreasing Qscore.
    ord = order(groups, -features[, "Qscore"])
    ord = ord[group_size[groups[ord]] > 1]
    members = split(ord, groups[ord])
    if (length(members) == 0) {
        return(features)
    }

    # Largest value of each feature, used to weight its Qscore
    max_value = row_max_na(features[ord, , drop = FALSE])
    weights = numeric(nrow(features))
    weights[ord] = log((max_value + 1), 10) + 0.001

    merge_group = function(rows) {
        select_representatives(
            time = features[rows, "time"], qscore = features[rows, "Qscore"], weight = weights[rows],
            intensities = t(features[rows, sample.cols, drop = FALSE]),
            max.rt.diff = max.rt.diff, merge.eval.pvalue = merge.eval.pvalue,
            pvalue_thresh = pvalue_thresh[blocks[rows[1]]], mergecorthresh = mergecorthresh
        )
    }

    # Largest groups first, so the work is spread evenly over the workers
    workers = min(fork_workers(numnodes, length(ord)), length(members))
    selected = NULL
    if (workers > 1) {
        by_size = order(lengths(members), decreasing = TRUE)
        shares = split(by_size, rep_len(seq_len(workers), length(by_size)))
        res = fork_blocks(workers, workers, function(w, from, to) lapply(members[shares[[w]]], merge_group))
        if (!is.null(res)) {
            selected = vector("list", length(members))
            selected[unlist(shares)] = unlist(res, recursive = FALSE)
        }
    }
    if (is.null(selected)) {
        selected = lapply(members, merge_group)
    }

    # Single features are kept; the others are replaced by their group's representatives
    keep = split(seq_len(nrow(features)), groups)
    keep[as.integer(names(members))] = Map(function(rows, sel) rows[sel], members, selected)
    features[unlist(keep, use.names = FALSE), , drop = FALSE]
}

# Choose the representatives of one m/z group. Features are ordered by decreasing Qscore;
# 'intensities' has one column per feature. Returns their positions in the order selected.
select_representatives = function(
    time, qscore, weight, intensities, max.rt.diff, merge.eval.pvalue, pvalue_thresh, mergecorthresh) {

    selected = integer(0)
    used = logical(length(time))
    last_matches = integer(0)

    for (d in seq_along(time)) {
        if (used[d] || d %in% last_matches) {
            next
        }

        # Find features with similar retention time
        diff_rt = abs(time - time[d])
        candidates = which(diff_rt <= max.rt.diff)

        if (length(candidates) > 1) {
            # Identify features with similar intensity profiles
            score = compare_intensities(intensities, d, candidates, diff_rt[candidates], merge.eval.pvalue, mergecorthresh)
            same = candidates[which(score > pvalue_thresh)]
            last_matches = same

            if (!any(used[same])) {
                used[same] = TRUE
                if (length(same) > 1) {
                    # Weight Qscore by relative intensity and keep the best feature
                    weighted = qscore[same] * (weight[same] / max(weight[same], na.rm = TRUE))
                    best = which(weighted == suppressWarnings(max(weighted, na.rm = TRUE)))[1]
                    if (!is.na(best)) {
                        selected = c(selected, same[best])
                        # 'best' is a position among the matches, but has always been marked as
                        # a position in the whole group. Kept, as it affects which features remain.
                        used[best] = TRUE
                    }
                } else {
                    selected = c(selected, d)
                    used[d] = TRUE
                }
                next
            }
        }

        selected = c(selected, d)
        used[d] = TRUE
    }
    selected
}

# Compare the intensity profile of feature 'd' with those of 'candidates' (columns of
# 'intensities'). Returns 1 for identical profiles, otherwise 0 or the t-test p-value.
#
# Profiles are identical if retention times differ by < 2, if any intensity is shared, if the
# mean intensities are similar, or if the Spearman or Pearson correlation reaches the threshold.
# Otherwise, for retention time differences up to 30, a non-significant t-test is sufficient.
compare_intensities = function(intensities, d, candidates, diff_rt, merge.eval.pvalue, mergecorthresh) {
    score = rep(1, length(candidates))
    test = which(diff_rt >= 2)
    if (length(test) == 0) {
        return(score)
    }

    y = intensities[, d]
    x_all = intensities[!is.na(y), candidates[test], drop = FALSE]
    y = y[!is.na(y)]

    # Different profiles: enough common samples, no shared intensity, different mean intensities
    present = !is.na(x_all)
    num_common = colSums(present)
    shared = colSums(abs(x_all - y) < 0.5, na.rm = TRUE)
    y_all = matrix(y, nrow = length(y), ncol = length(test))
    y_all[!present] = NA
    mean_x = colMeans(x_all + 1, na.rm = TRUE)
    mean_y = colMeans(y_all + 1, na.rm = TRUE)
    differs = which(num_common > 1 & shared < 1 & abs(log2(mean_x / mean_y)) > 0.1)

    for (k in differs) {
        ok = present[, k]
        x = x_all[ok, k]
        y_ok = y[ok]
        rt = diff_rt[test[k]]

        if (length(x) > 2) {
            # A constant profile has no correlation (NA) and counts as uncorrelated
            if (isTRUE(suppressWarnings(cor(x, y_ok)) >= mergecorthresh) ||
                isTRUE(suppressWarnings(cor(rank(x), rank(y_ok))) >= mergecorthresh)) {
                next
            }
            # For large RT differences, high correlation is required
            if (rt > 30) {
                score[test[k]] = 0
                next
            }
        }

        pval = max_ttest_pvalue(x, y_ok)
        if (length(x) <= 2 || pval < merge.eval.pvalue) {
            score[test[k]] = pval
        }
    }
    score
}

# Larger p-value of the paired t-test and the Welch t-test, as computed by t.test().
# 0 if the differences are essentially constant, where t.test() stops with an error.
max_ttest_pvalue = function(x, y) {
    n = length(x)
    paired_diff = x - y
    mean_diff = mean(paired_diff)
    stderr = sqrt(var(paired_diff) / n)
    if (stderr < 10 * .Machine$double.eps * abs(mean_diff)) {
        return(0)
    }
    paired = 2 * pt(-abs(mean_diff / stderr), n - 1)

    stderr_x = sqrt(var(x) / n)
    stderr_y = sqrt(var(y) / n)
    stderr = sqrt(stderr_x^2 + stderr_y^2)
    df = stderr^4 / (stderr_x^4 / (n - 1) + stderr_y^4 / (n - 1))
    welch = 2 * pt(-abs((mean(x) - mean(y)) / stderr), df)

    max(replace(c(paired, welch), is.na(c(paired, welch)), 1))
}

# TRUE for each feature that has another feature within max.mz.diff ppm and 90 s whose
# pairwise complete Pearson correlation with it is at least 0.7. Correlations are only
# calculated for those neighbours rather than for all pairs of features.
has_correlated_neighbor = function(features, sample.cols, max.mz.diff) {
    n = nrow(features)
    mz = features[, 1]
    rt = features[, 2]

    # Candidate pairs i < j; the window is slightly wide and the exact criteria follow
    w = mz_windows(mz, mz, max.mz.diff * 1.001)
    num = pmax(w$hi - seq_len(n), 0)
    i = rep(seq_len(n), num)
    j = sequence(num, from = seq_len(n) + 1)
    near = which(abs(rt[i] - rt[j]) < 90)
    i = i[near]
    j = j[near]
    near_i = 10^6 * abs(mz[i] - mz[j]) / mz[i] < max.mz.diff
    near_j = 10^6 * abs(mz[j] - mz[i]) / mz[j] < max.mz.diff

    result = logical(n)
    intensities = t(features[, sample.cols, drop = FALSE])
    for (chunk in split(seq_along(i), ceiling(seq_along(i) / 5000))) {
        correlated = pairwise_cor(intensities, i[chunk], j[chunk]) >= 0.7
        result[i[chunk][which(correlated & near_i[chunk])]] = TRUE
        result[j[chunk][which(correlated & near_j[chunk])]] = TRUE
    }
    result
}

# Pearson correlation of column a[k] with column b[k] of 'm' for every k, using the rows
# present in both. NA if either is constant.
pairwise_cor = function(m, a, b) {
    x = m[, a, drop = FALSE]
    y = m[, b, drop = FALSE]
    absent = is.na(x) | is.na(y)
    x[absent] = NA
    y[absent] = NA
    x = x - rep(colMeans(x, na.rm = TRUE), each = nrow(m))
    y = y - rep(colMeans(y, na.rm = TRUE), each = nrow(m))
    r = colSums(x * y, na.rm = TRUE) / sqrt(colSums(x^2, na.rm = TRUE) * colSums(y^2, na.rm = TRUE))

    # Settle values at the threshold, and nearly constant profiles, with cor() itself
    for (k in which(is.na(r) | abs(r - 0.7) < 1e-9)) {
        ok = !absent[, k]
        r[k] = if (sum(ok) > 1) suppressWarnings(cor(m[ok, a[k]], m[ok, b[k]])) else NA
    }
    r
}
