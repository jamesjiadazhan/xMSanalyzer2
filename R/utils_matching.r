# ============================================================================
# Matching features by m/z (internal)
#
# Both tables are sorted by m/z, so the matches of a feature are one continuous range that
# is found by binary search instead of comparing every feature with every other one.
# ============================================================================

# Keep the m/z and retention time columns of a feature table and name them "mz" and "time".
#
# apLCMS tables hold them in columns 1 and 2, XCMS tables in columns 1 and 4. With
# alignment.tool = NA all columns are kept; the first is the m/z and, if time.thresh is
# given, the second is the retention time.
standardize_mz_time = function(data, time.thresh, alignment.tool) {
    if (!is.na(alignment.tool)) {
        if (alignment.tool == "apLCMS") {
            data = data[, c(1, 2)]
            colnames(data) = c("mz", "time")
        } else if (alignment.tool == "XCMS") {
            data = data[, c(1, 4)]
            colnames(data) = c("mz", "time")
        }
        return(data)
    }
    colnames(data)[1] = "mz"
    if (!is.na(time.thresh)) {
        colnames(data)[2] = "time"
    }
    data
}

# Tell the user which columns are used when the alignment tool is not given.
report_generic_columns = function(time.thresh, alignment.tool) {
    if (is.na(alignment.tool)) {
        if (!is.na(time.thresh)) {
            print("Using the 1st column as \"mz\" and 2nd column as \"retention time\"")
        } else {
            print("Using the 1st column as \"mz\"")
        }
    }
}

# For each value of 'query', the range lo..hi of positions in the ascending vector 'mz' with
# abs(mz - query) <= ppm * (query / 1e6). Ranges are empty when hi < lo.
mz_windows = function(query, mz, ppm) {
    n = length(mz)
    tol = ppm * (query / 1000000)
    within = function(i, k) {
        abs(mz[i] - query[k]) <= tol[k]
    }
    lo = findInterval(query - tol, mz, left.open = TRUE) + 1
    hi = findInterval(query + tol, mz)

    # query +/- tol is rounded, so settle the edges with the exact comparison
    repeat {
        k = which(lo > 1)
        k = k[within(lo[k] - 1, k)]
        if (length(k) == 0) break
        lo[k] = lo[k] - 1
    }
    repeat {
        k = which(lo <= hi)
        k = k[!within(lo[k], k)]
        if (length(k) == 0) break
        lo[k] = lo[k] + 1
    }
    repeat {
        k = which(hi < n)
        k = k[within(hi[k] + 1, k)]
        if (length(k) == 0) break
        hi[k] = hi[k] + 1
    }
    repeat {
        k = which(hi >= lo)
        k = k[!within(hi[k], k)]
        if (length(k) == 0) break
        hi[k] = hi[k] - 1
    }
    list(lo = lo, hi = hi)
}

# Chain an ascending m/z vector into groups: neighbours share a group when their m/z windows
# have at least one feature in common. Returns the group number of each feature.
chain_mz_groups = function(mz, ppm) {
    mz = as.vector(mz)
    w = mz_windows(mz, mz, ppm)
    cumsum(c(TRUE, w$lo[-1] > w$hi[-length(mz)]))
}
