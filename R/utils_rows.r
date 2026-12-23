# ============================================================================
# Row statistics (internal)
#
# Fast replacements for apply(m, 1, ...). They reproduce the arithmetic of the base R
# function they stand in for, so results do not change.
# ============================================================================

# Row means, ignoring NAs. Two passes, like mean().
row_means_na = function(m) {
    n = rowSums(!is.na(m))
    s = rowSums(m, na.rm = TRUE) / n
    s + rowSums(m - s, na.rm = TRUE) / n
}

# Row standard deviations, ignoring NAs. 'center' is row_means_na(m).
row_sds_na = function(m, center = row_means_na(m)) {
    sqrt(rowSums((m - center)^2, na.rm = TRUE) / (rowSums(!is.na(m)) - 1))
}

# Row maxima, ignoring NAs. Rows that are entirely NA give -Inf, like max(na.rm = TRUE).
row_max_na = function(m) {
    m = as.matrix(m)
    res = rep(-Inf, nrow(m))
    for (k in seq_len(ncol(m))) {
        res = pmax(res, m[, k], na.rm = TRUE)
    }
    names(res) = rownames(m)
    res
}

# Sort every row, NAs last. Returns the transpose: one column per input row.
sort_rows = function(m) {
    ord = order(rep(seq_len(nrow(m)), ncol(m)), as.vector(m), na.last = TRUE, method = "radix")
    matrix(m[ord], nrow = ncol(m), ncol = nrow(m))
}

# summary() of every row, ignoring NAs: min, 1st quartile, median, mean, 3rd quartile, max.
row_summary = function(m) {
    n = rowSums(!is.na(m))
    sorted = sort_rows(m)
    offset = (seq_len(nrow(m)) - 1) * ncol(m)

    # Same interpolation as quantile(type = 7)
    quantile_at = function(prob) {
        index = 1 + pmax(n - 1, 0) * prob
        lo = floor(index)
        q = sorted[offset + lo]
        upper = sorted[offset + ceiling(index)]
        i = which(!is.na(q) & index > lo & upper != q)
        h = (index - lo)[i]
        q[i] = (1 - h) * q[i] + h * upper[i]
        q
    }

    cbind(quantile_at(0), quantile_at(0.25), quantile_at(0.5), row_means_na(m), quantile_at(0.75), quantile_at(1))
}
