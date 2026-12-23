# Internal helpers shared by the performance-critical functions.
#
# They replace per-row R loops and all-against-all comparisons, and are written to
# reproduce the arithmetic of the base R function they stand in for (mean(), sd(),
# summary(), unique(), read.table(), write.table()), so results do not change.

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

# unique() for a data frame with a numeric first column (m/z). Rows can only be duplicates
# if their m/z is duplicated, so only those rows go through the expensive full comparison.
unique_rows = function(x) {
    if (!is.data.frame(x)) {
        return(unique(x))
    }
    candidates = which(duplicated(x[[1]]) | duplicated(x[[1]], fromLast = TRUE))
    if (length(candidates) == 0) {
        return(x)
    }
    dups = candidates[duplicated(x[candidates, , drop = FALSE])]
    if (length(dups) == 0) {
        return(x)
    }
    x[-dups, , drop = FALSE]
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

# Number of forked workers to use for a table of 'nlines' rows. 1 on Windows, which cannot
# fork, and for small tables, where it would not pay off.
fork_workers = function(numnodes, nlines) {
    if (.Platform$OS.type == "windows" || is.na(numnodes) || nlines < 5000) {
        return(1)
    }
    max(1, min(numnodes, 8))
}

# Run fun on each block of rows in forked workers. NULL if any worker failed.
fork_blocks = function(nrows, workers, fun) {
    first = floor(seq(0, nrows, length.out = workers + 1))
    res = suppressWarnings(parallel::mclapply(seq_len(workers), function(w) {
        fun(w, first[w] + 1, first[w + 1])
    }, mc.cores = workers, mc.preschedule = FALSE))
    failed = vapply(res, function(r) is.null(r) || inherits(r, "try-error"), logical(1))
    if (any(failed)) NULL else res
}

# read.table(file, header = TRUE) for large numeric tab-delimited feature tables. Blocks of
# lines are parsed in parallel by read.table itself, so values are identical. Anything that
# is not a plain numeric table falls back to a single read.table call.
read_feature_table = function(file, numnodes = 1) {
    header = scan(file, what = "", sep = "\t", nlines = 1, quiet = TRUE)
    nrows = length(count.fields(file, sep = "\t", comment.char = "")) - 1
    workers = fork_workers(numnodes, nrows)
    if (workers > 1) {
        blocks = fork_blocks(nrows, workers, function(w, from, to) {
            read.table(file, header = FALSE, sep = "\t", skip = from, nrows = to - from + 1, comment.char = "")
        })
        ok = !is.null(blocks) && all(vapply(blocks, function(b) {
            ncol(b) == length(header) && all(vapply(b, function(col) is.numeric(col) || all(is.na(col)), logical(1)))
        }, logical(1)))
        if (ok) {
            res = lapply(seq_along(header), function(k) unlist(lapply(blocks, `[[`, k), use.names = FALSE))
            names(res) = make.names(header, unique = TRUE)
            attr(res, "row.names") = .set_row_names(length(res[[1]]))
            class(res) = "data.frame"
            return(res)
        }
    }
    read.table(file, header = TRUE)
}

# write.table(x, file, sep = "\t", row.names = FALSE) for large tables. Blocks of rows are
# formatted in parallel by write.table itself and concatenated, so the file is identical.
write_feature_table = function(x, file, numnodes = 1) {
    workers = fork_workers(numnodes, nrow(x))
    if (workers > 1) {
        parts = paste(file, ".part", seq_len(workers), sep = "")
        on.exit(unlink(parts))
        done = fork_blocks(nrow(x), workers, function(w, from, to) {
            write.table(x[from:to, , drop = FALSE], file = parts[w], sep = "\t", row.names = FALSE, col.names = (w == 1))
            TRUE
        })
        if (!is.null(done) && all(file.append(parts[1], parts[-1])) && file.rename(parts[1], file)) {
            return(invisible(NULL))
        }
    }
    write.table(x, file = file, sep = "\t", row.names = FALSE)
}
