# ============================================================================
# Reading, writing and de-duplicating large feature tables (internal)
#
# Large tables are split into blocks of rows that are handled by parallel workers.
# The values and files are identical to those of read.table() and write.table().
# ============================================================================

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
