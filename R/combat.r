#' Adjust for batch effects with ComBat (parametric empirical Bayes)
#'
#' Self-contained version of the parametric ComBat() from the Bioconductor package sva
#' (Artistic-2.0 license; authors: Jeffrey T. Leek, W. Evan Johnson, Andrew E. Jaffe,
#' John D. Storey and others), reduced to what xMSanalyzer needs.
#'
#' @param dat Matrix of intensities, one row per feature and one column per sample. NA for missing values.
#' @param batch Batch of each sample.
#' @param mod Covariates to preserve, one row (or value) per sample. A constant is ignored.
#'
#' @return Matrix of the same size as dat with the batch effects removed.
#'
#' @references Johnson WE, Li C, Rabinovic A. Adjusting batch effects in microarray expression data
#'   using empirical Bayes methods. Biostatistics 2007;8(1):118-127.
#'
#' @keywords internal
combat_adjust = function(dat, batch, mod = NULL) {
    dat = as.matrix(dat)
    batch = as.factor(batch)

    # Features that do not vary within a batch are left as they are
    zero_rows = lapply(levels(batch), function(b) {
        if (sum(batch == b) > 1) which(apply(dat[, batch == b], 1, function(x) var(x) == 0)) else integer(0)
    })
    zero_rows = Reduce(union, zero_rows)
    keep_rows = setdiff(1:nrow(dat), zero_rows)
    if (length(zero_rows) > 0) {
        cat(sprintf("Found %d genes with uniform expression within a single batch (all zeros); these will not be adjusted for batch.\n", length(zero_rows)))
        dat_orig = dat
        dat = dat[keep_rows, ]
    }

    batches = lapply(levels(batch), function(b) which(batch == b))
    n_batch = length(batches)
    n_batches = sapply(batches, length)
    n_array = sum(n_batches)
    # with a single sample in a batch only the mean can be adjusted
    mean_only = any(n_batches == 1)

    # Design matrix: one column per batch, then the covariates (without constant columns)
    design = cbind(model.matrix(~ -1 + batch), mod)
    design = as.matrix(design[, !apply(design, 2, function(x) all(x == 1))])
    if (qr(design)$rank < ncol(design)) {
        stop("At least one covariate is confounded with batch or with another covariate. Please remove it.")
    }

    # Least squares fit of every feature, using its observed values
    has_na = any(is.na(dat))
    fit_rows = function(y, X) {
        if (!has_na) return(solve(crossprod(X), tcrossprod(t(X), as.matrix(y))))
        apply(y, 1, function(v) {
            ok = !is.na(v)
            solve(crossprod(X[ok, ]), crossprod(X[ok, ], v[ok]))
        })
    }

    # Standardize the features
    B_hat = fit_rows(dat, design)
    grand_mean = crossprod(n_batches / n_array, B_hat[1:n_batch, ])
    residuals = dat - t(design %*% B_hat)
    var_pooled = if (has_na) row_vars_na(residuals) else residuals^2 %*% rep(1 / n_array, n_array)
    ones = t(rep(1, n_array))
    covariates = design
    covariates[, 1:n_batch] = 0
    stand_mean = t(grand_mean) %*% ones + t(covariates %*% B_hat)
    s_data = (dat - stand_mean) / (sqrt(var_pooled) %*% ones)

    # Batch effects on location (gamma) and scale (delta), and their priors
    batch_design = design[, 1:n_batch]
    gamma_hat = fit_rows(s_data, batch_design)
    gamma_bar = rowMeans(gamma_hat)
    t2 = row_vars_na(gamma_hat)

    s_data_orig = s_data
    for (i in 1:n_batch) {
        samples = batches[[i]]
        if (mean_only) {
            gamma_star = (t2[i] * gamma_hat[i, ] + gamma_bar[i]) / (t2[i] + 1)
            delta_star = rep(1, nrow(s_data))
        } else {
            delta_hat = row_vars_na(s_data_orig[, samples])
            m = mean(delta_hat)
            s2 = var(delta_hat)
            adjusted = combat_iterate(s_data_orig[, samples], gamma_hat[i, ], delta_hat, gamma_bar[i], t2[i], (2 * s2 + m^2) / s2, (m * s2 + m^3) / s2)
            gamma_star = adjusted$gamma
            delta_star = adjusted$delta
        }
        s_data[, samples] = (s_data[, samples] - gamma_star) / sqrt(delta_star)
    }

    # Back to the original scale
    result = s_data * (sqrt(var_pooled) %*% ones) + stand_mean
    if (length(zero_rows) > 0) {
        dat_orig[keep_rows, ] = result
        result = dat_orig
    }
    result
}

# Posterior estimates of location and scale for one batch, iterated until they are stable
combat_iterate = function(sdat, g_hat, d_hat, g_bar, t2, a, b, conv = 1e-04) {
    n = rowSums(!is.na(sdat))
    g_old = g_hat
    d_old = d_hat
    change = 1
    while (change > conv) {
        g_new = (t2 * n * g_hat + d_old * g_bar) / (t2 * n + d_old)
        sum2 = rowSums((sdat - g_new)^2, na.rm = TRUE)
        d_new = (0.5 * sum2 + b) / (n / 2 + a - 1)
        change = max(abs(g_new - g_old) / g_old, abs(d_new - d_old) / d_old)
        g_old = g_new
        d_old = d_new
    }
    list(gamma = g_new, delta = d_new)
}

# Variance of every row, ignoring NA (NA with fewer than two values)
row_vars_na = function(m) {
    n = rowSums(!is.na(m))
    v = rowSums((m - rowMeans(m, na.rm = TRUE))^2, na.rm = TRUE) / (n - 1)
    v[n < 2] = NA
    v
}
