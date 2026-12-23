# ============================================================================
# Repeated plots and tables of the quality reports (internal)
#
# Used by xMSwrapper.apLCMS for all samples and for the QC samples, before and after
# batch correction. Each function draws on the PDF that is currently open.
# ============================================================================

# Total ion intensity of each sample as a bar plot. The mean and the CV (%) are added to the
# title. Returns the CV.
plot_total_ion_intensity = function(intensities, title) {
    total = apply(intensities, 2, function(x) {
        x = replace(x, which(x == 0), NA)
        return(sum(x, na.rm = TRUE))
    })
    cv = 100 * sd(total, na.rm = TRUE) / mean(total, na.rm = TRUE)
    title = paste(title, "\nmean=", round(mean(total), 2), "\n%CV total ion intensity=", round(cv, 2), sep = "")

    par(mfrow = c(1, 1))
    barplot(total, cex.names = 0.4, cex.axis = 1, main = title, col = "brown", cex.main = 0.6)
    invisible(cv)
}

# Intensity of all features against retention time, one colored line per sample.
plot_intensity_vs_time = function(time, intensities, labels, title) {
    num_samples = ncol(intensities)
    colors = rainbow(num_samples)
    xlim = range(sapply(seq_len(num_samples), function(k) range(time)))
    ylim = range(sapply(seq_len(num_samples), function(k) range(intensities[, k])))

    plot(0, 0, type = "n", xlim = xlim, ylim = ylim, main = title, xlab = "Retention Time", ylab = "Intensity")
    by_time = order(time)
    for (k in seq_len(num_samples)) {
        points(time[by_time], intensities[by_time, k], col = colors[k], pch = 15, type = "l")
    }
    legend("topleft", paste(labels), col = colors, lty = seq_len(num_samples), pch = rep(15, num_samples), cex = 0.3)
}

# Turn the pairwise correlations of evaluate.Samples(), a single row, into the upper triangle
# of a square matrix. The lower triangle is NA, so that it stays white in the heatmap.
pairwise_to_matrix = function(correlations, num_samples) {
    m = matrix(0, nrow = num_samples, ncol = num_samples)
    diag(m) = 1
    used = 0
    for (k in 1:(num_samples - 1)) {
        m[k, c((k + 1):num_samples)] = correlations[, (used + 1):(used + num_samples - k)]
        used = used + num_samples - k
    }
    m[lower.tri(m)] = NA
    m
}
