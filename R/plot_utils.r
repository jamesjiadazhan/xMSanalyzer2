# Internal plotting helpers. Heatmaps and PCA plots use ggplot2; the Venn diagram uses base graphics
# so that it fits in the multi-panel pages of the quality reports.

# Count the members of two sets. x has one 0/1 column per set.
venn_counts = function(x) {
    x = as.matrix(x) != 0
    groups = cbind(c(0, 0, 1, 1), c(0, 1, 0, 1))
    colnames(groups) = colnames(x)
    rownames(groups) = 1:4
    counts = apply(groups, 1, function(g) sum(x[, 1] == g[1] & x[, 2] == g[2]))
    structure(cbind(groups, Counts = as.vector(counts)), class = "VennCounts")
}

# Draw a two-set Venn diagram from the table made by venn_counts()
plot_venn = function(counts, main = "", circle.col = NULL, counts.col = "black", cex.main = 1.2) {
    old_mar = par("mar")
    on.exit(par(mar = old_mar))
    par(mar = rep(1, 4))
    plot(0, 0, type = "n", xlim = c(-4, 4), ylim = c(-4, 4), xlab = "", ylab = "", axes = FALSE, main = main, cex.main = cex.main)

    theta = 2 * pi * (0:360) / 360
    border = if (is.null(circle.col)) "black" else circle.col
    fill = if (is.null(circle.col)) NA else adjustcolor(circle.col, alpha.f = 0.06)
    for (side in c(-1, 1)) {
        polygon(side + 1.5 * cos(theta), 1.5 * sin(theta), border = border, col = fill)
    }
    text(c(-1.2, 1.2), 1.8, colnames(counts)[1:2], cex = 1.5)
    rect(-3, -2.5, 3, 2.5)
    # rows of counts: in neither set, only in the second, only in the first, in both
    text(c(2.3, 1.5, -1.5, 0), c(-2.1, 0.1, 0.1, 0.1), counts[, "Counts"], cex = 1.5, col = counts.col)
    invisible(NULL)
}

# Heatmap of a correlation matrix, first row at the top. Missing values are left white.
plot_correlation_heatmap = function(m, main) {
    m = as.matrix(m)
    labels = function(x, n) if (is.null(x)) as.character(seq_len(n)) else x
    d = data.frame(row = rep(seq_len(nrow(m)), ncol(m)), col = rep(seq_len(ncol(m)), each = nrow(m)), r = as.vector(m))
    limits = range(m, na.rm = TRUE)
    if (limits[1] < 0) limits = c(-1, 1) * max(abs(limits))
    # blue (low) to red (high): the ColorBrewer "RdBu" palette, reversed
    colors = c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#D1E5F0", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B", "#67001F")
    text_size = max(1, min(8.4, 500 / max(dim(m))))

    p = ggplot2::ggplot(d, ggplot2::aes(x = .data[["col"]], y = .data[["row"]], fill = .data[["r"]])) +
        ggplot2::geom_raster() +
        ggplot2::scale_fill_gradientn(colors = colors, limits = limits, na.value = "white", name = "Correlation") +
        ggplot2::scale_x_continuous(breaks = seq_len(ncol(m)), labels = labels(colnames(m), ncol(m)), expand = c(0, 0)) +
        ggplot2::scale_y_reverse(breaks = seq_len(nrow(m)), labels = labels(rownames(m), nrow(m)), expand = c(0, 0), position = "right") +
        ggplot2::labs(x = NULL, y = NULL, title = main) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
            axis.text = ggplot2::element_text(size = text_size),
            axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
            panel.grid = ggplot2::element_blank(),
            legend.position = "left"
        )
    print(p)
    invisible(NULL)
}

# Scatter plot of two principal components, colored by group. colors follow the order of the group levels.
plot_pca_scores = function(pca, comp, group, colors, main) {
    group = factor(group)
    explained = round(100 * pca$sdev^2 / sum(pca$sdev^2))
    axis_label = function(i) paste("PC", i, ": ", explained[i], "% expl. var", sep = "")
    d = data.frame(x = pca$x[, comp[1]], y = pca$x[, comp[2]], group = group)

    p = ggplot2::ggplot(d, ggplot2::aes(x = .data[["x"]], y = .data[["y"]], color = .data[["group"]])) +
        ggplot2::geom_point(shape = 21, size = 3, stroke = 1) +
        ggplot2::scale_color_manual(values = setNames(colors, levels(group)), name = "Legend") +
        ggplot2::labs(x = axis_label(comp[1]), y = axis_label(comp[2]), title = main) +
        ggplot2::theme_bw() +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5), panel.grid = ggplot2::element_blank())
    print(p)
    invisible(NULL)
}
