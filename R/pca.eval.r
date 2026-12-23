#' Perform Principal Component Analysis for Batch Effect Evaluation
#'
#' This function performs PCA on metabolomics data to evaluate potential batch effects.
#' It generates PCA plots showing PC1 vs PC2 and PC2 vs PC3, and calculates the statistical
#' significance of batch effects on principal components using linear regression.
#'
#' @param X A numeric matrix or data frame containing metabolomics data (samples as rows, metabolites as columns)
#' @param samplelabels A factor or character vector indicating batch labels for each sample
#' @param filename Character string specifying the filename prefix for saved outputs (default: NA)
#' @param ncomp Integer specifying the number of principal components to compute (default: 5)
#' @param center Logical indicating whether to center the data (default: TRUE)
#' @param scale Logical indicating whether to scale the data (default: TRUE)
#' @param legendlocation Character string specifying legend location (default: "topright")
#' @param legendcex Numeric specifying legend character expansion factor (default: 0.5)
#' @param outloc Character string specifying output directory path (default: current working directory)
#'
#' @return A list containing PCA results including principal components, explained variance, and related statistics
#'
#' @examples
#' \dontrun{
#' # Example usage
#' pca_result <- pca.eval(data_matrix, batch_labels, filename = "example", ncomp = 5)
#' }
#'
#' @importFrom mixOmics pca plotIndiv
#' @export
pca.eval = function(X, samplelabels, filename = NA, ncomp = 5, center = TRUE, scale = TRUE, legendlocation = "topright", legendcex = 0.5, outloc = getwd()) {
    # Convert input to matrix format
    X = as.matrix(X)
    print("Performing PCA")
    batchlabels = samplelabels

    # Reduce number of components if sample size is small
    if (length(samplelabels) < 10) {
        ncomp = 2
    }
    
    # Perform PCA analysis using mixOmics package
    metabpcaresultlog2allmetabs5pcs = mixOmics::pca(X, ncomp = ncomp, center = center, scale = scale)
    result = metabpcaresultlog2allmetabs5pcs

    # Calculate explained variance percentage for each component
    r1 = 100 * result$explained_variance
    r1 = round(r1, 2)

    # Count samples per batch
    t1 = table(samplelabels)

    # Generate color palette for batches
    # Use predefined colors for few batches, generate colors for many batches
    if (length(t1) < 30) {
        col_vec = c(
            "mediumpurple4", "mediumpurple1", "blueviolet", "darkblue", "blue", "cornflowerblue", "cyan4", "skyblue",
            "darkgreen", "seagreen1", "green", "yellow", "orange", "pink", "coral1", "palevioletred2",
            "red", "saddlebrown", "brown", "brown3", "white", "darkgray", "aliceblue",
            "aquamarine", "aquamarine3", "bisque", "burlywood1", "lavender", "khaki3", "black"
        )
    } else {
        col_vec = topo.colors(length(t1))
    }

    # Create output directory and set working directory
    dir.create(outloc, showWarnings = FALSE)
    setwd(outloc)
    print(paste("Generating PCA plots to evaluate batch-effect in ", filename, " data", sep = ""))

    # Assign colors to each sample based on batch
    col = rep(col_vec[1:length(t1)], t1)

    # Set point size and shape for plotting
    cex = rep(1.5, dim(X)[1])
    pch = rep(15, dim(X)[1])

    # Save PCA results and metadata for reproducibility
    save(result, file = "pcares.Rda")
    save(col, file = "col.Rda")
    save(samplelabels, file = "samplelabels.Rda")

    # Prepare batch labels as data frame for regression analysis
    classlabels_mat = as.data.frame(samplelabels)
    colnames(classlabels_mat) = c("Batch")

    # Perform linear regression to test association between batches and principal components
    # This evaluates whether batch effects are significant in the PCA space
    reg_res = runlmreg(X = t(result$x), Y = classlabels_mat, fdrmethod = "BH", fdrthresh = 0.05)

    # Generate PCA plots with batch effect p-values
    {
        # Create main label with p-values for PC1 and PC2 association with batch
        main_lab = paste("Batch-effect evaluation; \n Batch ~ PC1; p=", round(reg_res[1, 1], 2), "\n Batch ~ PC2; p=", round(reg_res[2, 1], 2), sep = "")

        # Plot PC1 vs PC2 with batch coloring
        pca_res = suppressWarnings(try(plotIndiv(result, col.per.group = unique(col), group = samplelabels, legend = TRUE, ind.names = FALSE, cex.legend = 1, pch = c(21), size.legend = rel(0.8), title = main_lab, size.title = rel(1)), silent = TRUE))

        # Create main label with p-values for PC2 and PC3 association with batch
        main_lab = paste("Batch-effect evaluation; \n Batch ~ PC2; p=", round(reg_res[2, 1], 2), "\n Batch ~ PC3; p=", round(reg_res[3, 1], 2), sep = "")

        # Plot PC2 vs PC3 with batch coloring
        pca_res = suppressWarnings(try(plotIndiv(result, comp = c(2, 3), col.per.group = unique(col), group = samplelabels, legend = TRUE, ind.names = FALSE, cex.legend = 1, pch = c(21), size.legend = rel(0.8), title = main_lab, size.title = rel(1)), silent = TRUE))

        # Fallback plotting method if standard method fails
        if (is(pca_res, "try-error")) {
            pca_res = suppressWarnings(try(plotIndiv(result, col.per.group = unique(col), group = samplelabels, add.legend = TRUE, ind.names = FALSE, pch = c(21), cex = 0.8, main = main_lab), silent = TRUE))
        }
    }
    
    return(result)
}