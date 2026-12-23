#' Build a design matrix for linear modeling with batch and covariate effects
#'
#' Creates a design matrix from sample information with batch effects and additional
#' covariates. Assumes first two columns are metadata (e.g., SampleID and Class),
#' with Batch column and optional additional covariate columns. Uses indicator/dummy
#' variable encoding for categorical variables.
#'
#' @param saminfo Data frame with sample information. Must contain a 'Batch' column
#'   and optionally additional covariate columns. First two columns are assumed to be
#'   sample identifiers and class labels.
#' @return A design matrix (indicator variables) for use in linear modeling functions.
#' @export
design.mat = function(saminfo) {
    # Find the Batch column index
    tmp = which(colnames(saminfo) == 'Batch')
    
    # Convert Batch column to factor and report number of batches
    tmp1 = as.factor(saminfo[, tmp])
    cat("Found", nlevels(tmp1), 'batches\n')

    # Overview: Nested helper function to create indicator variables for categorical factors
    # Takes a factor vector and creates indicator/dummy variables for each level
    build.design = function(vec, des = NULL, start = 2) {
        # Create matrix with one column per level (starting from 'start' index)
        tmp = matrix(0, length(vec), nlevels(vec) - start + 1)
        
        # Create indicator variables: each column corresponds to one factor level
        for (i in 1:ncol(tmp)) {
            tmp[, i] = vec == levels(vec)[i + start - 1]
        }
        
        # Bind with existing design matrix (if provided)
        cbind(des, tmp)
    }

    # Build initial design matrix for Batch effect (using all levels)
    design = build.design(tmp1, start = 1)
    
    # Determine number of additional covariates (excluding first 2 columns and Batch column)
    ncov = ncol(as.matrix(saminfo[, -c(1:2, tmp)]))
    cat("Found", ncov, 'covariate(s)\n')
    
    # Overview: Add indicator variables for each additional covariate
    if (ncov > 0) {
        for (j in 1:ncov) {
            # Convert covariate to factor and add to design matrix
            tmp1 = as.factor(as.matrix(saminfo[, -c(1:2, tmp)])[, j])
            design = build.design(tmp1, des = design)
        }
    }
    
    # Return the complete design matrix
    design
}