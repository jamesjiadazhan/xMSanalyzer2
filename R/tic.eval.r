#' Evaluate Total Ion Current (TIC) Across Samples
#'
#' This function calculates and visualizes the Total Ion Current (TIC) for each sample
#' in metabolomics data. TIC is calculated as the sum of all feature intensities
#' for each sample. The function also computes summary statistics (mean and CV) and
#' generates a barplot visualization.
#'
#' @param dataA A numeric matrix or data frame where rows are features (metabolites)
#'   and columns are samples
#' @param outloc Character string specifying the output directory path for results
#'
#' @return No return value. The function creates:
#'   - A barplot visualization of TIC values
#'   - A text file with mean and CV of TIC values
#'   - A text file with TIC values for each individual sample
#'
#' @examples
#' \dontrun{
#' # Example usage
#' data_matrix <- matrix(rnorm(1000), nrow = 100, ncol = 10)
#' tic.eval(data_matrix, outloc = "./results")
#' }
#'
#' @importFrom graphics barplot par
#' @importFrom stats sd
#' @export
tic.eval = function(dataA, outloc) {
    # Create output directory and set working directory
    dir.create(outloc, showWarnings = FALSE)
    setwd(outloc)

    # Calculate Total Ion Current (TIC) for each sample
    # TIC is the sum of all feature intensities per sample
    tic = apply(dataA, 2, function(x) {
        # Replace zeros with NA to exclude them from sum
        x = replace(x, which(x == 0), NA)
        return(sum(x, na.rm = TRUE))
    })

    # Calculate mean TIC across all samples
    mean_tic = mean(tic)

    # Calculate coefficient of variation (CV) of TIC as percentage
    cv_tic = 100 * sd(tic, na.rm = TRUE) / mean(tic, na.rm = TRUE)
    
    # Combine summary statistics into results table
    tic_res = cbind(mean_tic, cv_tic)
    colnames(tic_res) = c("Average_TIC", "CV_TIC")

    # Create plot title with summary statistics
    main_lab = paste("Total TIC using all features\n Average TIC=", round(mean_tic, 2), "\n%CV TIC=", round(cv_tic, 2), sep = "")

    # Set plotting parameters for single plot
    par(mfrow = c(1, 1))
    
    # Generate barplot visualization of TIC values
    barplot(tic, cex.names = 0.4, cex.axis = 1, main = main_lab, col = "brown", cex.main = 0.6)

    # Write summary statistics to file
    write.table(tic_res, "TIC_using_all_features.txt", sep = "\t", quote = F, col.name = T, row.names = F)
    
    # Add names to TIC vector for per-sample output
    names(tic) = c("sample_TIC")
    
    # Write individual sample TIC values to file
    write.table(tic, "TIC_each_sample_using_all_features.txt", sep = "\t", quote = F, col.name = T, row.names = T)

}