#' Perform Linear Regression Analysis with Multiple Testing Correction
#'
#' This function performs linear regression analysis on each row of data matrix X
#' with respect to response variables Y. It supports multiple FDR correction methods
#' and returns p-values, coefficient estimates, standard errors, and test statistics.
#'
#' @param X A numeric matrix or data frame where rows are features (e.g., metabolites)
#'   and columns are samples
#' @param Y A data frame containing response variables (e.g., batch labels, conditions)
#' @param fdrmethod Character string specifying FDR correction method.
#'   Options: "BH" (Benjamini-Hochberg), "ST" (Storey's q-value), "Strimmer",
#'   "none", "BY" (Benjamini-Yekutieli), or "bonferroni" (default: "BH")
#' @param fdrthresh Numeric threshold for FDR-adjusted p-values (default: 0.05)
#' @param pvalue.thresh Numeric threshold for raw p-values (default: 0.05)
#'
#' @return A data frame containing p-values, coefficient estimates, standard errors,
#'   and test statistics for each feature and response variable combination
#'
#' @examples
#' \dontrun{
#' # Example usage
#' data_matrix <- matrix(rnorm(1000), nrow = 100, ncol = 10)
#' batch_labels <- data.frame(Batch = factor(rep(c("A", "B"), each = 5)))
#' results <- runlmreg(data_matrix, batch_labels, fdrmethod = "BH")
#' }
#'
#' @importFrom stats lm glm summary binomial
#' @export
runlmreg = function(X, Y, fdrmethod = "BH", fdrthresh = 0.05, pvalue.thresh = 0.05) {
    # Store data matrices
    data_m_fc = X
    classlabels_response_mat = Y
    data_m_fc_withfeats = X
    logistic_reg = FALSE
    rm(X)
    fileheader = "lmreg"

    # Perform regression analysis on each row of data
    # This applies linear regression to each feature (row) independently
    res1 = apply(data_m_fc, 1, function(x) {
        xvec = x

        # Convert response variables to numeric format
        if (dim(classlabels_response_mat)[2] > 1) {
            for (cnum in 2:dim(classlabels_response_mat)[2]) {
                classlabels_response_mat[, cnum] = as.numeric(classlabels_response_mat[, cnum])
            }
        } else {
            classlabels_response_mat[, 1] = as.numeric(classlabels_response_mat[, 1])
        }

        # Combine feature values with response variables for regression
        data_mat_anova = cbind(xvec, classlabels_response_mat)

        # Rename first column to "Response" for clarity
        cnames = colnames(data_mat_anova)
        cnames[1] = "Response"
        colnames(data_mat_anova) = cnames

        # Internal function to perform regression and extract statistics
        diffexplmreg = function(dataA, logistic_reg = FALSE) {
            dataA = as.data.frame(dataA)

            # Support for logistic regression if needed
            if (logistic_reg == TRUE) {
                cnames1 = colnames(dataA)
                cnames1[2] = "Class"
                colnames(dataA) = cnames1

                # Convert class labels to binary (0/1) for logistic regression
                labels_1 = levels(as.factor(dataA$Class))
                dataA$Class = replace(dataA$Class, which(dataA$Class == labels_1[1]), 0)
                dataA$Class = replace(dataA$Class, which(dataA$Class == labels_1[2]), 1)

                # Fit logistic regression model
                a1 = glm(dataA$Class ~ ., family = binomial(logit), data = dataA)
            } else {
                # Fit linear regression model
                a1 = lm(dataA$Response ~ ., data = dataA)
            }
            
            # Extract model summary statistics
            s1 = summary(a1)

            # Calculate adjusted R-squared for linear regression
            if (logistic_reg == FALSE) {
                r2 = s1$adj.r.squared
            } else {
                r2 = NA
            }
            
            # Extract coefficient table
            s1 = s1$coefficients
            # Remove intercept row
            s1 = s1[-c(1), ]

            # Transpose if single predictor to maintain consistent structure
            if (dim(dataA)[2] < 3) {
                s1 = t(s1)
            }

            # Calculate 95% confidence intervals (normal approximation)
            confint_lower = s1[, 1] - (1.96 * s1[, 2])
            confint_upper = s1[, 1] + (1.96 * s1[, 2])

            # Return regression statistics
            return(list("mainpvalues" = s1[, 4], "estimates" = s1[, 1], "statistic" = s1[, 3], "stderr" = s1[, 2], "r2" = r2, "confint" = c(confint_lower, confint_upper)))
        }

        # Run regression analysis
        anova_res = diffexplmreg(dataA = data_mat_anova, logistic_reg)

        return(anova_res)
    })

    # Initialize matrices to store results
    main_pval_mat = {}
    posthoc_pval_mat = {}
    pvalues = {}
    all_inf_mat = {}

    # Extract and organize results from regression analysis
    for (i in 1:length(res1)) {
        main_pval_mat = rbind(main_pval_mat, res1[[i]]$mainpvalues)
        # Extract first p-value (primary effect)
        pvalues = c(pvalues, res1[[i]]$mainpvalues[1])

        # Combine p-values, estimates, standard errors, and test statistics
        cur_pvals = t(res1[[i]]$mainpvalues)
        cur_est = t(res1[[i]]$estimates)
        cur_stderr = t(res1[[i]]$stderr)
        cur_tstat = t(res1[[i]]$statistic)
        cur_res = cbind(cur_pvals, cur_est, cur_stderr, cur_tstat)

        all_inf_mat = rbind(all_inf_mat, cur_res)
    }
    
    # Apply multiple testing correction based on specified method
    if (fdrmethod == "BH") {
        fdr_adjust_pvalue = p.adjust(pvalues, method = "BH")
    } else {
        if (fdrmethod == "ST") {
            # Storey's q-value method
            if (!requireNamespace("qvalue", quietly = TRUE)) stop("fdrmethod \"ST\" needs the Bioconductor package qvalue.")
            fdr_adjust_pvalue = qvalue::qvalue(pvalues)
            fdr_adjust_pvalue = fdr_adjust_pvalue$qvalues
        } else {
            if (fdrmethod == "Strimmer") {
                # Strimmer's method using fdrtool
                if (!requireNamespace("fdrtool", quietly = TRUE)) stop("fdrmethod \"Strimmer\" needs the CRAN package fdrtool.")
                pdf("fdrtool.pdf")
                fdr_adjust_pvalue = fdrtool::fdrtool(as.vector(pvalues), statistic = "pvalue", verbose = FALSE)
                fdr_adjust_pvalue = fdr_adjust_pvalue$qval
                dev.off()
            } else {
                if (fdrmethod == "none") {
                    # No correction applied
                    fdr_adjust_pvalue = p.adjust(pvalues, method = "none")
                } else {
                    if (fdrmethod == "BY") {
                        # Benjamini-Yekutieli method
                        fdr_adjust_pvalue = p.adjust(pvalues, method = "BY")
                    } else {
                        if (fdrmethod == "bonferroni") {
                            # Bonferroni correction
                            fdr_adjust_pvalue = p.adjust(pvalues, method = "bonferroni")
                        }
                    }
                }
            }
        }
    }

    # Prepare final output with descriptive column names
    cnames_tab = colnames(data_m_fc_withfeats)
    cnames_tab = c("P.value", "adjusted.P.value", cnames_tab)

    pvalues = as.data.frame(pvalues)
    final.pvalues = pvalues
    sel.diffdrthresh = fdr_adjust_pvalue < fdrthresh & final.pvalues < pvalue.thresh

    data_limma_fdrall_withfeats = cbind(pvalues, fdr_adjust_pvalue, data_m_fc_withfeats)

    # Create final output with p-values, estimates, standard errors, and statistics
    data_allinf_withfeats = cbind(all_inf_mat, data_m_fc_withfeats)

    cnames_tab = colnames(data_m_fc_withfeats)
    class_column_names = colnames(classlabels_response_mat)

    # Create descriptive column names for output
    cnames_tab = c(
        paste("P.value_", class_column_names, sep = ""),
        paste("Estimate_", class_column_names, sep = ""), 
        paste("StdError_", class_column_names, sep = ""),
        paste("statistic_", class_column_names, sep = ""), 
        cnames_tab
    )

    colnames(data_allinf_withfeats) = as.character(cnames_tab)
    # Return only first 4 columns: p-values, estimates, standard errors, and statistics
    data_allinf_withfeats = data_allinf_withfeats[, c(1:4)]

    return(data_allinf_withfeats)
}