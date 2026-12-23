#' Summarize and preprocess feature intensity data
#'
#' Loads or processes a feature table, handles missing values, optionally summarizes
#' technical replicates using mean or median, and writes the processed data to file.
#' Assumes the first two columns are feature metadata (e.g., m/z and retention time).
#'
#' @param Xmat Optional pre-loaded feature matrix. If NA, data is read from feature_table_file.
#' @param Ymat Optional class label matrix (currently unused in processing).
#' @param feature_table_file Path to tab-delimited feature table file.
#' @param parentoutput_dir Directory where output files will be saved.
#' @param class_labels_file Path to class labels file (currently unused).
#' @param num_replicates Number of technical replicates per sample (default: 3).
#' @param summarize.replicates Logical, whether to summarize replicates (default: TRUE).
#' @param summary.method Method for summarizing replicates: "mean" or "median" (default: "mean").
#' @param missing.val Value representing missing data, e.g., 0 or NA (default: 0).
#' @param rep.num.max.missing.thresh Maximum number of missing values allowed per replicate group (default: 1).
#' @param summary.na.replacement How to replace NAs after summarization (default: "zeros").
#' @param fileheader Prefix for output file names (default: "RAW").
#' @param num_nodes Number of parallel nodes for replicate summarization (default: 1).
#' @return A matrix with the first two columns as feature metadata and remaining columns as (summarized) sample intensities.
#' @importFrom utils read.table write.table head
#' @export
data_summarize = function(
    Xmat = NA, Ymat = NA, feature_table_file, parentoutput_dir, class_labels_file, 
    num_replicates = 3, summarize.replicates = TRUE, summary.method = "mean", 
    missing.val = 0, rep.num.max.missing.thresh = 1, summary.na.replacement = "zeros", 
    fileheader = "RAW", num_nodes = 1) {
    
    # Suppress warnings during processing
    options(warn = -1)

    # Overview: Load feature table from file or use provided matrix
    if (is.na(Xmat == TRUE)[1]) {
        # Read feature table from file (first row is column headers)
        data_matrix = read.table(feature_table_file, sep = "\t", header = TRUE)
    } else {
        # Use the provided matrix
        data_matrix = Xmat
    }

    # Print missing value representation for debugging
    print("missing val is")
    print(missing.val)

    # Remove duplicate rows to ensure unique features
    data_matrix = unique_rows(data_matrix)

    # Overview: Replace specified missing values with NA for standardized handling
    if (is.na(missing.val) == FALSE) {
        print("Replacing missing values with NAs.")
        data_matrix = replace(as.matrix(data_matrix), which(data_matrix == missing.val), NA)
        print(head(data_matrix[1:3, 1:4]))
    }

    # Store original data matrix for reference
    data_matrix_orig = data_matrix

    # Extract column names (sample names)
    snames = colnames(data_matrix)

    # Create output directory if it doesn't exist
    dir.create(parentoutput_dir, showWarnings = FALSE)
    
    # Set working directory to output location
    setwd(parentoutput_dir)

    # Extract intensity data (excluding first two metadata columns: m/z and RT)
    data_m = as.matrix(data_matrix[, -c(1:2)])

    # Overview: Summarize technical replicates if requested
    if (summarize.replicates == TRUE && num_replicates > 1) {
        # Apply replicate summarization using specified method (mean or median)
        data_m = getSumreplicates(
            data_matrix, 
            alignment.tool = "apLCMS", 
            numreplicates = num_replicates, 
            numcluster = num_nodes, 
            rep.num.max.missing.thresh = rep.num.max.missing.thresh, 
            summary.method = summary.method, 
            summary.na.replacement = summary.na.replacement, 
            missing.val = missing.val
        )

        # Replace any remaining NAs with the specified missing value
        data_m = replace(data_m, which(is.na(data_m) == TRUE), missing.val)

        # Determine output filename based on summarization method
        if (summary.method == "mean") {
            print("Replicate averaging done")
            filename = paste(fileheader, "_mzcalibrated_untargeted_averaged_featuretable.txt", sep = "")
        } else if (summary.method == "median") {
            print("Replicate median summarization done")
            filename = paste(fileheader, "_mzcalibrated_untargeted_mediansummarized_featuretable.txt", sep = "")
        }

        # Combine metadata columns with summarized intensity data
        data_m_prenorm = cbind(data_matrix[, c(1:2)], data_m)

        # Write summarized feature table to file
        write_feature_table(data_m_prenorm, file = filename, numnodes = num_nodes)

        # Update data matrix with summarized values
        data_matrix = cbind(data_matrix[, c(1:2)], data_m)
    }

    # Reconstruct final matrix: metadata columns + intensity data
    data_matrix = cbind(data_matrix[, c(1:2)], data_m)

    # Return the processed feature matrix
    return(data_matrix)
}