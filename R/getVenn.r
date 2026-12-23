#' Generate Venn Diagram for Feature Overlap Between Two Datasets
#'
#' Analyze and visualize feature overlap between two datasets by finding common and
#' unique features, then creating a Venn diagram to visualize the results.
#'
#' @param dataA apLCMS or XCMS feature table for dataset A as a data frame
#' @param name_a Name/label for dataset A (e.g., "SetA")
#' @param dataB apLCMS or XCMS feature table for dataset B as a data frame
#' @param name_b Name/label for dataset B (e.g., "SetB")
#' @param mz.thresh Mass tolerance in ppm for m/z matching. Default is 10
#' @param time.thresh Maximum retention time difference in seconds. Default is 30
#' @param alignment.tool Name of alignment tool ("apLCMS", "XCMS", or NA).
#'   If NA, first two columns are treated as m/z and retention time
#' @param xMSanalyzer.outloc Output folder path for saving results
#' @param use.unique.mz If TRUE, removes duplicate features within each dataset
#'   before comparison. Default is FALSE
#' @param plotvenn If TRUE, generates and saves Venn diagram PDF. Default is TRUE
#'
#' @details This function performs comprehensive overlap analysis between two datasets:
#' \itemize{
#'   \item Optionally removes duplicate features within each dataset (if use.unique.mz = TRUE)
#'   \item Finds overlapping features using \code{\link{find.Overlapping.mzs}}
#'   \item Identifies unique features in each dataset
#'   \item Generates Venn diagram using the limma package
#'   \item Saves Venn diagram as PDF in the output folder
#' }
#'
#' @return A list containing:
#' \itemize{
#'   \item common: Overlapping features with row numbers, m/z, and retention time differences
#'   \item commonA: Features from dataset A that overlap with dataset B
#'   \item uniqueA: Features unique to dataset A
#'   \item commonB: Features from dataset B that overlap with dataset A
#'   \item uniqueB: Features unique to dataset B
#'   \item vennCounts: Venn counts matrix from limma package
#' }
#'
#' @references \url{http://rss.acs.unt.edu/Rdoc/library/limma/html/venn.html}
#'
#' @author Karan Uppal <kuppal2@emory.edu>
#'
#' @seealso \code{\link{find.Overlapping.mzs}}, \code{\link{find.Unique.mzs.sameset}}
#'
#' @examples
#' \dontrun{
#' # Generate Venn diagram for two datasets
#' venn_results <- getVenn(dataA, "Dataset1", dataB, "Dataset2",
#'                         mz.thresh = 10, time.thresh = 30,
#'                         alignment.tool = "apLCMS",
#'                         xMSanalyzer.outloc = "output/")
#' 
#' # With duplicate removal
#' venn_results <- getVenn(dataA, "Dataset1", dataB, "Dataset2",
#'                         use.unique.mz = TRUE, plotvenn = TRUE)
#' }
#'
getVenn = function(dataA, name_a, dataB, name_b, mz.thresh = 10, time.thresh = 30, alignment.tool = NA, xMSanalyzer.outloc, use.unique.mz = FALSE, plotvenn = TRUE) {
    
    # Create output directory if it doesn't exist
    dir.create(xMSanalyzer.outloc, showWarnings = FALSE)

    # Convert input to data frames and clean up original variables
    data_a = as.data.frame(dataA)
    data_b = as.data.frame(dataB)
    rm(dataA)
    rm(dataB)

    # Step 1: Remove duplicate features within each dataset if requested
    if (use.unique.mz == TRUE) {
        data_a = find.Unique.mzs.sameset(dataA = data_a, dataB = data_a, mz.thresh = mz.thresh, time.thresh = time.thresh, alignment.tool = alignment.tool)
        data_a = data_a$uniqueA
        data_b = find.Unique.mzs.sameset(dataA = data_b, dataB = data_b, mz.thresh = mz.thresh, time.thresh = time.thresh, alignment.tool = alignment.tool)
        data_b = data_b$uniqueA
    }
    
    # Step 2: Find overlapping features between datasets
    common = find.Overlapping.mzs(data_a, data_b, mz.thresh, time.thresh = time.thresh, alignment.tool = alignment.tool)

    # Step 3: Separate common and unique features
    if (length(common) > 0) {
        # Extract common features from each dataset
        commonA = data_a[c(common$index.A), ]
        commonA = unique(commonA)

        commonB = data_b[c(common$index.B), ]
        commonB = unique(commonB)

        # Remove common features from original datasets
        data_a = data_a[-c(common$index.A), ]
        data_b = data_b[-c(common$index.B), ]

        # Additional cleanup: remove any remaining duplicates based on m/z
        rm_index = which(data_a$mz %in% common$mz.data.A)
        if (length(rm_index) > 0) {
            uniqueA = data_a[-rm_index, ]
        } else {
            uniqueA = data_a
        }

        rm_index = which(data_b$mz %in% common$mz.data.B)
        if (length(rm_index) > 0) {
            uniqueB = data_b[-rm_index, ]
        } else {
            uniqueB = data_b
        }

        # Count unique common features
        num_commonA = length(unique(common$index.A))
        num_commonB = length(unique(common$index.B))
        num_common = min(num_commonA, num_commonB)[1]
    } else {
        # No overlapping features found
        uniqueA = data_a
        uniqueB = data_b
        num_common = 0
        commonA = {}
        commonB = {}
    }
    
    # Step 4: Prepare counts for Venn diagram
    num_commonA = num_common
    num_commonB = num_common
    num_uniqueA = dim(uniqueA)[1]
    num_uniqueB = dim(uniqueB)[1]

    # Create labeled vectors for Venn diagram
    g1 = c(seq(1, (num_commonA + num_uniqueA)))
    g2 = c(seq(1, (num_commonB + num_uniqueB)))

    # Label common features with "x_"
    g1[1:num_commonA] = paste("x_", g1[1:num_commonA], sep = "")
    g2[1:num_commonB] = paste("x_", g2[1:num_commonB], sep = "")

    # Label unique features
    if (num_uniqueA > 0) {
        g1[(num_commonA + 1):(num_commonA + num_uniqueA)] = paste("y_", g1[(num_commonA + 1):(num_commonA + num_uniqueA)], sep = "")
    }
    if (num_uniqueB > 0) {
        g2[(num_commonB + 1):(num_commonB + num_uniqueB)] = paste("z_", g2[(num_commonB + 1):(num_commonB + num_uniqueB)], sep = "")
    }
    
    # Create membership matrix for Venn diagram
    set1 = as.character(g1)
    set2 = as.character(g2)
    universe = sort(unique(c(set1, set2)))

    Counts = matrix(0, nrow = length(universe), ncol = 2)
    colnames(Counts) = c(name_a, name_b)
    for (i in 1:length(universe))
    {
        Counts[i, 1] = universe[i] %in% set1
        Counts[i, 2] = universe[i] %in% set2
    }
    
    # Step 5: Generate and save Venn diagram
    fname = paste(xMSanalyzer.outloc, "/Venn", name_a, "_", name_b, "_", mz.thresh, "ppm", time.thresh, "s.pdf", sep = "")
    venn_counts = vennCounts(Counts)
    if (plotvenn == TRUE) {
        pdf(fname)
        vennDiagram(venn_counts)
        dev.off()
    }

    # Return overlap analysis results
    return(list("common" = common, "commonA" = commonA, "uniqueA" = uniqueA, "commonB" = commonB, "uniqueB" = uniqueB, "vennCounts" = venn_counts))
}