#' Evaluate targeted metabolites using calibrated m/z values
#'
#' Matches experimental features to a reference list of target metabolites based on
#' m/z matching within specified ppm tolerance. Calculates m/z error, generates summary
#' visualizations including Venn diagrams and intensity barplots for each match, and
#' computes coefficient of variation across samples.
#'
#' @param dataA Feature table matrix with m/z, retention time, and intensity columns.
#' @param refMZ Reference data frame with target metabolite m/z values and names.
#' @param feature.eval.result QC results from feature evaluation (currently unused in main processing).
#' @param mzthresh Mass tolerance threshold in ppm for matching (default: 10).
#' @param timethresh Optional retention time tolerance threshold.
#' @param outloc Output directory location (currently unused).
#' @param folderheader Prefix string for output filenames (e.g., "RAW", "ComBat").
#' @param alignment.tool Tool used for peak alignment: "apLCMS", "XCMS", or NA (default: NA).
#' @param xMSanalyzer.outloc Main output directory path for xMSanalyzer results.
#' @return A list containing:
#'   \item{targetdata}{Data frame with matched features and their intensity profiles}
#'   \item{delta_ppm_error}{Median m/z error in ppm across all matches}
#' @importFrom graphics barplot par
#' @importFrom utils read.table write.table
#' @export
eval.target.calibratedmz = function(dataA, refMZ, feature.eval.result, mzthresh = 10, 
                                     timethresh = NA, outloc, folderheader = NA, 
                                     alignment.tool = NA, xMSanalyzer.outloc = NA) {
    # Alias input data
    feature09 = dataA
    
    # Overview: Set up reference standard data
    if (is.na(refMZ[1, 1]) == FALSE) {
        # Use provided reference data
        stddata = refMZ
    } else {
        # Create placeholder names if no reference provided
        Name = paste("mz", seq(1, dim(feature09)[1]), sep = "")
        stddata = cbind(feature09[, c(1)], Name)
    }
    
    qcresults = feature.eval.result

    # Overview: Handle different data formats based on alignment tool
    col.names.dataA = colnames(feature09)

    if (is.na(alignment.tool) == FALSE) {
        if (alignment.tool == "apLCMS") {
            # apLCMS format: samples start at column 5
            sample.col.start = 5
        } else if (alignment.tool == "XCMS") {
            # XCMS format: samples start at column 9
            sample.col.start = 9
            col.names.dataA[1] = "mz"
            col.names.dataA[4] = "time"
            colnames(feature09) = col.names.dataA
        }
    } else {
        # Generic format: samples start at column 3
        col.names.dataA[1] = "mz"
        col.names.dataA[2] = "time"
        sample.col.start = 3
        print("Using the 1st column as \"mz\" and 2nd column as \"retention time\"")
        colnames(feature09) = col.names.dataA
    }

    # Set up 2x2 plot layout for visualizations
    par(mfrow = c(2, 2))

    # Overview: Find overlaps between experimental data and reference targets
    # Uses double the mzthresh for matching (mzthresh * 2)
    overlapres5ppm = getVenn(
        dataA = feature09, 
        name_a = "Expdata", 
        dataB = stddata, 
        name_b = "Target", 
        mz.thresh = mzthresh * 2, 
        time.thresh = timethresh, 
        alignment.tool = alignment.tool,
        xMSanalyzer.outloc = getwd(), 
        plotvenn = FALSE
    )

    # Extract matched features from experimental data
    match5ppmdata = feature09[overlapres5ppm$common$index.A, ]

    # Early return if no matches found
    name_mz = c()
    if (dim(match5ppmdata)[1] < 2) {
        print("No matches found for targeted metabolites.")
        return(name_mz)
    }

    # Extract QC results for matched features
    qcresults5ppmdata = qcresults[overlapres5ppm$common$index.A, ]

    # Create Venn diagram visualization
    vennDiagram(
        circle.col = "red", 
        overlapres5ppm$vennCounts, 
        counts.col = "blue", 
        main = "Overlap with reference target list using calibrated mz", 
        cex.main = 0.8
    )

    # Overview: Combine experimental features with reference data based on alignment tool
    if (is.na(alignment.tool) == FALSE) {
        if (alignment.tool == "apLCMS") {
            # apLCMS: combine ref columns with experimental samples
            name_mz = cbind(
                feature09[overlapres5ppm$common$index.B, ], 
                stddata[overlapres5ppm$common$index.B, ], 
                feature09[overlapres5ppm$common$index.A, -c(1:4)]
            )
        } else if (alignment.tool == "XCMS") {
            # XCMS: combine ref columns with experimental samples
            name_mz = cbind(
                feature09[overlapres5ppm$common$index.A, ], 
                stddata[overlapres5ppm$common$index.B, ], 
                feature09[overlapres5ppm$common$index.A, -c(1:8)]
            )
        }
    } else {
        # Generic: combine ref with experimental samples
        name_mz = cbind(
            feature09[overlapres5ppm$common$index.A, c(1:2)], 
            stddata[overlapres5ppm$common$index.B, ], 
            feature09[overlapres5ppm$common$index.A, -c(1:2)]
        )
    }

    name_mz = as.data.frame(name_mz)

    # Standardize folder header capitalization
    if (folderheader == "raw") {
        folderheader = "RAW"
    }

    # Prepare matched data for downstream processing
    match5ppmdata = name_mz

    # Extract intensity columns (excluding metadata)
    match5ppmdata = as.data.frame(match5ppmdata)
    match5ppmdata_int = match5ppmdata[, -c(1:(2 + dim(refMZ)[2]))]
    match5ppmdata_int = apply(match5ppmdata_int, 2, as.numeric)

    # Overview: Calculate m/z errors and generate visualizations if matches exist
    if (length(overlapres5ppm$common$index.B) > 0) {
        # Calculate m/z error in ppm between experimental and reference values
        delta_ppm_vec = get_mz_error(match5ppmdata[, c(1, 3)])

        # Add error column to the dataset
        match5ppmdata = cbind(match5ppmdata[, 1:4], delta_ppm_vec, match5ppmdata[, -c(1:4)])

        # Overview: Generate barplots for each matched metabolite
        for (i in 1:dim(match5ppmdata_int)[1]) {
            # Calculate m/z error for current feature
            delta_ppm = delta_ppm_vec[i]
            delta_ppm = round(delta_ppm, 2)

            # Extract intensity vector (handle single vs multiple matches)
            if (length(overlapres5ppm$common$index.B) > 1) {
                cur_vec = t(match5ppmdata_int[i, ])
            } else {
                cur_vec = t(match5ppmdata_int[i])
            }
            delta_ppm = abs(delta_ppm)

            # Calculate coefficient of variation (CV) across samples
            cv_val = 100 * sd(cur_vec + 1) / mean(cur_vec + 1)
            cv_val = round(cv_val, 2)

            # Create barplot with m/z, time, name, error, and CV
            barplot(
                cur_vec,
                main = paste(
                    "Calibrated mz: ", round(match5ppmdata[i, 1], 5), 
                    "; time:", round(match5ppmdata[i, 2], 0), "(s) ;\n", 
                    match5ppmdata$Name[i], " (delta=", delta_ppm, " ppm)\n %RSD or CV (across all samples): ", cv_val, 
                    sep = ""
                ),
                ylab = "Intensity", 
                xlab = "Sample index", 
                cex.axis = 1, 
                cex.main = 0.7, 
                cex.names = 0.4, 
                col = "brown"
            )
        }

        # Calculate median m/z error across all matches
        median_delta_ppm = round(median(delta_ppm_vec, na.rm = TRUE), 2)
    } else {
        # Set error to threshold if no matches found
        median_delta_ppm = mzthresh
        print("No target mz found.")
    }

    # Return matched data and error metric
    return(list("targetdata" = match5ppmdata, "delta_ppm_error" = median_delta_ppm))
}