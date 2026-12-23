#' Evaluate targeted metabolites using raw m/z values
#'
#' Matches experimental features to a reference list of target metabolites based on
#' m/z matching within specified ppm tolerance. Calculates m/z error, generates comprehensive
#' QC visualizations (Venn diagrams, CV plots, TIC plots, pairwise plots, intensity barplots),
#' and computes summary statistics including coefficient of variation across samples.
#'
#' @param dataA Feature table matrix with m/z, retention time, and intensity columns.
#' @param refMZ Reference data frame with target metabolite m/z values and names.
#' @param feature.eval.result QC results from feature evaluation.
#' @param mzthresh Mass tolerance threshold in ppm for matching (default: 10).
#' @param timethresh Optional retention time tolerance threshold.
#' @param outloc Output directory location (currently unused).
#' @param folderheader Prefix string for output filenames (e.g., "RAW", "ComBat").
#' @param alignment.tool Tool used for peak alignment: "apLCMS", "XCMS", or NA (default: NA).
#' @param mztype Type of m/z values: "raw" or "calibrated" (default: "raw").
#' @param xMSanalyzer.outloc Main output directory path for xMSanalyzer results.
#' @return A list containing:
#'   \item{targetdata}{Data frame with matched features and their intensity profiles}
#'   \item{delta_ppm_error}{Median m/z error in ppm across all matches}
#' @export
eval.target.mz = function(dataA, refMZ, feature.eval.result, mzthresh = 10, 
                          timethresh = NA, outloc, folderheader = NA, 
                          alignment.tool = NA, mztype = "raw", xMSanalyzer.outloc = NA) {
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
    if (is.null(dim(qcresults))) {
        # No feature evaluation given: leave the quality columns empty
        qcresults = matrix(NA, nrow = nrow(feature09), ncol = 8, dimnames = list(NULL, paste("quality", 1:8, sep = "")))
    }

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
        print("Using the 1st column as \"mz\" and 2nd columns as \"retention time\"")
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

    # Calculate log10-transformed intensities for visualization
    int_data = log10(match5ppmdata[, -c(1:(sample.col.start - 1))] + 1)
    main_lab = paste("Intensity distribution (log10; all samples) \n of each m/z matching targets (+/- ", mzthresh, "ppm)", sep = "")

    # Create Venn diagram visualization
    mainlabtext = paste("Overlap with reference target list using ", mztype, " m/z", sep = "")
    plot_venn(
        overlapres5ppm$vennCounts, 
        circle.col = "red", 
        counts.col = "blue", 
        main = mainlabtext, 
        cex.main = 0.8
    )

    # Overview: Calculate coefficient of variation (CV) for each matched feature across all samples
    cv5ppm = apply(match5ppmdata[, -c(1:(sample.col.start - 1))], 1, function(x) {
        # Replace zeros with NA before CV calculation
        x = replace(x, which(x == 0), NA)
        cvres = 100 * sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE)
        return(cvres)
    })

    # Name CV values with rounded m/z values
    names(cv5ppm) = round(match5ppmdata[, 1], 5)

    # Plot CV distribution across all matched features
    main_name = paste("Total CV (across all samples) \n of each m/z matching targets (+/- ", mzthresh, "ppm)", sep = "")
    if (length(cv5ppm) > 0) {
        try(barplot(cv5ppm, cex.names = 0.4, cex.axis = 1, main = main_name, col = "brown", cex.main = 0.7), silent = TRUE)
    }

    # Overview: Calculate total ion current (TIC) per sample
    tic = apply(match5ppmdata[, -c(1:(sample.col.start - 1))], 2, function(x) {
        # Replace zeros with NA before summing
        x = replace(x, which(x == 0), NA)
        res = sum(x, na.rm = TRUE)
        return(res)
    })

    # Plot TIC distribution across samples
    main_name = paste("TIC per sample for matching targets (+/- ", mzthresh, "ppm)", sep = "")
    if (length(tic) > 0) {
        try(barplot(tic, cex.names = 0.4, cex.axis = 1, main = main_name, col = "brown", cex.main = 0.7), silent = TRUE)
    }

    # Overview: Create pairwise plots of QC metrics
    if (length(overlapres5ppm$common$index.A) > 0) {
        try(plot(
            cbind(
                feature09[overlapres5ppm$common$index.A, c(1:2)], 
                qcresults[overlapres5ppm$common$index.A, c(3, 7, 8)]
            ), 
            main = "Pairwise plots of m/z, time, CV, Qscore", 
            cex.main = 0.7
        ), silent = TRUE)
    }

    # Calculate mean TIC across samples
    mean_tic = mean(tic, na.rm = TRUE)

    # Store TIC results
    tic = as.data.frame(tic)
    names(tic) = c("sample_TIC")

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

    # Prepare matched data for downstream processing
    match5ppmdata = name_mz

    # Extract intensity columns (excluding metadata)
    match5ppmdata = as.data.frame(match5ppmdata)
    match5ppmdata_int = match5ppmdata[, -c(1:(2 + dim(refMZ)[2]))]
    match5ppmdata_int = apply(match5ppmdata_int, 2, as.numeric)

    # Overview: Calculate m/z errors and generate visualizations if matches exist
    if (length(overlapres5ppm$common$index.B) > 0) {
        # Overview: Nested helper function to calculate m/z error in ppm
        get_mz_error = function(dataA) {
            dataA = as.data.frame(dataA)

            # Calculate ppm error: 10^6 * (experimental - reference) / reference
            delta_vec = apply(dataA, 1, function(x) {
                x[1] = as.numeric(as.character(x[1]))
                x[2] = as.numeric(as.character(x[2]))
                ppmerror = 10^6 * (x[2] - x[1]) / (x[2])
                return(ppmerror)
            })

            return(delta_vec)
        }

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
                    mztype, " mz: ", round(match5ppmdata[i, 1], 5), 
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