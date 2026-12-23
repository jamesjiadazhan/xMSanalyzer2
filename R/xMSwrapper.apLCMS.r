#' xMSwrapper.apLCMS
#'
#' Wrapper function based on apLCMS.align, evaluate.Features,
#' evaluate.Samples, merge.Results, and feat.batch.annotation.
#'
#' The wrapper function includes five stages to utilize information from the technical replicates
#' to optimize the data extraction process, enhance data quality, search for targeted features/metabolites,
#' perform QA & QC evaluations including batch-effect evaluation & correction:
#' \enumerate{
#'   \item Features are extracted using different parameters
#'   \item Results from each parameter setting are evaluated for sample quality & feature consistency
#'   \item Filtered results from individual settings are merged to obtain a combined feature table; the
#'   optimization score that takes into account the number of features and average CV (see Uppal 2013)
#'   is used to determine the most optimal set of parameters.
#'   \item A targeted feature table using the list of m/z in the "refMZ" file is generated
#'   \item Quality measures of each feature includes: number of samples including replicates
#'   with non-missing values (NumPres.All.Samples), number of biological samples for which more than
#'   60\% of technical replicates have a non-missing/non-zero value (NumPres.Biol.Samples),
#'   median coefficient of variation (CV) within technical replicates summarized across all samples;
#'   Qscore (Quality score which is calculated using NumPres.All.Samples, NumPres.Biol.Samples,
#'   median CV, and delta ppm between mz.min and mz.max; Higher is better)
#' }
#' Users have the option to filter poor quality samples and features based on correlation between technical
#' replicates and feature reproducibility measures such as PID or CV, respectively.
#'
#' @param apLCMS.outloc The folder where apLCMS feature alignment output will be written. For example "C:/apLCMSoutput/"
#' @param xMSanalyzer.outloc The folder where xMSanalyzer output will be written. For example "C:/xMSanalyzeroutput/"
#' @param minexp.pct If a feature is to be included in the final feature table, it must be present in at least this fraction of spectra. eg: 0.2
#' @param numnodes Number of computational nodes to use for sample processing. eg: 2
#' @param max.mz.diff +/- mz tolerance in ppm for feature matching
#' @param max.rt.diff Retention time tolerance for feature matching
#' @param merge.eval.pvalue Threshold for defining significance level of the paired t-test or
#'   the Pearson correlation during the merge stage in xMSanalyzer. The p-value is used
#'   to determine whether two features with same m/z and retention time have identical
#'   intensity profiles.
#' @param mergecorthresh Correlation threshold to be used during the merge stage in xMSanalyzer
#'   to determine whether two features with same m/z and retention time have identical
#'   intensity profiles.
#' @param deltamzminmax.tol Maximum allowed delta ppm between mz.min and mz.max. Eg: 10
#' @param num_replicates Number of replicates per sample
#' @param samp.filt.thresh Threshold for filtering samples based on Pearson correlation between technical replicates. eg: 0.7
#' @param feat.filt.thresh Threshold for filtering samples based on percent intensity difference or coefficient of variation. eg: 50
#' @param cormethod Method for determining correlation between technical replicates. eg: "pearson" or "spearman"
#' @param mult.test.cor Should Bonferroni multiple testing correction method be applied for comparing intensities of overlapping m/z? Default: FALSE
#' @param missingvalue How are missing values represented? eg: 0 or NA
#' @param ignore.missing Should the missing values be ignored while computing pearson correlation. eg: TRUE or FALSE
#' @param filepattern File format of spectral data files. eg: ".cdf", ".mzXML"
#' @param sample_info_file File listing the order in which the samples were run. The format of the file should be as follows:
#'   Column A: File names matching the CDF/mzXML files
#'   Column B: Sample ID
#'   Column C: Batch number (This column should be labeled "Batch")
#'   Column D: Additional covariates to adjust for (Optional)
#' @param refMZ Full path of the file with m/z of the targeted chemicals to search for.
#'   If the value is "NA", then the list of metabolites in the data(example_target_list) is used.
#'   The input file should be formatted as data(example_target_list):
#'   Column A: m/z of the targeted metabolite (required)
#'   Column B: retention time (Optional)
#'   Column C: Name of the metabolite (required)
#' @param refMZ.mz.diff The ppm tolerance to search for targeted metabolites/features in xMSanalyzer. Default: 10
#' @param refMZ.time.diff The time tolerance to search for targeted metabolites/features in xMSanalyzer. Default: NA
#' @param void.vol.timethresh Threshold for void volume. The program searches for the void volume cutoff within the defined time limit. Default: 30
#' @param replacezeroswithNA Should 0s be treated as missing values during ComBat (TRUE or FALSE). Default: TRUE
#' @param scoreweight The w parameter in the scoring function defined in the xMSanalyzer manuscript. Uppal 2013, BMC Bioinformatics. Default: 30
#' @param charge_type Ionization mode. "pos" or "neg" Default: "pos"
#' @param merge.pairwise Logical. Should pairwise merging be performed? Default: FALSE
#' @param min.samp.percent Minimum percentage of samples required for a feature to be considered. Default: 0.6
#' @param impute.bool Logical. Should missing values be imputed? Default: TRUE
#' @param summarize.replicates Logical. Should technical replicates be summarized? Default: TRUE
#' @param summary.method Method for summarizing replicates. Options: "median" or "mean". Default: "median"
#' @param max.number.of.replicates.with.missingvalue Maximum number of replicates with missing values allowed. Default: 1
#' @param summary.na.replacement Method for replacing NA values in summary. Default: "zeros"
#' @param qc_label Label identifying QC samples in sample_info_file. Default: NA
#' @param data.norm.pipeline Pipeline order: "AC" (Average then ComBat) or "CA" (ComBat then Average). Default: "C"
#'
#' @return A list containing:
#'   \item{apLCMS.merged.res}{Merged feature table, P1 U P2 where P1 and P2 are two sets of parameter settings. Please note that the four columns include the characteristics of the feature from apLCMS. The "npeaks" column includes the number of samples with a non-missing intensity. The "QRscore" is defined as the ratio of percentage of biological samples for which more than 50 percent of technical replicates have a signal and median PID or CV. QRscore=Percent good samples/median PID or CV}
#'   \item{apLCMS.ind.res}{List with results from individual parameter settings.}
#'   \item{apLCMS.ind.res.filtered}{List with results from individual parameter settings after filtering.}
#'   \item{annot.res}{List with annotation results after merging results.}
#'   \item{feat.eval.ind}{List with feature evaluation results based on CV or PID at each parameter setting.}
#'   \item{sample.eval.ind}{List with sample evaluation results at each parameter setting based on correlation between technical replicates.}
#'   \item{final.feat.table.raw}{Final feature table before batch correction}
#'   \item{final.feat.table.combat}{Final feature table after ComBat correction}
#'   \item{final.targeted.feat.table.raw}{Final targeted feature table before batch correction}
#'   \item{final.targeted.feat.table.combat}{Final targeted feature table after ComBat correction}
#'
#' @details Outputs to apLCMS.outloc:
#'   - apLCMS results at each parameter settings
#'
#'   Outputs to xMSanalyzer.outloc:
#'   - feature consistency results
#'   - sample evaluation results
#'   - feature list after merging results from parameter settings A and B
#'   - merge summary
#'
#' @author Karan Uppal <kuppal2@emory.edu>
#'
#' @keywords apLCMS xMSwrapper

xMSwrapper.apLCMS = function(
    apLCMS.outloc, xMSanalyzer.outloc, minexp.pct = 0.1, numnodes = NA, max.mz.diff = 10, max.rt.diff = 300, merge.eval.pvalue = 0.2,
    mergecorthresh = 0.7, deltamzminmax.tol = 100, num_replicates = 3, samp.filt.thresh = 0.70, feat.filt.thresh = 50, cormethod = "pearson", mult.test.cor = TRUE,
    missingvalue = 0, ignore.missing = TRUE, filepattern = ".cdf", sample_info_file = NA, refMZ = NA, refMZ.mz.diff = 10, refMZ.time.diff = NA, void.vol.timethresh = 30,
    replacezeroswithNA = TRUE, scoreweight = 30, charge_type = "pos",
    merge.pairwise = FALSE, min.samp.percent = 0.6, impute.bool = TRUE, summarize.replicates = TRUE,
    summary.method = "median", max.number.of.replicates.with.missingvalue = 1, summary.na.replacement = "zeros", qc_label = NA, data.norm.pipeline = "C") {

    # Initialize logging and setup output directories
    suppressWarnings(suppressWarnings(sink(file = NULL)))
    dir.create(xMSanalyzer.outloc, showWarnings = FALSE)

    # Set replicate missing value threshold
    rep.num.max.missing.thresh = max.number.of.replicates.with.missingvalue

    # Initialize result objects
    targeted_feat_raw = {}
    numnodes = min(numnodes, detectCores())

    # Generate timestamp for log file
    x = date()
    x = strsplit(x, split = " ")
    x1 = unlist(x)

    # Collect input parameters for documentation
    inp_params = {}
    inp_params = rbind(inp_params, cbind("apLCMS.outloc: ", apLCMS.outloc))
    inp_params = rbind(inp_params, cbind("xMSanalyzer.outloc: ", xMSanalyzer.outloc))
    inp_params = rbind(inp_params, cbind("num_replicates: ", num_replicates))
    inp_params = rbind(inp_params, cbind("max.mz.diff: ", max.mz.diff))
    inp_params = rbind(inp_params, cbind("max.rt.diff: ", max.rt.diff))
    inp_params = rbind(inp_params, cbind("merge.eval.pvalue: ", merge.eval.pvalue))
    inp_params = rbind(inp_params, cbind("mergecorthresh: ", mergecorthresh))
    inp_params = rbind(inp_params, cbind("deltamzminmax.tol: ", deltamzminmax.tol))
    inp_params = rbind(inp_params, cbind("samp.filt.thresh: ", samp.filt.thresh))
    inp_params = rbind(inp_params, cbind("feat.filt.thresh: ", feat.filt.thresh))
    inp_params = rbind(inp_params, cbind("cormethod: ", cormethod))
    inp_params = rbind(inp_params, cbind("charge_type: ", charge_type))
    inp_params = rbind(inp_params, cbind("impute.bool: ", impute.bool))
    inp_params = rbind(inp_params, cbind("merge.pairwise: ", merge.pairwise))

    inp_params = rbind(inp_params, cbind("summarize.replicates: ", summarize.replicates))
    inp_params = rbind(inp_params, cbind("summary.method: ", summary.method))
    inp_params = rbind(inp_params, cbind("max.number.of.replicates.with.missingvalue: ", rep.num.max.missing.thresh))
    inp_params = rbind(inp_params, cbind("summary.na.replacement: ", summary.na.replacement))


    fname = paste(xMSanalyzer.outloc, "/Input_parameters.csv", sep = "")

    colnames(inp_params) = c("Parameter", "Value")
    write.csv(inp_params, file = fname, row.names = FALSE)


    # Generate log filename with timestamp
    x1 = gsub(x1, pattern = ":", replacement = "_")
    fname = paste(x1[2:4], collapse = "")
    fname = gsub(fname, pattern = ":", replacement = "_")
    x1[5] = gsub(x1[5], pattern = ":", replacement = "_")
    fname = paste(fname, x1[5], sep = "_")

    fname = paste(xMSanalyzer.outloc, "/Log_", fname, ".txt", sep = "")
    print(paste("Program is running. Please check the logfile for runtime status: ", fname, sep = ""))

    # Initialize data structures for storing results
    data_rpd_all = new("list")
    peak_score_list = new("list")
    data_rpd = new("list")
    union_list = new("list")
    feateval_list = new("list")
    rsqres_list = new("list")
    annot.res = {}
    annotres_list = new("list")
    minexp = 2

    # Parse sample info file if provided
    if (is.na(sample_info_file) == FALSE) {
        if (sample_info_file == "NA") {
            sample_info_file = NA
        }
    }

    sampleid_mapping = {}

    # Handle different file formats
    filepattern = ".cdf|.mzxml|mXML"
    if (is.na(sample_info_file) == FALSE && sample_info_file != "NA") {
        sampleid_mapping = read.table(sample_info_file, sep = "\t", header = TRUE)
        l1 = rep(1, num_replicates)
    }

    # Validate replicate structure
    if (length(l1) %% num_replicates > 0) {
        stop(paste("ERROR: Not all samples have ", num_replicates, " replicates.", sep = ""))
    }


    dir.create(apLCMS.outloc, showWarnings = FALSE)
    dir.create(xMSanalyzer.outloc, showWarnings = FALSE)
    setwd(xMSanalyzer.outloc)

    sink(fname)
    print(sessionInfo())

    # Load reference standard m/z list for quality evaluation
    # If provided by user, read from file; otherwise use default target lists
    if (is.na(refMZ) == FALSE) {
        stddata = read.table(refMZ, sep = "\t", header = TRUE)
        print(refMZ)
        print(head(stddata))
    } else {
        # Use default target list from Dean Jones and Young-Mi Go's lab
        # Includes stable isotopes and consistently detected metabolites
        if (charge_type == "pos") {
            data(example_target_list_pos)
            stddata = example_target_list_pos
        } else {
            if (charge_type == "neg") {
                data(example_target_list_neg)
                stddata = example_target_list_neg
            } else {
                stop("Invalid option. \'charge_type\' should be \'pos\' or \'neg\'.")
            }
        }
    }
    
    # Stage 1: Read and process apLCMS alignment results
    if (is.na(apLCMS.outloc) == TRUE) {
        stop("Undefined value for parameter, apLCMS.outloc. Please define the apLCMS output location.")
    }
    if (is.na(xMSanalyzer.outloc) == TRUE) {
        stop("Undefined value for parameter, xMSanalyzer.outloc. Please define the xMSanalyzer output location.")
    }

    setwd(apLCMS.outloc)

    alignmentresults = list.files(".", "*.txt")
    print(alignmentresults)
    for (i in 1:length(alignmentresults)) {
        data_rpd_all[[i]] = read.table(paste(apLCMS.outloc, "/", alignmentresults[i], sep = ""), header = TRUE)
        data_rpd_all[[i]] = unique(data_rpd_all[[i]])
        peak_score_list[[i]] = rep(1, nrow(data_rpd_all[[i]]))
    }

    print("Filenames for apLCMS feature tables:")
    print(alignmentresults)
    for (i in 1:length(alignmentresults)) {

        data_rpd_all[[i]] = unique(data_rpd_all[[i]])
        l1 = dim(data_rpd_all[[i]])[2] - 4

        numfeats = apply(data_rpd_all[[i]][, -c(1:4)], 1, function(x) {
            return(countpeaks(x, missingvalue))
        })

        numfeats = unlist(numfeats)
        if (is.na(minexp.pct) == FALSE) {
            minexp = round(minexp.pct * l1)

            if (length(which(numfeats >= minexp)) > 0) {
            } else {
                stop(paste("No features have non-missing value in ", minexp, " samples", sep = ""))
            }
        }
        peak_score_list[[i]] = unlist(peak_score_list[[i]])
    }


    subdir1 = paste(xMSanalyzer.outloc, "/Stage1", sep = "") # QC individual parameter settings
    subdir2 = paste(xMSanalyzer.outloc, "/Stage2", sep = "") # Data filtering
    subdir3 = paste(xMSanalyzer.outloc, "/Stage3a", sep = "") # Data merger/parameter optimization
    subdir3b = paste(xMSanalyzer.outloc, "/Stage3b", sep = "") # Median summarization of technical replicates
    subdir4a = paste(xMSanalyzer.outloc, "/Stage4a", sep = "") # Raw QC: batch effect eval, TIC, etc

    dir.create(subdir1, showWarnings = FALSE)
    dir.create(subdir2, showWarnings = FALSE)
    dir.create(subdir3, showWarnings = FALSE)
    dir.create(subdir3b, showWarnings = FALSE)
    dir.create(subdir4a, showWarnings = FALSE)

    # if the sample info file is provided, use it to evaluate the batch effect
    if (is.na(sample_info_file) == FALSE && sample_info_file != "NA") {
        subdir4b = paste(xMSanalyzer.outloc, "/Stage4b", sep = "") # Batch-effect corrected QC: batch effect eval, TIC, etc
        dir.create(subdir4b, showWarnings = FALSE)
    }

    bestscore = -1000000

    # change location to the output folder
    setwd(apLCMS.outloc)

    if (length(alignmentresults) == 0 || is.na(alignmentresults) == TRUE){
        stop(paste("No files exist in", apLCMS.outloc, "Please check the input value for apLCMS.outloc", sep = ""))
    }

    if (length(alignmentresults) > 0) {
        curdata_dim = {}
        parent_bad_list = {}

        if (num_replicates == 2) {
            fileroot = "_PID"
        } else {
            if (num_replicates > 2) {
                fileroot = "_CV"
            } else {
                fileroot = ""
                stop("Need at least 2 technical replicates per sample.")
            }
        }

        pfilenames = {}
        print("*******xMSanalyzer Stage 1: QC evaluation of invidual parameters*******")

        cat("\n")

        # Stage 1: Evaluate feature and sample quality for each parameter setting
        # For each parameter configuration, this evaluates:
        # - Feature reproducibility (CV or PID between technical replicates)
        # - Sample quality (correlation between technical replicates)
        # - Identifies low-quality samples and features for filtering
        rep_cor_mat = {}
        parent_bad_list = {}
        for (i in 1:length(alignmentresults)){
            print(paste("*Evaluating apLCMS results from parameter setting ", i, "*", sep = ""))
            
            # Extract file name from alignment results
            file_name = sapply(strsplit(alignmentresults[[i]], ".txt"), head)

            print(paste("*File name: ", alignmentresults[[i]], "*", sep = ""))

            # Track parameter setting names
            crow = c(paste("p", i, sep = ""), file_name)
            pfilenames = rbind(pfilenames, crow)

            curdata = data_rpd_all[[i]]
            deltamzminmax.tol = NA

            # Evaluate feature extraction quality if multiple technical replicates exist
            # Calculate coefficient of variation (CV) for 3+ replicates or PID for 2 replicates
            if(num_replicates > 1){
                peak_score_vec = unlist(peak_score_list[[i]])

                # Calculate CV/PID for features across replicates
                feat.eval.result = evaluate.Features(curdata,
                    numreplicates = num_replicates, min.samp.percent = min.samp.percent, alignment.tool = "apLCMS", impute.bool = impute.bool,
                    peak_scores = peak_score_vec
                )

                cnames = colnames(feat.eval.result)
                feat.eval.result = apply(feat.eval.result, 2, as.numeric)
                feat.eval.result = as.data.frame(feat.eval.result)
                feat.eval.result.mat = cbind(curdata[, c(1:4)], feat.eval.result)
                feat.eval.outfile = paste(subdir1, "/", file_name, fileroot, "featureassessment.txt", sep = "")

                # write results
                write.table(feat.eval.result.mat, feat.eval.outfile, sep = "\t", row.names = FALSE)

                curdata = curdata[which(as.numeric(feat.eval.result$median) <= feat.filt.thresh), ]

                feat.eval.result.mat = feat.eval.result.mat[which(as.numeric(feat.eval.result$median) <= feat.filt.thresh), ]

                curdata = as.data.frame(curdata)
                curdata = replace(as.matrix(curdata), which(is.na(curdata) == TRUE), 0)

                feateval_list[[i]] = feat.eval.result.mat
                data_rpd_all[[i]] = curdata

                if (num_replicates > 1) {
                    print(paste("**calculating pairwise ", cormethod, " correlation**", sep = ""))
                    rsqres_list = evaluate.Samples(curdata, num_replicates, alignment.tool = "apLCMS", cormethod, missingvalue, ignore.missing)

                    rsqres = as.data.frame(rsqres_list$cor.matrix)

                    curdata = as.data.frame(rsqres_list$feature.table)
                    snames = colnames(curdata[, -c(1:4)])
                    snames_1 = snames[seq(1, length(snames), num_replicates)]
                    rownames(rsqres) = snames_1
                    pcor_outfile = paste(subdir1, "/", file_name, "_sampleassessment_usinggoodfeatures.txt", sep = "")
                    write.table(rsqres, pcor_outfile, sep = "\t", row.names = TRUE)
                    rsqres_list[[i]] = rsqres

                    t1_fname = paste(subdir1, "/", "rsqres.Rda", sep = "")

                    if (num_replicates > 2) {
                        rep_cor_mat = cbind(rep_cor_mat, rsqres$meanCorrelation)
                        bad_samples = which(rsqres$meanCorrelation < samp.filt.thresh)
                    } else {
                        bad_samples = which(rsqres < samp.filt.thresh)
                        rep_cor_mat = rsqres
                    }

                    if (length(bad_samples) > 0) {
                        bad_sample_names = snames_1[bad_samples]

                        feat.eval.outfile = paste(subdir1, "/", file_name, "_badsamples_at_cor", samp.filt.thresh, ".txt", sep = "")
                        bad_sample_names = as.data.frame(bad_sample_names)
                        colnames(bad_sample_names) = paste("Samples with correlation between technical replicates <", samp.filt.thresh, sep = "")
                        write.table(bad_sample_names, file = feat.eval.outfile, sep = "\t", row.names = FALSE)
                    }

                    bad_list = {}
                    if (length(bad_samples) > 0) {
                        for (n1 in 1:length(bad_samples))
                        {
                            if (bad_samples[n1] > 1) {
                                bad_samples[n1] = bad_samples[n1] + (bad_samples[n1] - 1) * (num_replicates - 1)
                            }
                        }
                        for (n1 in 1:num_replicates)
                        {
                            bad_list = c(bad_list, (bad_samples + n1 - 1))
                        }
                        bad_list = bad_list[order(bad_list)]
                    }
                    if (i > 1) {
                        parent_bad_list = intersect(parent_bad_list, bad_list)
                    } else {
                        parent_bad_list = bad_list
                    }
                } else {
                    print("**skipping sample evaluataion as only one replicate is present**")
                }

            } else {
                # if there is only one technical replicate, skip the feature evaluation
                print("*********skipping feature evaluataion as only one replicate is present******")
            }
        }

        file_name = "parameter_filenames.txt"
        pfile_name = paste(subdir3, "/", file_name, sep = "")
        write.table(pfilenames, file = pfile_name, sep = "\t", row.names = FALSE)

        cat("\n")
        print("*********Stage 2: Quality based filtering of results from each parameter setting based on sample and feature checks********")
        cat("\n")

        # Stage 2: Filter low-quality samples and features
        # Samples with poor replicate correlation and features with high CV/PID are removed
        
        # Find maximum correlation across parameter settings for each sample
        if (num_replicates > 2) {
            max_rep_mean_cor = apply(rep_cor_mat, 1, max)
        } else {
            max_rep_mean_cor = rep_cor_mat
        }

        # Remove bad samples from metadata if sample info file is provided
        if (length(parent_bad_list) > 0) {
            if (is.na(sample_info_file) == FALSE && sample_info_file != "NA") {
                sampleid_mapping = sampleid_mapping[-c(parent_bad_list), ]
                sampleidfilteredfile = paste(subdir2, "/", "filtered_sampleid_mapping.txt", sep = "")
                write.table(sampleid_mapping, file = sampleidfilteredfile, sep = "\t", row.names = FALSE)
            }
        }

        # Remove bad samples from each parameter setting's data
        for (i in 1:length(alignmentresults)){
            file_name = sapply(strsplit(alignmentresults[[i]], ".txt"), head)
            feat.eval.file = paste(subdir2, "/", file_name, "cor", samp.filt.thresh, fileroot, feat.filt.thresh, deltamzminmax.tol, "ppmmzrangefiltereddata.txt", sep = "")


            curdata = data_rpd_all[[i]]
            feat.eval.result.mat = feateval_list[[i]]
            if (length(parent_bad_list) > 0) {
                curdata = curdata[, -c(parent_bad_list + 4)]
                maxint = apply(curdata[, -c(1:4)], 1, max)
                badfeats = which(maxint == 0)
                if (length(badfeats) > 0) {
                    curdata = curdata[-c(badfeats), ]
                    feat.eval.result.mat = feat.eval.result.mat[-c(badfeats), ]
                    feateval_list[[i]] = feat.eval.result.mat
                    peak_score_list[[i]] = peak_score_list[[i]][-c(badfeats), ]
                }
            }

            data_rpd_all[[i]] = curdata
            feat.eval.outfile = paste(subdir2, "/", file_name, "cor", samp.filt.thresh, fileroot, feat.filt.thresh, "filtereddata.txt", sep = "")

            # write results
            write.table(data_rpd_all[[i]], feat.eval.outfile, sep = "\t", row.names = FALSE)
        }

        # Stage 3a: Merge features detected at different parameter settings
        # This stage combines results from multiple parameter configurations using correlation
        # and statistical tests to identify features with identical intensity profiles
        cat("\n")
        print("*******Stage 3a: Merging features detected at different parameter settings**********")
        cat("\n")
        num_pairs = 1
        finalres = {}
        rnames = {}

        # Perform pairwise merging (compare each parameter setting with others)
        # or comprehensive merging (combine all settings at once)
        if (merge.pairwise == TRUE) {
            for (i in 1:length(alignmentresults)){
                file_name = sapply(strsplit(alignmentresults[[i]], ".txt"), head)
                feat.eval.file = paste(subdir2, "/", file_name, "cor", samp.filt.thresh, fileroot, feat.filt.thresh, "filtereddata.txt", sep = "")
                a1 = sapply(strsplit(as.character(alignmentresults[i]), "\\_pres"), head, n = 2)[2]
                minpres = sapply(strsplit(as.character(a1), "\\_run"), head, n = 2)[1]
                minpres = as.numeric(minpres)
                a2 = sapply(strsplit(as.character(alignmentresults[i]), "\\_run"), head, n = 2)[2]
                minrun = sapply(strsplit(as.character(a2), "\\_"), head, n = 2)[1]
                minrun = as.numeric(minrun)
                p1 = paste(minrun, "_", minpres, sep = "")


                for (j in i:length(alignmentresults)){
                    bool_num = 1
                    if (i == j) {
                        if (length(alignmentresults) > 1) {
                            bool_num = 0
                        } else {
                            bool_num = 1
                        }
                    }

                    if (bool_num == 1) {
                        file_name = sapply(strsplit(alignmentresults[[j]], ".txt"), head)
                        feat.eval.file = paste(subdir2, "/", file_name, "cor", samp.filt.thresh, fileroot, feat.filt.thresh, "filtereddata.txt", sep = "")

                        a1 = sapply(strsplit(as.character(alignmentresults[j]), "\\_pres"), head, n = 2)[2]
                        minpres = sapply(strsplit(as.character(a1), "\\_run"), head, n = 2)[1]
                        minpres = as.numeric(minpres)
                        a2 = sapply(strsplit(as.character(alignmentresults[j]), "\\_run"), head, n = 2)[2]
                        minrun = sapply(strsplit(as.character(a2), "\\_"), head, n = 2)[1]
                        minrun = as.numeric(minrun)
                        p2 = paste(minrun, "_", minpres, sep = "")
                        p1_p2 = paste("p", i, "_U_", "p", j, sep = "")

                        cnames1 = colnames(feateval_list[[i]])
                        feat.eval.A = feateval_list[[i]]
                        feat.eval.B = feateval_list[[j]]

                        feat.eval.A = as.data.frame(feat.eval.A)
                        feat.eval.B = as.data.frame(feat.eval.B)

                        feat.eval.A = feat.eval.A[which(as.numeric(feat.eval.A$median) <= feat.filt.thresh), ]
                        feat.eval.B = feat.eval.B[which(as.numeric(feat.eval.B$median) <= feat.filt.thresh), ]

                        print(paste("Number of good quality features from setting ", i, ":", dim(data_rpd_all[[i]])[1], sep = ": "))

                        if (i != j) {
                            print(paste("Number of good quality features from setting ", j, ":", dim(data_rpd_all[[j]])[1], sep = ": "))
                        }

                        data_m = merge.Results(data_rpd_all[[i]], data_rpd_all[[j]], feat.eval.A, feat.eval.B, max.mz.diff, max.rt.diff, merge.eval.pvalue,
                            alignment.tool = "apLCMS",
                            numnodes = numnodes, mult.test.cor, mergecorthresh, missingvalue
                        )

                        numcols = dim(data_m)[2]

                        data_m[, 5] = data_m[, 5] - 1
                        data_m_int = data_m[, -c(1:5, (numcols - 8):numcols)]
                        numsamps = dim(data_m_int)[2] / num_replicates

                        if (is.na(minexp) == FALSE) {
                            if (length(which(data_m[, 5] >= minexp)) > 0) {
                                data_m = data_m[which(data_m[, 5] >= minexp), ]

                                print(paste("Number of features after minexp ", minexp, " filtering", sep = ""))
                                print(dim(data_m)[1])
                            } else {
                                stop(paste("No features have non-missing value in ", minexp, " samples", sep = ""))
                            }
                        } else {
                            if (is.na(minexp.pct) == FALSE) {
                                minexp = round(minexp.pct * dim(data_m_int)[2])

                                if (length(which(data_m[, 5] >= minexp)) > 0) {
                                    data_m = data_m[which(data_m[, 5] >= minexp), ]
                                } else {
                                    stop(paste("No features have non-missing value in ", minexp, " samples", sep = ""))
                                }
                            }
                        }

                        numcols = dim(data_m)[2]
                        data_m_int = data_m[, -c(1:5, (numcols - 8):numcols)]
                        numsamps = dim(data_m_int)[2] / num_replicates

                        maxint = apply(data_m_int, 1, function(x) {
                            max(x, na.rm = TRUE)
                        })

                        union_list[[num_pairs]] = data_m[, c(1:5)]
                        union_list[[num_pairs]] = cbind(union_list[[num_pairs]], data_m$numgoodsamples)
                        union_list[[num_pairs]] = cbind(union_list[[num_pairs]], data_m$median)
                        union_list[[num_pairs]] = cbind(union_list[[num_pairs]], data_m$peak_score)
                        union_list[[num_pairs]] = cbind(union_list[[num_pairs]], data_m$Qscore)
                        union_list[[num_pairs]] = cbind(union_list[[num_pairs]], maxint)
                        union_list[[num_pairs]] = cbind(union_list[[num_pairs]], data_m_int)

                        featinfo = colnames(data_m[, c(1:4)])
                        cnames = colnames(data_m_int)

                        merge.res.colnames = c(featinfo, "NumPres.All.Samples", "NumPres.Biological.Samples", paste("median", fileroot, sep = ""), "PeakScore", "Qscore", "Max.Intensity", cnames)
                        colnames(union_list[[num_pairs]]) = as.character(merge.res.colnames)

                        finalname = paste("apLCMSfeaturetable_at_", p1_p2, "cor", samp.filt.thresh, fileroot, feat.filt.thresh, ".txt", sep = "")

                        # Output merge results
                        write.table(union_list[[num_pairs]], file = paste(subdir3, "/", finalname, sep = ""), sep = "\t", row.names = FALSE)


                        curres = {}
                        curres = cbind(curres, p1_p2)
                        curres = cbind(curres, dim(union_list[[num_pairs]])[1])
                        curres = cbind(curres, mean(as.numeric(union_list[[num_pairs]][, 7])))
                        curres = cbind(curres, mean(as.numeric(data_m$Qscore)))

                        curscore = (dim(union_list[[num_pairs]])[1] - (scoreweight * mean(as.numeric(union_list[[num_pairs]][, 9]))))

                        if (curscore > bestscore) {
                            bestscore = curscore
                            best_i = num_pairs
                            best_pair = p1_p2
                        }


                        curres = cbind(curres, curscore)
                        curres = as.data.frame(curres)
                        finalres = rbind(finalres, curres)

                        num_pairs = num_pairs + 1
                    }
                }
            }
        } else {
            data_rpd_all_parameters = {}
            feat.eval.all = {}
            p1_p2 = "pall"
            for (i in 1:length(alignmentresults)){
                data_rpd_all_parameters = rbind(data_rpd_all_parameters, data_rpd_all[[i]])

                feat.eval.A = feateval_list[[i]]
                feat.eval.A = feat.eval.A[which(as.numeric(feat.eval.A$median) <= feat.filt.thresh), ]

                feat.eval.all = rbind(feat.eval.all, feat.eval.A)

                print(dim(data_rpd_all[[i]]))
                print(dim(feateval_list[[i]]))
            }

            cnames1 = colnames(feateval_list[[i]])

            feat.eval.all = as.data.frame(feat.eval.all)
            data_rpd_all_parameters = as.data.frame(data_rpd_all_parameters)

            data_m = merge.Results(data_rpd_all_parameters, data_rpd_all_parameters, feat.eval.all, feat.eval.all, max.mz.diff, max.rt.diff, merge.eval.pvalue,
                alignment.tool = "apLCMS",
                numnodes = numnodes, mult.test.cor, mergecorthresh, missingvalue
            )

            numcols = dim(data_m)[2]

            data_m[, 5] = data_m[, 5] - 1
            data_m_int = data_m[, -c(1:5, (numcols - 8):numcols)]
            numsamps = dim(data_m_int)[2] / num_replicates

            if (is.na(minexp.pct) == FALSE) {
                minexp = round(minexp.pct * dim(data_m_int)[2])

                if (length(which(data_m[, 5] >= minexp)) > 0) {
                    data_m = data_m[which(data_m[, 5] >= minexp), ]
                } else {
                    stop(paste("No features have non-missing value in ", minexp, " samples", sep = ""))
                }
            }

            numcols = dim(data_m)[2]

            data_m_int = data_m[, -c(1:5, (numcols - 8):numcols)]
            numsamps = dim(data_m_int)[2] / num_replicates

            maxint = apply(data_m_int, 1, function(x) {
                max(x, na.rm = TRUE)
            })


            union_list[[num_pairs]] = data_m[, c(1:5)]
            union_list[[num_pairs]] = cbind(union_list[[num_pairs]], data_m$numgoodsamples)
            union_list[[num_pairs]] = cbind(union_list[[num_pairs]], data_m$median)
            union_list[[num_pairs]] = cbind(union_list[[num_pairs]], data_m$peak_score)
            union_list[[num_pairs]] = cbind(union_list[[num_pairs]], data_m$Qscore)
            union_list[[num_pairs]] = cbind(union_list[[num_pairs]], maxint)
            union_list[[num_pairs]] = cbind(union_list[[num_pairs]], data_m_int)

            featinfo = colnames(data_m[, c(1:4)])
            cnames = colnames(data_m_int)

            merge.res.colnames = c(featinfo, "NumPres.All.Samples", "NumPres.Biological.Samples", paste("median", fileroot, sep = ""), "PeakScore", "Qscore", "Max.Intensity", cnames)
            colnames(union_list[[num_pairs]]) = as.character(merge.res.colnames)

            finalname = paste("apLCMSfeaturetable_at_", p1_p2, "cor", samp.filt.thresh, fileroot, feat.filt.thresh, ".txt", sep = "")

            # Output merge results
            write.table(union_list[[num_pairs]], file = paste(subdir3, "/", finalname, sep = ""), sep = "\t", row.names = FALSE)

            curres = {}
            curres = cbind(curres, p1_p2)
            curres = cbind(curres, dim(union_list[[num_pairs]])[1])
            curres = cbind(curres, mean(as.numeric(union_list[[num_pairs]][, 7])))
            curres = cbind(curres, mean(as.numeric(data_m$Qscore)))

            curscore = (dim(union_list[[num_pairs]])[1] - (scoreweight * mean(as.numeric(union_list[[num_pairs]][, 9]))))

            if (curscore > bestscore) {
                bestscore = curscore
                best_i = num_pairs
                best_pair = p1_p2
            }

            curres = cbind(curres, curscore)
            curres = as.data.frame(curres)
            finalres = rbind(finalres, curres)

            num_pairs = num_pairs + 1
        }

        finalres = as.data.frame(finalres)

        if (merge.pairwise == TRUE) {
            colnames(finalres) = c("Parameter Combination", "Number of Features", "median PID/CV between sample replicates", "mean Qscore (Quality score)", "Parameter score")
            write.table(finalres, file = paste(xMSanalyzer.outloc, "/apLCMS_with_xMSanalyzer_merge_summary.txt", sep = ""), sep = "\t", row.names = FALSE)
        }

        print("Most optimal feature setting:")
        print(best_pair)
        cat("\n")

        cat("\n")
        print(paste("********Stage 3b: Generating final (pre-batcheffect correction) untargeted and targeted feature tables using ", best_pair, " results******", sep = ""))
        cat("\n")

        # Stage 3b: Generate final feature tables with quality assessments
        # This stage processes the best parameter combination to create untargeted and targeted feature tables
        
        d1 = union_list[[best_i]]
        d1 = unique(d1)

        # Sample subset selection for EIC visualization (max 30 samples)
        num_samples = dim(d1)[2] - 10
        uniq_samp_ind = seq(1, num_samples, num_replicates)
        num_EIC = min(30, num_samples)
        num_EIC = (num_EIC) * (1 / num_replicates)
        samp_ind = sample(uniq_samp_ind, size = num_EIC)
        samp_ind = samp_ind[order(samp_ind)]
        samp_ind1 = samp_ind + 1
        samp_ind2 = {}
        if (num_replicates >= 3) {
            samp_ind2 = samp_ind + 2
        }
        samp_ind = c(samp_ind, samp_ind1, samp_ind2)
        samp_ind = samp_ind[order(samp_ind)]

        temp_qres = {}

        # Rename Max.Intensity column for consistency
        cnames = colnames(d1)
        cnames[10] = "Max.Intensity"
        colnames(d1) = cnames
        d1 = as.data.frame(d1)
        d1 = unique(d1)

        # Start PDF output for quality evaluation plots
        pdf(file = paste(subdir4a, "/QE_plots_All_samples_RAW.pdf", sep = ""))
        time_thresh = NA

        # Estimate and filter void volume time threshold
        if (is.na(void.vol.timethresh) == FALSE) {
            dfirst15 = d1[which(d1$time < void.vol.timethresh), ]

            if (nrow(dfirst15) > 1) {
                ind1 = which(dfirst15$Max.Intensity == max(dfirst15$Max.Intensity))[1]

                time_thresh = dfirst15$time[ind1]

                time_thresh = time_thresh - (0.30 * time_thresh)

                time_thresh = round(time_thresh, 1)

                plot(dfirst15$time, dfirst15$Max.Intensity, xlab = "Time (s)", col = "brown", ylab = "Max intensity \nacross all samples", main = paste("Estimated void volume time: ", time_thresh, " s", sep = ""))
                abline(v = time_thresh, col = 4, lty = 3)

                d1 = d1[which(d1$time >= time_thresh), ]

                print("Estimated void volume time cutoff")
                print(time_thresh)
            } else {
                print("No features eluting before void volume time cutoff")
            }
            finalname = paste("featuretable_", best_pair, "_cor", samp.filt.thresh, fileroot, feat.filt.thresh, "_voidtimefilt.txt", sep = "")
        } else {
            finalname = paste("featuretable_", best_pair, "_cor", samp.filt.thresh, fileroot, feat.filt.thresh, ".txt", sep = "")
        }

        d1_int = round(d1[, -c(1:10)], 0)

        rsqres_list = evaluate.Samples(d1_int, num_replicates, alignment.tool = NA, cormethod, missingvalue, ignore.missing)
        rsqres = as.data.frame(rsqres_list$cor.matrix)
        rsqres = as.data.frame(rsqres)
        snames = colnames(d1_int)
        snames_1 = snames[seq(1, length(snames), num_replicates)]
        rownames(rsqres) = snames_1
        pcor_outfile = paste(subdir4a, "/Pairwise_Pearson_correlation_technical_replicates.txt", sep = "")
        write.table(rsqres, pcor_outfile, sep = "\t", row.names = TRUE)


        if (is.na(sample_info_file) == FALSE && sample_info_file != "NA") {
            sampleid_mapping[, 1] = gsub(sampleid_mapping[, 1], pattern = filepattern, replacement = "", ignore.case = TRUE)
            cnames = colnames(data_m)

            sampleid_mapping[, 2] = tolower(sampleid_mapping[, 2])

            qc_label = tolower(qc_label)

            cnames = gsub(cnames, pattern = filepattern, replacement = "", ignore.case = TRUE)
            colnames(data_m) = cnames

            class_labels = as.factor(sampleid_mapping[, 2])

            if (is.na(qc_label) == FALSE) {
                qc_label = tolower(qc_label)
                qc_label_check = gregexpr(pattern = qc_label, text = sampleid_mapping[, 2])

                qc_index = which(qc_label_check > 0)

                if (length(qc_index) > 0) {
                    d1_int_qc = d1_int[, qc_index]

                    print("QC file index")
                    print(qc_index)

                    rsqres_listQC = evaluate.Samples(d1_int_qc, numreplicates = length(qc_index), alignment.tool = NA, cormethod, missingvalue, ignore.missing)

                    rsqres_listQC$cor.matrix = round(rsqres_listQC$cor.matrix, 2)

                    r1 = matrix(0, nrow = length(qc_index), ncol = length(qc_index))
                    diag(r1) = 1

                    start_count = 0
                    for (r1_row in 1:(length(qc_index) - 1)) {
                        r1[r1_row, c((r1_row + 1):length(qc_index))] = rsqres_listQC$cor.matrix[, (start_count + 1):(start_count + length(qc_index) - r1_row)]


                        start_count = (start_count + length(qc_index) - r1_row)
                    }

                    r1[lower.tri(r1)] = NA

                    TIC = vector("list", length(qc_index))

                    for (qc_i in 1:length(qc_index)) {
                        TIC[[qc_i]] = cbind(d1$time, d1_int_qc[, qc_i])
                    }
                } else {
                    print("No matches found for the QC samples.")
                    qc_label = NA
                }
            }
        }

        if (num_replicates > 2) {
            max_rep_mean_cor = apply(rsqres, 1, max)

            max_rep_mean_cor = as.data.frame(max_rep_mean_cor)
        } else {
            max_rep_mean_cor = rsqres
        }

        d1 = cbind(d1[, c(1:10)], d1_int)
        rm(d1_int)

        cat("\n")
        print(paste("********Stage 4a: Performing QC checks using ", best_pair, " results******", sep = ""))

        cat("\n")
        Sys.sleep(1)

        print("Dim data after void time filtering")
        print(dim(d1))

        # Stage 4a: Generate quality control plots and metrics
        # This section creates histograms and visualizations to assess data quality
        
        max_ylim = nrow(d1) + 100
        num_features = nrow(d1)

        # Generate histograms for CV/PID distribution across features
        par(mfrow = c(1, 2))
        if (num_replicates > 2) {
            rep_cv = d1$median_CV

            rep_cv_ylab = "CV"

            h1 = hist(d1$median_CV, breaks = seq(0, max(d1$median_CV, na.rm = TRUE) + 10, 10), main = paste("Histogram median CV \n (using all ", num_features, " features)", sep = ""), col = "brown", xlab = "median CV%", ylab = "Number of features", cex.main = 0.7, ylim = c(0, max_ylim))
            lab_text = paste(h1$breaks, "-", h1$breaks + 10, sep = "")
        } else {
            rep_cv = d1$median_PID

            rep_cv_ylab = "PID"

            h1 = hist(d1$median_PID, breaks = seq(0, max(d1$median_PID, na.rm = TRUE) + 10, 10), main = paste("Histogram median CV \n (using all ", num_features, " features)", sep = ""), col = "brown", xlab = "median PID%", ylab = "Number of features", cex.main = 0.7, ylim = c(0, max_ylim))
            lab_text = paste(h1$breaks, "-", h1$breaks + 10, sep = "")
        }
        lab_text = paste(h1$breaks, "-", h1$breaks + 10, sep = "")

        if (num_replicates > 2) {
            pie(h1$counts, col = rainbow(length(h1$counts)), labels = lab_text, main = paste("Pie chart of median CVs (%) \n using all ", num_features, " features\n; average=", round(mean(d1$median_CV), 2), sep = ""), cex.main = 0.7)
        } else {
            pie(h1$counts, col = rainbow(length(h1$counts)), labels = lab_text, main = paste("Pie chart of median PIDs (%) \n using all ", num_features, " features\n; average=", round(mean(d1$median_PID), 2), sep = ""), cex.main = 0.7)
        }

        par(mfrow = c(1, 1))

        hist(d1$NumPres.All.Samples, main = "Histogram NumPres.All.Samples", col = "brown", xlab = "Number of samples (including replicates) \n with non-zero intensity values", ylab = "Number of features", cex.main = 0.7, ylim = c(0, max_ylim))

        hist(d1$NumPres.Biological.Samples, main = "Histogram NumPres.Biological.Samples", col = "brown", xlab = "Number of biological samples \n with non-zero intensity values", ylab = "Number of features", cex.main = 0.7, ylim = c(0, max_ylim))

        par(mfrow = c(1, 1))

        if (num_replicates > 1) {
            min_rep_pcor = round(min(max_rep_mean_cor[, 1], na.rm = TRUE), 2)
            max_rep_pcor = round(max(max_rep_mean_cor[, 1], na.rm = TRUE), 2)

            if (is.na(samp.filt.thresh) == FALSE) {
                parent_bad_list = which(max_rep_mean_cor[, 1] < samp.filt.thresh)

                if (length(parent_bad_list) > 0) {
                    if (is.na(sample_info_file) == FALSE && sample_info_file != "NA") {
                        filt_samp_names = sampleid_mapping[parent_bad_list, 1]
                        filt_samp_names = paste(filt_samp_names, collapse = ";")

                        filt_samp_names = length(parent_bad_list)
                    }
                } else {
                    filt_samp_names = "None"
                }
            } else {
                filt_samp_names = "None"
            }

            hist(max_rep_mean_cor[, 1], breaks = seq(0, 1, 0.1), main = paste("Histogram for mean Pearson correlation (min: ", min_rep_pcor, "; max: ", max_rep_pcor, ") \n within technical replicates after filtering \n # of files filtered at threshold ", samp.filt.thresh, ": ", filt_samp_names, sep = ""), col = "brown", xlab = "mean replicate Correlation", ylab = "Number of samples", cex.main = 0.7)
        }



        par(mfrow = c(2, 2))

        # 5ppm
        data_a = find.Unique.mzs.sameset(dataA = d1[, c("mz", "time")], dataB = d1[, c("mz", "time")], mz.thresh = 5, time.thresh = NA, alignment.tool = NA)
        num_unique_features = nrow(data_a$uniqueA)
        total_features = nrow(d1)

        xlab2 = paste("overlapping m/z features \n based on +/- ", 5, "ppm overlap criteria", sep = "")

        temp_df = cbind(total_features, num_unique_features)

        pie_v1 = round(temp_df[1, 2] / temp_df[1, 1], 2)
        pie_v2 = 1 - pie_v1

        # Create summary data frame for unique vs overlapping features
        temp_dfA = cbind(temp_df[1, 1], temp_df[1, 2], (temp_df[1, 1] - temp_df[1, 2]))

        colnames(temp_dfA) = c("Total", "Unique", "Overlapping")

        barplot(temp_dfA, col = "brown", ylab = "Number of features", main = paste("Unique (non-overlapping) vs ", xlab2, sep = ""), cex.main = 0.8, ylim = c(0, temp_df[1, 1] + 100))

        pie_label1 = paste("Overlapping \n(", 100 * pie_v2, "%)", sep = "")
        pie_label2 = paste("Unique \n(", 100 * pie_v1, "%)", sep = "")

        pie(c(pie_v2, pie_v1), labels = c(pie_label1, pie_label2), col = c("orange", "brown"), main = paste("Unique (non-overlapping) vs ", xlab2, sep = ""), cex.main = 0.8)

        # 10ppm
        data_a = find.Unique.mzs.sameset(dataA = d1[, c("mz", "time")], dataB = d1[, c("mz", "time")], mz.thresh = 10, time.thresh = NA, alignment.tool = NA)
        num_unique_features = nrow(data_a$uniqueA)
        total_features = nrow(d1)

        xlab2 = paste("overlapping m/z features \n based on +/- ", 10, "ppm overlap criteria", sep = "")

        temp_df = cbind(total_features, num_unique_features)

        pie_v1 = round(temp_df[1, 2] / temp_df[1, 1], 2)
        pie_v2 = 1 - pie_v1

        # Create summary data frame for unique vs overlapping features (10ppm)
        temp_dfB = cbind(temp_df[1, 1], temp_df[1, 2], (temp_df[1, 1] - temp_df[1, 2]))

        colnames(temp_dfB) = c("Total", "Unique", "Overlapping")

        barplot(temp_dfB, col = "brown", ylab = "Number of features", main = paste("Unique (non-overlapping) vs ", xlab2, sep = ""), cex.main = 0.8, ylim = c(0, temp_df[1, 1] + 100))

        pie_label1 = paste("Overlapping \n(", 100 * pie_v2, "%)", sep = "")
        pie_label2 = paste("Unique \n(", 100 * pie_v1, "%)", sep = "")
        pie(c(pie_v2, pie_v1), labels = c(pie_label1, pie_label2), col = c("orange", "brown"), main = paste("Unique (non-overlapping) vs ", xlab2, sep = ""), cex.main = 0.8)

        par(mfrow = c(1, 1))

        hist(d1$Qscore, main = "Histogram Qscore", col = "brown", xlab = "Quality score", ylab = "Number of features", cex.main = 0.7, ylim = c(0, max_ylim))

        num_features = nrow(d1)

        d2 = d1
        d2 = as.data.frame(d2)

        plot(d2$time, d2$mz, main = "m/z vs Time", col = "brown", xlab = "Time (s)", ylab = "m/z", cex.main = 0.7)

        par(mfrow = c(1, 1))

        plot(d2$mz, d2$Max.Intensity, main = "Intensity vs m/z", col = "brown", xlab = "m/z", ylab = "Max intensity \nacross all samples/profiles", cex.main = 0.7)
        plot(d2$time, d2$Max.Intensity, main = "Intensity vs time", col = "brown", xlab = "Time (s)", ylab = "Max intensity \nacross all samples/profiles", cex.main = 0.7)

        plot(rep_cv, d2$Max.Intensity, main = paste("Intensity vs ", rep_cv_ylab, sep = ""), col = "brown", xlab = rep_cv_ylab, ylab = "Max intensity \nacross all samples/profiles", cex.main = 0.7)

        par(mfrow = c(1, 1))

        plot(d2$mz, d2$Qscore, main = "Qscore vs m/z", col = "brown", xlab = "m/z", ylab = "Qscore", cex.main = 0.7)
        plot(d2$time, d2$Qscore, main = "Qscore vs Time", col = "brown", xlab = "Time (s)", ylab = "Qscore", cex.main = 0.7)
        plot(rep_cv, d2$Qscore, main = paste("Qscore vs ", rep_cv_ylab, sep = ""), col = "brown", xlab = rep_cv_ylab, ylab = "Qscore", cex.main = 0.7)

        par(mfrow = c(1, 1))

        # Evaluate targeted features against reference m/z list
        targeted_feat_raw = eval.target.mz(dataA = d1[, -c(3:10)], refMZ = stddata, feature.eval.result = feat.eval.result, mzthresh = refMZ.mz.diff, timethresh = refMZ.time.diff, outloc = subdir4a, folderheader = "raw", xMSanalyzer.outloc = subdir4a)

        # Calculate median ppm error for m/z calibration
        median_error = median(targeted_feat_raw$delta_ppm_error, na.rm = TRUE)

        # Save pre-calibration m/z and time values
        raw_mz_time = d1[, c("mz", "time")]
        write.table(raw_mz_time, file = paste(subdir3b, "/Precalibration_mz_time.txt", sep = ""), sep = "\t", row.names = FALSE)

        # Apply m/z calibration based on median error
        d1 = get_calibrated_mz_data(dataA = d1, delta_ppm_error = median_error)

        # Save calibrated untargeted feature table
        finalname = paste("RAW_mzcalibrated_untargeted_featuretable.txt", sep = "")
        write.table(d1, file = paste(subdir3b, "/", finalname, sep = ""), sep = "\t", row.names = FALSE)

        # Evaluate targeted features after m/z calibration
        targeted_feat_calibratedmz = eval.target.calibratedmz(dataA = d1[, -c(3:10)], refMZ = stddata, feature.eval.result = feat.eval.result, mzthresh = refMZ.mz.diff, timethresh = refMZ.time.diff, outloc = subdir4a, folderheader = "RAW", xMSanalyzer.outloc = subdir4a)

        fnamesT = paste(subdir3b, "/RAW_mzcalibrated_targeted_featuretable_mz", refMZ.mz.diff, "ppm_time", refMZ.time.diff, ".txt", sep = "")
        write.table(targeted_feat_calibratedmz$targetdata, file = fnamesT, sep = "\t", row.names = FALSE)

        data_m = d1[, -c(1:10)]

        if (replacezeroswithNA == TRUE) {
            data_m = replace(as.matrix(data_m), which(data_m == 0), NA)
            d1 = cbind(d1[, c(1:10)], data_m)
        }

        counna = apply(data_m, 1, function(x) {
            length(which(is.na(x) == TRUE))
        })

        maxzeros = 1 * dim(data_m)[2]

        if (length(which(counna < maxzeros))) {
            data_m = data_m[which(counna < maxzeros), ]
        }

        maxint = apply(data_m, 1, function(x) {
            max(x, na.rm = TRUE)
        })

        maxint_ord = order(maxint, decreasing = TRUE)
        X = t(data_m)
        X = replace(as.matrix(X), which(is.na(X) == TRUE), 0)

        tic.eval(d1[, -c(1:10)], outloc = subdir4a)

        feat.eval.result = evaluate.Features(d1[, -c(5:10)],
            numreplicates = num_replicates, min.samp.percent = min.samp.percent,
            alignment.tool = "apLCMS", impute.bool = impute.bool, peak_scores = d1$PeakScore
        )

        cnames = colnames(feat.eval.result)

        s1 = "Stage 1 results: QC evaluation of invidual parameters from apLCMS"
        s2 = "Stage 2 results: filtered results from each paramter setting based on sample and feature quality (CV within replicates) checks"
        s3 = "Stage 3a results: merged results using stage 2 filtered files"
        s3b = "Stage 3b results: RAW m/z calibrated untargeted and targeted feature tables (averaged and non-averaged)"
        s4a = "Stage 4a results: QC evaluation of targeted and untargeted data before batch-effect correction"

        sm = rbind(s1, s2, s3, s3b, s4a)

        qc_res_mat = {}
        rnames_qc_results = {}
        if (is.na(sample_info_file) == FALSE && sample_info_file != "NA") {
            sampleid_mapping[, 1] = gsub(sampleid_mapping[, 1], pattern = filepattern, replacement = "", ignore.case = TRUE)
            cnames = colnames(data_m)

            cnames = gsub(cnames, pattern = filepattern, replacement = "", ignore.case = TRUE)
            colnames(data_m) = cnames

            class_labels = as.factor(sampleid_mapping[, 2])
            batch_inf = sampleid_mapping[, 3]

            batch_labels = as.factor(sampleid_mapping[, 3])

            l1 = levels(batch_labels)

            batch_levels = levels(batch_labels)
            try(pca.eval(X = X, samplelabels = batch_labels, filename = "raw", ncomp = 5, center = TRUE, scale = TRUE, legendlocation = "bottomleft", legendcex = 0.5, outloc = subdir4a), silent = TRUE)

            if (dim(sampleid_mapping)[2] < 4) {
                mod = rep(1, dim(data_m)[2])
            } else {
                mod = sampleid_mapping[, -c(1:3)]
            }

            dev.off()

            if (is.na(qc_label) == FALSE) {
                pdfname = "QE_plots_QC_samples_RAW.pdf"
                pdf(pdfname, w = 12, h = 12)

                tic = apply(d1_int_qc, 2, function(x) {
                    x = replace(x, which(x == 0), NA)
                    return(sum(x, na.rm = TRUE))
                })


                mean_tic = mean(tic)
                cv_tic = 100 * sd(tic, na.rm = TRUE) / mean(tic, na.rm = TRUE)
                main_lab = paste("Total ion intensity using all features\n for QC samples\nmean=", round(mean_tic, 2), "\n%CV total ion intensity=", round(cv_tic, 2), sep = "")

                par(mfrow = c(1, 1))
                barplot(tic, cex.names = 0.4, cex.axis = 1, main = main_lab, col = "brown", cex.main = 0.6)

                N = length(qc_index)
                cols = rainbow(length(qc_index))
                lty = 1:N
                pch = rep(15, N)
                xlim = range(sapply(TIC, function(x) range(x[, 1])))
                ylim = range(sapply(TIC, function(x) range(x[, 2])))
                plot(0, 0, type = "n", xlim = xlim, ylim = ylim, main = "Feature intensity vs Time (QC samples)", xlab = "Retention Time", ylab = "Intensity")
                for (i in 1:N) {
                    tic = TIC[[i]]
                    tic = tic[order(tic[, 1]), ]

                    points(tic[, 1], (tic[, 2]), col = cols[i], pch = pch[i], type = "l")
                }
                legend("topleft", paste(class_labels[qc_index]), col = cols, lty = lty, pch = pch, cex = 0.3)

                heatmap_cols = colorRampPalette(brewer.pal(10, "RdBu"))(256)
                heatmap_cols = rev(heatmap_cols)

                mean_all_rep_pcor = rsqres_listQC$cor.matrix[length(rsqres_listQC$cor.matrix)]
                mean_all_rep_cv = round(cv_tic, 2)

                qc_res_mat = rbind(qc_res_mat, cbind(mean_all_rep_pcor, mean_all_rep_cv))

                rnames_qc_results = c(rnames_qc_results, "RAW (all replicates)")

                cor_mainlab = paste("Pairwise Pearson correlation \n within QC samples (all replicates)\n mean: ", rsqres_listQC$cor.matrix[length(rsqres_listQC$cor.matrix)], "; range: ", min(rsqres_listQC$cor.matrix[-length(rsqres_listQC$cor.matrix)]), " to ", max(rsqres_listQC$cor.matrix[-length(rsqres_listQC$cor.matrix)]), sep = "")
                heatmap_cols = colorRampPalette(brewer.pal(10, "RdBu"))(256)
                heatmap_cols = rev(heatmap_cols)

                h73 = suppressWarnings(heatmap.2(r1, Rowv = NULL, Colv = NULL, col = heatmap_cols, scale = "none", key = TRUE, symkey = FALSE, density.info = "none", trace = "none", cexRow = 0.7, cexCol = 0.7, xlab = "", ylab = "", main = cor_mainlab, cex.main = 0.8))

                d1_qc = cbind(d1[, c(1:10)], d1_int_qc)

                targeted_feat_calibratedmzQC = eval.target.calibratedmz(dataA = d1_qc[, -c(3:10)], refMZ = stddata, feature.eval.result = feat.eval.result, mzthresh = refMZ.mz.diff, timethresh = refMZ.time.diff, outloc = subdir4a, folderheader = "rawQC", xMSanalyzer.outloc = subdir4a)
                try(dev.off(), silent = TRUE)
            }

            # Summarize technical replicates if requested
            # AC pipeline: Average first, then ComBat
            if (summarize.replicates == TRUE) {
                Ymat = rep(1, dim(d1[, -c(1:10)])[1])

                if (num_replicates > 1) {
                    if (data.norm.pipeline == "AC") {
                        # Subset sample metadata to one entry per biological sample
                        sampleid_mapping = sampleid_mapping[seq(1, dim(d1[, -c(1:10)])[2], num_replicates), ]
                        batch_inf = batch_inf[seq(1, dim(d1[, -c(1:10)])[2], num_replicates)]
                        mod = mod[seq(1, dim(d1[, -c(1:10)])[2], num_replicates)]
                        batch_labels = batch_labels[seq(1, dim(d1[, -c(1:10)])[2], num_replicates)]
                        l1 = levels(batch_labels)

                        # Summarize replicates using median or mean
                        data_matrix = data_summarize(
                            Xmat = d1[, -c(3:10)], Ymat = NA, feature_table_file = NA, parentoutput_dir = subdir3b, class_labels_file = NA, num_replicates = num_replicates, summarize.replicates = summarize.replicates,
                            summary.method = summary.method, missing.val = missingvalue, rep.num.max.missing.thresh = rep.num.max.missing.thresh, summary.na.replacement = summary.na.replacement, num_nodes = numnodes
                        )

                        check_bad_feats_allzeros = apply(data_matrix[, -c(1:2)], 1, sum)
                        bad_feats_allzeros_index = which(check_bad_feats_allzeros == 0)

                        if (length(bad_feats_allzeros_index) > 0) {
                            data_matrix = data_matrix[-bad_feats_allzeros_index, ]

                            d1 = d1[-bad_feats_allzeros_index, ]
                        }

                        d1 = cbind(d1[, c(1:10)], data_matrix[, -c(1:2)])

                        d1_int = d1[, -c(1:10)]



                        X = t(data_matrix[, -c(1:2)])

                        data_m = data_matrix[, -c(1:2)]


                        num_replicates = 1

                        sampleid_mapping[, 1] = gsub(sampleid_mapping[, 1], pattern = filepattern, replacement = "", ignore.case = TRUE)
                        cnames = colnames(data_m)

                        cnames = gsub(cnames, pattern = filepattern, replacement = "", ignore.case = TRUE)
                        colnames(data_m) = cnames

                        class_labels = as.factor(sampleid_mapping[, 2])

                        pdfname = paste(subdir4a, "/QE_plots_All_samples_RAW_replicate ", summary.method, " summarization.pdf", sep = "")
                        pdf(pdfname, w = 12, h = 12)

                        d1_int_qc = d1_int
                        all_index = seq(1, dim(d1_int)[2])

                        TIC = vector("list", length(all_index))

                        for (qc_i in 1:length(all_index)) {
                            TIC[[qc_i]] = cbind(d1$time, d1_int_qc[, qc_i])
                        }

                        N = length(all_index)
                        cols = rainbow(length(all_index))
                        lty = 1:N
                        pch = rep(15, N)
                        xlim = range(sapply(TIC, function(x) range(x[, 1])))
                        ylim = range(sapply(TIC, function(x) range(x[, 2])))
                        plot(0, 0, type = "n", xlim = xlim, ylim = ylim, main = "Feature intensity vs Time \n(all samples replicates summarized)", xlab = "Retention Time", ylab = "Intensity")
                        for (i in 1:N) {
                            tic = TIC[[i]]
                            tic = tic[order(tic[, 1]), ]

                            points(tic[, 1], (tic[, 2]), col = cols[i], pch = pch[i], type = "l")
                        }
                        legend("topleft", paste(class_labels[all_index]), col = cols, lty = lty, pch = pch, cex = 0.3)


                        tic = apply(d1_int_qc, 2, function(x) {
                            x = replace(x, which(x == 0), NA)
                            return(sum(x, na.rm = TRUE))
                        })


                        mean_tic = mean(tic)

                        cv_tic = 100 * sd(tic, na.rm = TRUE) / mean(tic, na.rm = TRUE)

                        main_lab = paste("Total ion intensity using all features\n for all samples (replicate ", summary.method, " summarization)\nmean=", round(mean_tic, 2), "\n%CV total ion intensity=", round(cv_tic, 2), sep = "")

                        par(mfrow = c(1, 1))
                        barplot(tic, cex.names = 0.4, cex.axis = 1, main = main_lab, col = "brown", cex.main = 0.6)


                        rsqres_listQC = evaluate.Samples(d1_int_qc, numreplicates = length(all_index), alignment.tool = NA, cormethod, missingvalue, ignore.missing)

                        rsqres_listQC$cor.matrix = round(rsqres_listQC$cor.matrix, 2)

                        mean_avg_raw_pcor = rsqres_listQC$cor.matrix[length(rsqres_listQC$cor.matrix)]
                        mean_avg_raw_cv = round(cv_tic, 2)

                        r2 = matrix(0, nrow = length(all_index), ncol = length(all_index))
                        diag(r2) = 1
                        start_count = 0
                        for (r1_row in 1:(length(all_index) - 1)) {
                            r2[r1_row, c((r1_row + 1):length(all_index))] = rsqres_listQC$cor.matrix[, (start_count + 1):(start_count + length(all_index) - r1_row)]
                            start_count = (start_count + length(all_index) - r1_row)
                        }

                        heatmap_cols = colorRampPalette(brewer.pal(10, "RdBu"))(256)
                        heatmap_cols = rev(heatmap_cols)

                        r2[lower.tri(r2)] = NA

                        cor_mainlab = paste("Pairwise Pearson correlation \n within all samples (post replicate ", summary.method, " summarization) \n mean: ", rsqres_listQC$cor.matrix[length(rsqres_listQC$cor.matrix)], "; range: ", min(rsqres_listQC$cor.matrix[-length(rsqres_listQC$cor.matrix)]), " to ", max(rsqres_listQC$cor.matrix[-length(rsqres_listQC$cor.matrix)]), sep = "")

                        h73 = suppressWarnings(heatmap.2(r2, Rowv = NULL, Colv = NULL, col = heatmap_cols, scale = "none", key = TRUE, symkey = FALSE, density.info = "none", trace = "none", cexRow = 0.7, cexCol = 0.7, xlab = "", ylab = "", main = cor_mainlab, cex.main = 0.8))

                        d1_qc = cbind(d1[, c(1:10)], d1_int_qc)

                        targeted_feat_calibratedmzAvg = eval.target.calibratedmz(dataA = d1_qc[, -c(3:10)], refMZ = stddata, feature.eval.result = feat.eval.result, mzthresh = refMZ.mz.diff, timethresh = refMZ.time.diff, outloc = subdir4a, folderheader = "rawQCavg", xMSanalyzer.outloc = subdir4a)
                        try(dev.off(), silent = TRUE)

                        rm(d1_qc)
                        rm(d1_int_qc)

                        if (is.na(qc_label) == FALSE) {
                            qc_label = tolower(qc_label)
                            qc_label_check = gregexpr(pattern = qc_label, text = sampleid_mapping[, 2])

                            qc_index = which(qc_label_check > 0)

                            if (length(qc_index) > 0) {
                                pdfname = paste(subdir4a, "/QE_plots_QCsamples_RAW_replicate_", summary.method, " summarization.pdf", sep = "")
                                pdf(pdfname, w = 12, h = 12)

                                d1_int_qc = d1_int[, qc_index]

                                TIC = vector("list", length(qc_index))

                                for (qc_i in 1:length(qc_index)) {
                                    TIC[[qc_i]] = cbind(d1$time, d1_int_qc[, qc_i])
                                }

                                N = length(qc_index)
                                cols = rainbow(length(qc_index))
                                lty = 1:N
                                pch = rep(15, N)
                                xlim = range(sapply(TIC, function(x) range(x[, 1])))
                                ylim = range(sapply(TIC, function(x) range(x[, 2])))
                                plot(0, 0, type = "n", xlim = xlim, ylim = ylim, main = paste("Feature intensity vs Time \n(QC samples; replicate ", summary.method, " summarization)", sep = ""), xlab = "Retention Time", ylab = "Intensity")
                                for (i in 1:N) {
                                    tic = TIC[[i]]
                                    tic = tic[order(tic[, 1]), ]

                                    points(tic[, 1], (tic[, 2]), col = cols[i], pch = pch[i], type = "l")
                                }

                                legend("topleft", paste(class_labels[qc_index]), col = cols, lty = lty, pch = pch, cex = 0.3)

                                print("QC file index")
                                print(qc_index)

                                tic = apply(d1_int_qc, 2, function(x) {
                                    x = replace(x, which(x == 0), NA)
                                    return(sum(x, na.rm = TRUE))
                                })


                                mean_tic = mean(tic)

                                cv_tic = 100 * sd(tic, na.rm = TRUE) / mean(tic, na.rm = TRUE)

                                main_lab = paste("Total ion intensity using all features\n for QC samples (replicate ", summary.method, " summarization)\nmean=", round(mean_tic, 2), "\n%CV total ion intensity=", round(cv_tic, 2), sep = "")

                                par(mfrow = c(1, 1))
                                barplot(tic, cex.names = 0.4, cex.axis = 1, main = main_lab, col = "brown", cex.main = 0.6)

                                rsqres_listQC = evaluate.Samples(d1_int_qc, numreplicates = length(qc_index), alignment.tool = NA, cormethod, missingvalue, ignore.missing)

                                rsqres_listQC$cor.matrix = round(rsqres_listQC$cor.matrix, 2)

                                mean_avg_raw_pcor = rsqres_listQC$cor.matrix[length(rsqres_listQC$cor.matrix)]
                                mean_avg_raw_cv = round(cv_tic, 2)

                                qc_res_mat = rbind(qc_res_mat, cbind(mean_avg_raw_pcor, mean_avg_raw_cv))

                                if (summary.method == "mean") {
                                    rnames_qc_results = c(rnames_qc_results, "RAW after averaging")
                                } else {
                                    rnames_qc_results = c(rnames_qc_results, "RAW after median summarization")
                                }
                                r2 = matrix(0, nrow = length(qc_index), ncol = length(qc_index))

                                diag(r2) = 1

                                start_count = 0
                                for (r1_row in 1:(length(qc_index) - 1))
                                {
                                    r2[r1_row, c((r1_row + 1):length(qc_index))] = rsqres_listQC$cor.matrix[, (start_count + 1):(start_count + length(qc_index) - r1_row)]


                                    start_count = (start_count + length(qc_index) - r1_row) 
                                }
                                heatmap_cols = colorRampPalette(brewer.pal(10, "RdBu"))(256)
                                heatmap_cols = rev(heatmap_cols)

                                r2[lower.tri(r2)] = NA 

                                cor_mainlab = paste("Pairwise Pearson correlation \n within QC samples (averaged) \n mean: ", rsqres_listQC$cor.matrix[length(rsqres_listQC$cor.matrix)], "; range: ", min(rsqres_listQC$cor.matrix[-length(rsqres_listQC$cor.matrix)]), " to ", max(rsqres_listQC$cor.matrix[-length(rsqres_listQC$cor.matrix)]), sep = "")

                                h73 = suppressWarnings(heatmap.2(r2, Rowv = NULL, Colv = NULL, col = heatmap_cols, scale = "none", key = TRUE, symkey = FALSE, density.info = "none", trace = "none", cexRow = 0.7, cexCol = 0.7, xlab = "", ylab = "", main = cor_mainlab, cex.main = 0.8))

                                d1_qc = cbind(d1[, c(1:10)], d1_int_qc)

                                targeted_feat_calibratedmzAvg = eval.target.calibratedmz(dataA = d1_qc[, -c(3:10)], refMZ = stddata, feature.eval.result = feat.eval.result, mzthresh = refMZ.mz.diff, timethresh = refMZ.time.diff, outloc = subdir4a, folderheader = "rawQCavg", xMSanalyzer.outloc = subdir4a)
                                try(dev.off(), silent = TRUE)
                            }
                        }
                    }
                }
            }

            try(dev.off(), silent = TRUE)

            # Stage 4b: Apply ComBat batch effect correction if multiple batches detected #########################################################################################
            if (length(batch_levels) > 1) {
                cat("\n")
                print(paste("Stage 4b: ComBat processing and post-ComBat QC evaluation using ", best_pair, " results", sep = ""))
                cat("\n")

                if (summarize.replicates == FALSE) {
                    pdf(file = paste(subdir4b, "/QE_plots_All_samples_ComBat.pdf", sep = ""))
                } else {
                    if (summarize.replicates == TRUE && data.norm.pipeline == "AC") {
                        if (summary.method == "mean") {
                            pdf(file = paste(subdir4b, "/QE_plots_All_samples_1averaged_2ComBat.pdf", sep = ""))
                        } else {
                            pdf(file = paste(subdir4b, "/QE_plots_All_samples_1mediansummarized_2ComBat.pdf", sep = ""))
                        }
                    } else {
                        pdf(file = paste(subdir4b, "/QE_plots_All_samples_ComBat.pdf", sep = ""))
                    }
                }

                # Prepare data for ComBat batch correction
                if (is.na(missingvalue) == FALSE) {
                    if (replacezeroswithNA == TRUE) {
                        data_m_na = replace(as.matrix(data_m), which(data_m == missingvalue), NA)
                        d1 = cbind(d1[, c(1:10)], data_m_na)

                        sum_check = apply(data_m_na, 1, function(x) {
                            length(which(is.na(x) == FALSE))
                        })

                        if (length(which(sum_check < minexp)) > 0) {
                            data_m_na = data_m_na[-which(sum_check < minexp), ]
                            d1 = d1[-which(sum_check < minexp), ]
                        }

                        if (summarize.replicates == TRUE) {
                            print(paste("Number of features after minexp ", minexp, " filtering post-averaging", sep = ""))
                            print(dim(data_m)[1])
                        }
                    } else {
                        data_m_na = data_m
                    }
                } else {
                    data_m_na = data_m
                    sum_check = apply(data_m_na, 1, function(x) {
                        length(which(is.na(x) == FALSE))
                    })

                    if (length(which(sum_check < minexp)) > 0) {
                        data_m_na = data_m_na[-which(sum_check < minexp), ]
                        d1 = d1[-which(sum_check < minexp), ]
                    }

                    if (summarize.replicates == TRUE) {
                        print(paste("Number of features after minexp ", minexp, " filtering post-averaging", sep = ""))
                        print(dim(data_m)[1])
                    }
                }

                # Apply ComBat batch correction using empirical Bayes
                adjdata = try(sva::ComBat(dat = data_m_na, batch = batch_inf, mod = mod, par.prior = TRUE), silent = TRUE)

                # Fallback to MetabComBat if sva::ComBat fails
                if (is(adjdata, "try-error")) {
                    print("Dim input")
                    print(dim(data_m_na))
                    print(dim(d1)[1])
                    data_m1 = cbind(d1[, c(1:4)], data_m_na)
                    adjdata = MetabComBat(dat = data_m1, saminfo = sampleid_mapping, par.prior = T, filter = F, write = F, prior.plots = F)
                    print(adjdata[1:3, 1:5])
                    adjdata = adjdata[, -c(1:4)]
                }

                # Calculate maximum intensity per feature
                maxint = apply(adjdata, 1, function(x) {
                    max(x, na.rm = TRUE)
                })

                # Clean up adjusted data: replace NA with missingvalue and set negative values to 0
                adjdata2 = replace(as.matrix(adjdata), which(is.na(adjdata) == TRUE), missingvalue)
                adjdata2 = replace(as.matrix(adjdata2), which(adjdata2 < 0), 0)

                # Round adjusted data and combine with feature metadata
                adjdata2 = round(adjdata2, 1)
                adjdata2 = cbind(d1[, c(1:4)], adjdata2)



                adjdata2$time = round(adjdata2$time, 1)
                adjdata2$mz = round(adjdata2$mz, 4)

                if (impute.bool == "TRUEBfsfs1" & summarize.replicates == TRUE) {
                    expression_xls = paste(xMSanalyzer.outloc, "/ComBat_mzcalibrated_untargeted_imputed_averaged_featuretable.txt", sep = "")
                } else {
                    if (impute.bool == "TRUEBfsfs1" & summarize.replicates == FALSE) {
                        expression_xls = paste(xMSanalyzer.outloc, "/ComBat_mzcalibrated_untargeted_imputed_featuretable.txt", sep = "")
                    } else {
                        if (impute.bool == FALSE & summarize.replicates == TRUE) {
                            expression_xls = paste(xMSanalyzer.outloc, "/ComBat_mzcalibrated_untargeted_averaged_featuretable.txt", sep = "")
                        } else {
                            if (impute.bool == FALSE & summarize.replicates == FALSE) {
                                expression_xls = paste(xMSanalyzer.outloc, "/ComBat_mzcalibrated_untargeted_featuretable.txt", sep = "")
                            }
                        }
                    }
                }

                if (summarize.replicates == TRUE && data.norm.pipeline == "AC") {
                    if (summary.method == "mean") {
                        expression_xls = paste(subdir4b, "/ComBat_mzcalibrated_untargeted_averaged_featuretable.txt", sep = "")
                    } else {
                        if (summary.method == "median") {
                            expression_xls = paste(subdir4b, "/ComBat_mzcalibrated_untargeted_mediansummarized_featuretable.txt", sep = "")
                        }
                    }
                } else {
                    expression_xls = paste(subdir4b, "/ComBat_mzcalibrated_untargeted_featuretable.txt", sep = "")
                }

                cnames = colnames(feat.eval.result)

                feat.eval.result = apply(feat.eval.result, 2, as.numeric)
                feat.eval.result = as.data.frame(feat.eval.result)
                numpeaks = apply(adjdata2[, -c(1:4)], 1, countpeaks)

                maxint = apply(adjdata2[, -c(1:4)], 1, function(x) {
                    max(x, na.rm = TRUE)
                })


                feat.eval.result = evaluate.Features(adjdata2,
                    numreplicates = num_replicates, min.samp.percent = min.samp.percent,
                    alignment.tool = "apLCMS", impute.bool = impute.bool, peak_scores = d1$PeakScore
                )

                adjdata2 = cbind(
                    adjdata2[, c(1:4)], numpeaks, feat.eval.result$numgoodsamples, feat.eval.result$median,
                    d1$PeakScore, feat.eval.result$Qscore, maxint, adjdata2[, -c(1:4)]
                )

                colnames(adjdata2) = colnames(d1)
                setwd(subdir4b)
                write.table(adjdata2, file = expression_xls, sep = "\t", row.names = FALSE)

                tic.eval(adjdata2[, -c(1:10)], outloc = subdir4b)

                X = t(adjdata2[, -c(1:10)])


                X = as.matrix(X)
                X = replace(as.matrix(X), which(is.na(X) == TRUE), 0)
                try(pca.eval(X, samplelabels = batch_labels, filename = "ComBat", ncomp = 5, center = TRUE, scale = TRUE, legendlocation = "topright", legendcex = 0.5, outloc = subdir4b), silent = TRUE)

                targeted_feat_combat = eval.target.calibratedmz(dataA = adjdata2[, -c(3:10)], refMZ = stddata, feature.eval.result = feat.eval.result, mzthresh = refMZ.mz.diff, timethresh = refMZ.time.diff, outloc = subdir4b, folderheader = "ComBat", xMSanalyzer.outloc = subdir4b)

                fnamesT = paste(subdir4b, "/ComBat_mzcalibrated_targeted_featuretable_mz", refMZ.mz.diff, "ppm_time", refMZ.time.diff, ".txt", sep = "")
                write.table(targeted_feat_combat$targetdata, file = fnamesT, sep = "\t", row.names = FALSE)

                s4b = "Stage 4b results: Batch-effect evaluation post ComBat and QC evaluation of targeted data post batch-effect correction"
                sm = rbind(sm, s4b)
            } else {
                print("Only one batch found. Skipping Stage 4b.")
                adjdata2 = d1

                adjdata2 = replace(as.matrix(adjdata2), which(is.na(adjdata2) == TRUE), missingvalue)
                adjdata2 = replace(as.matrix(adjdata2), which(adjdata2 < 0), 0)

                targeted_feat_combat = targeted_feat_raw
            }
        } else {
            adjdata2 = d1
            targeted_feat_combat = targeted_feat_raw

            adjdata2 = replace(as.matrix(adjdata2), which(is.na(adjdata2) == TRUE), missingvalue)
            adjdata2 = replace(as.matrix(adjdata2), which(adjdata2 < 0), 0)
        }

        try(dev.off(), silent = TRUE)

        # Stage 4: Batch-effect evaluation and quality control #########################################################################################
        # This section evaluates batch-effect correction and assesses data quality using QC samples
        if (length(batch_levels) > 1) {
            if (is.na(qc_label) == FALSE) {
                qc_label = tolower(qc_label)
                d1_int = adjdata2[, -c(1:10)]
                qc_label_check = gregexpr(pattern = qc_label, text = sampleid_mapping[, 2])

                qc_index = which(qc_label_check > 0)

                print(qc_index)
                if (length(qc_index) > 0) {
                    if (summarize.replicates == TRUE && data.norm.pipeline == "AC") {
                        if (summary.method == "mean") {
                            mainlab_C = "Replicate averaging+ComBat"
                            pdfname = paste(subdir4b, "/QE_plots_QCsamples_1averaged_2ComBat.pdf", sep = "")
                        } else {
                            if (summary.method == "median") {
                                mainlab_C = "Replicate median summarization+ComBat"
                                pdfname = paste(subdir4b, "/QE_plots_QCsamples_1mediansummarized_2ComBat.pdf", sep = "")
                            }
                        }
                    } else {
                        mainlab_C = "ComBat"
                        pdfname = paste(subdir4b, "/QE_plots_QCsamples_ComBat.pdf", sep = "")
                    }
                    pdf(pdfname, w = 12, h = 12)

                    d1_int_qc = d1_int[, qc_index]

                    TIC = vector("list", length(qc_index))

                    for (qc_i in 1:length(qc_index)) {
                        TIC[[qc_i]] = cbind(d1$time, d1_int_qc[, qc_i])
                    }

                    N = length(qc_index)
                    cols = rainbow(length(qc_index))
                    lty = 1:N
                    pch = rep(15, N)
                    xlim = range(sapply(TIC, function(x) range(x[, 1])))
                    ylim = range(sapply(TIC, function(x) range(x[, 2])))
                    plot(0, 0, type = "n", xlim = xlim, ylim = ylim, main = paste("Feature intensity vs Time \n(QC samples ", mainlab_C, ")", sep = ""), xlab = "Retention Time", ylab = "Intensity")
                    for (i in 1:N) {
                        tic = TIC[[i]]
                        tic = tic[order(tic[, 1]), ]

                        points(tic[, 1], (tic[, 2]), col = cols[i], pch = pch[i], type = "l")
                    }
                    legend("topleft", paste(class_labels[qc_index]), col = cols, lty = lty, pch = pch, cex = 0.3)



                    print("QC file index")
                    print(qc_index)

                    tic = apply(d1_int_qc, 2, function(x) {
                        x = replace(x, which(x == 0), NA)
                        return(sum(x, na.rm = TRUE))
                    })


                    mean_tic = mean(tic)

                    cv_tic = 100 * sd(tic, na.rm = TRUE) / mean(tic, na.rm = TRUE)

                    main_lab = paste("Total ion intensity using all features\n for QC samples after ", mainlab_C, ")", "\nmean=", round(mean_tic, 2), "\n%CV total ion intensity=", round(cv_tic, 2), sep = "")

                    par(mfrow = c(1, 1))
                    barplot(tic, cex.names = 0.4, cex.axis = 1, main = main_lab, col = "brown", cex.main = 0.6)

                    rsqres_listQC = evaluate.Samples(d1_int_qc, numreplicates = length(qc_index), alignment.tool = NA, cormethod, missingvalue, ignore.missing)

                    rsqres_listQC$cor.matrix = round(rsqres_listQC$cor.matrix, 2)


                    mean_combat_pcor = rsqres_listQC$cor.matrix[length(rsqres_listQC$cor.matrix)]
                    mean_combat_cv = round(cv_tic, 2)

                    qc_res_mat = rbind(qc_res_mat, cbind(mean_combat_pcor, mean_combat_cv))

                    if (summarize.replicates == TRUE && data.norm.pipeline == "AC") {
                        rnames_qc_results = c(rnames_qc_results, paste(summary.method, " summarization+ComBat (AC)", sep = ""))
                    } else {
                        rnames_qc_results = c(rnames_qc_results, "ComBat")
                    }

                    r2 = matrix(0, nrow = length(qc_index), ncol = length(qc_index))

                    diag(r2) = 1

                    start_count = 0
                    for (r1_row in 1:(length(qc_index) - 1)){
                        r2[r1_row, c((r1_row + 1):length(qc_index))] = rsqres_listQC$cor.matrix[, (start_count + 1):(start_count + length(qc_index) - r1_row)]


                        start_count = (start_count + length(qc_index) - r1_row) 
                    }

                    r2[lower.tri(r2)] = NA 
                    cor_mainlab = paste("Pairwise Pearson correlation \n within QC samples (after ComBat) \n mean: ", rsqres_listQC$cor.matrix[length(rsqres_listQC$cor.matrix)], "; range: ", min(rsqres_listQC$cor.matrix[-length(rsqres_listQC$cor.matrix)]), " to ", max(rsqres_listQC$cor.matrix[-length(rsqres_listQC$cor.matrix)]), sep = "")
                    heatmap_cols = colorRampPalette(brewer.pal(10, "RdBu"))(256)
                    heatmap_cols = rev(heatmap_cols)

                    h73 = suppressWarnings(heatmap.2(r2, Rowv = NULL, Colv = NULL, col = heatmap_cols, scale = "none", key = TRUE, symkey = FALSE, density.info = "none", trace = "none", cexRow = 0.7, cexCol = 0.7, xlab = "", ylab = "", main = cor_mainlab, cex.main = 0.8))

                    d1_qc = cbind(adjdata2[, c(1:10)], d1_int_qc)

                    targeted_feat_calibratedmzComBat = eval.target.calibratedmz(dataA = d1_qc[, -c(3:10)], refMZ = stddata, feature.eval.result = feat.eval.result, mzthresh = refMZ.mz.diff, timethresh = refMZ.time.diff, outloc = subdir4a, folderheader = "ComBat", xMSanalyzer.outloc = subdir4b)
                    try(dev.off(), silent = TRUE)
                }

                if (data.norm.pipeline == "CA" && summarize.replicates == TRUE) {
                    sampleid_mapping = sampleid_mapping[seq(1, dim(adjdata2[, -c(1:10)])[2], num_replicates), ]

                    batch_inf = batch_inf[seq(1, dim(adjdata2[, -c(1:10)])[2], num_replicates)]

                    mod = mod[seq(1, dim(adjdata2[, -c(1:10)])[2], num_replicates)]

                    batch_labels = batch_labels[seq(1, dim(adjdata2[, -c(1:10)])[2], num_replicates)]

                    l1 = levels(batch_labels)

                    data_matrix = data_summarize(
                        Xmat = adjdata2[, -c(3:10)], Ymat = NA, feature_table_file = NA, parentoutput_dir = subdir4b, class_labels_file = NA, num_replicates = num_replicates, summarize.replicates = summarize.replicates,
                        summary.method = summary.method, missing.val = missingvalue, rep.num.max.missing.thresh = rep.num.max.missing.thresh, summary.na.replacement = summary.na.replacement, fileheader = "ComBat", num_nodes = numnodes
                    )

                    check_bad_feats_allzeros = apply(data_matrix[, -c(1:2)], 1, sum)
                    bad_feats_allzeros_index = which(check_bad_feats_allzeros == 0)

                    if (length(bad_feats_allzeros_index) > 0) {
                        data_matrix = data_matrix[-bad_feats_allzeros_index, ]

                        adjdata2 = adjdata2[-bad_feats_allzeros_index, ]
                    }

                    adjdata2 = cbind(adjdata2[, c(1:10)], data_matrix[, -c(1:2)])

                    d1_int = adjdata2[, -c(1:10)]
                    X = t(data_matrix[, -c(1:2)])

                    data_m = data_matrix[, -c(1:2)]

                    num_replicates = 1

                    sampleid_mapping[, 1] = gsub(sampleid_mapping[, 1], pattern = filepattern, replacement = "", ignore.case = TRUE)
                    cnames = colnames(data_m)

                    cnames = gsub(cnames, pattern = filepattern, replacement = "", ignore.case = TRUE)
                    colnames(data_m) = cnames

                    class_labels = as.factor(sampleid_mapping[, 2])

                    if (is.na(qc_label) == FALSE) {
                        qc_label = tolower(qc_label)
                        qc_label_check = gregexpr(pattern = qc_label, text = sampleid_mapping[, 2])

                        qc_index = which(qc_label_check > 0)

                        if (length(qc_index) > 0) {
                            if (summary.method == "mean") {
                                pdfname = paste(subdir4b, "/QE_plots_QCsamples_1ComBat_2averaging.pdf", sep = "")
                            } else {
                                if (summary.method == "median") {
                                    pdfname = paste(subdir4b, "/QE_plots_QCsamples_1ComBat_2mediansummarization.pdf", sep = "")
                                }
                            }

                            pdf(pdfname, w = 12, h = 12)

                            d1_int_qc = d1_int[, qc_index]

                            TIC = vector("list", length(qc_index))

                            for (qc_i in 1:length(qc_index)) {
                                TIC[[qc_i]] = cbind(d1$time, d1_int_qc[, qc_i])
                            }

                            N = length(qc_index)
                            cols = rainbow(length(qc_index))
                            lty = 1:N
                            pch = rep(15, N)
                            xlim = range(sapply(TIC, function(x) range(x[, 1])))
                            ylim = range(sapply(TIC, function(x) range(x[, 2])))
                            main_text = paste("Feature intensity vs Time \n(QC samples ComBat+replicate ", summary.method, " summarization)", sep = "")
                            plot(0, 0, type = "n", xlim = xlim, ylim = ylim, main = main_text, xlab = "Retention Time", ylab = "Intensity")
                            for (i in 1:N) {
                                tic = TIC[[i]]
                                tic = tic[order(tic[, 1]), ]

                                points(tic[, 1], (tic[, 2]), col = cols[i], pch = pch[i], type = "l")
                            }
                            legend("topleft", paste(class_labels[qc_index]), col = cols, lty = lty, pch = pch, cex = 0.3)



                            print("QC file index")
                            print(qc_index)

                            tic = apply(d1_int_qc, 2, function(x) {
                                x = replace(x, which(x == 0), NA)
                                return(sum(x, na.rm = TRUE))
                            })


                            mean_tic = mean(tic)

                            cv_tic = 100 * sd(tic, na.rm = TRUE) / mean(tic, na.rm = TRUE)

                            main_lab = paste("Total ion intensity using all features\n for QC samples (ComBat+replicate ", summary.method, " summarization)\nmean=", round(mean_tic, 2), "\n%CV total ion intensity=", round(cv_tic, 2), sep = "")

                            par(mfrow = c(1, 1))
                            barplot(tic, cex.names = 0.4, cex.axis = 1, main = main_lab, col = "brown", cex.main = 0.6)


                            rsqres_listQC = evaluate.Samples(d1_int_qc, numreplicates = length(qc_index), alignment.tool = NA, cormethod, missingvalue, ignore.missing)

                            rsqres_listQC$cor.matrix = round(rsqres_listQC$cor.matrix, 2)

                            mean_avg_raw_pcor = rsqres_listQC$cor.matrix[length(rsqres_listQC$cor.matrix)]
                            mean_avg_raw_cv = round(cv_tic, 2)

                            qc_res_mat = rbind(qc_res_mat, cbind(mean_avg_raw_pcor, mean_avg_raw_cv))

                            rnames_qc_results = c(rnames_qc_results, paste("ComBat+", summary.method, " summarization (CA)", sep = ""))

                            r2 = matrix(0, nrow = length(qc_index), ncol = length(qc_index))

                            diag(r2) = 1

                            start_count = 0
                            for (r1_row in 1:(length(qc_index) - 1)){
                                r2[r1_row, c((r1_row + 1):length(qc_index))] = rsqres_listQC$cor.matrix[, (start_count + 1):(start_count + length(qc_index) - r1_row)]


                                start_count = (start_count + length(qc_index) - r1_row) 
                            }

                            r2[lower.tri(r2)] = NA 
                            cor_mainlab = paste("Pairwise Pearson correlation \n within QC samples (ComBat+ replicate ", summary.method, " summarization) \n mean: ", rsqres_listQC$cor.matrix[length(rsqres_listQC$cor.matrix)], "; range: ", min(rsqres_listQC$cor.matrix[-length(rsqres_listQC$cor.matrix)]), " to ", max(rsqres_listQC$cor.matrix[-length(rsqres_listQC$cor.matrix)]), sep = "")
                            heatmap_cols = colorRampPalette(brewer.pal(10, "RdBu"))(256)
                            heatmap_cols = rev(heatmap_cols)

                            h73 = suppressWarnings(heatmap.2(r2, Rowv = NULL, Colv = NULL, col = heatmap_cols, scale = "none", key = TRUE, symkey = FALSE, density.info = "none", trace = "none", cexRow = 0.7, cexCol = 0.7, xlab = "", ylab = "", main = cor_mainlab, cex.main = 0.8))

                            d1_qc = cbind(d1[, c(1:10)], d1_int_qc)

                            targeted_feat_calibratedmzAvg = eval.target.calibratedmz(dataA = d1_qc[, -c(3:10)], refMZ = stddata, feature.eval.result = feat.eval.result, mzthresh = refMZ.mz.diff, timethresh = refMZ.time.diff, outloc = subdir4a, folderheader = "ComBatQCavg", xMSanalyzer.outloc = subdir4a)
                            try(dev.off(), silent = TRUE)
                        }
                    }
                }
            }
        }


        # Write QC evaluation report if QC samples were identified
        if (is.na(qc_label) == FALSE) {
            if (length(qc_res_mat) > 0) {
                colnames(qc_res_mat) = c("mean pairwise Pearson correlation within QC samples", "%CV for total ion intensity for QC samples")
                rownames(qc_res_mat) = rnames_qc_results
                write.csv(qc_res_mat, file = paste(xMSanalyzer.outloc, "/Evaluation_report_", qc_label, "_QCsamples.csv", sep = ""))
            }
        }

        print("*************Processing complete**********")
    }

    # Finalize output and cleanup
    suppressWarnings(sink(file = NULL))
    sm = as.data.frame(sm)
    colnames(sm) = "Output_description"
    setwd(xMSanalyzer.outloc)
    write.table(sm, file = "Readme.txt", sep = "\t", row.names = FALSE)
    print(paste("Processing is complete. Program results can be found at: ", xMSanalyzer.outloc, sep = ""))

    # Return comprehensive results list
    return(list(
        "apLCMS.merged.res" = union_list, "apLCMS.ind.res" = data_rpd_all, "apLCMS.ind.res.filtered" = data_rpd, "final.feat.table.annot" = annotres_list, "feat.eval.ind" = feateval_list, "sample.eval.ind" = rsqres_list, "final.feat.table.raw" = d1, "final.feat.table.combat" = adjdata2,
        "final.targeted.feat.table.raw" = targeted_feat_raw, "final.targeted.feat.table.combat" = targeted_feat_combat
    ))
}