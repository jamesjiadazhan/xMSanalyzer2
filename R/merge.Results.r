#' Merge results from different parameter settings
#'
#' This function merges features from different parameter settings using a four-step process:
#' 1. Combine features detected at settings P1 and P2 into one list
#' 2. Group features by m/z tolerance (ppm)
#' 3. Sub-group features by retention time tolerance
#' 4. Use paired t-test and correlation tests to compare intensity profiles of redundant features
#'
#' Features with minimum median PID (or median CV for >2 technical replicates) are chosen
#' as representatives of each sub-group. This scheme allows identification of unique features
#' and selection of the most consistent feature as a representative for overlapping features.
#'
#' @param dataA Feature alignment output matrix from apLCMS or XCMS with intensities at parameter settings P1
#' @param dataB Feature alignment output matrix from apLCMS or XCMS with intensities at parameter settings P2
#' @param feat.eval.A Feature evaluations results from evaluate.Features for results at parameter settings P1
#' @param feat.eval.B Feature evaluations results from evaluate.Features for results at parameter settings P2
#' @param max.mz.diff +/- m/z tolerance in ppm for feature matching (default: 15)
#' @param max.rt.diff Retention time tolerance for feature matching (default: 300)
#' @param merge.eval.pvalue Threshold for defining significance level of the paired t-test or Pearson correlation
#'   during the merge stage. Used to determine whether two features with same m/z and retention time have
#'   identical intensity profiles (default: 0.05)
#' @param mergecorthresh Correlation threshold to be used during the merge stage to determine whether two
#'   features with same m/z and retention time have identical intensity profiles (default: 0.7)
#' @param alignment.tool Name of the feature alignment tool: "apLCMS" or "XCMS" (default: "apLCMS")
#' @param numnodes Number of computing nodes to use (default: 1)
#' @param mult.test.cor Should Bonferroni multiple testing correction method be applied for comparing
#'   intensities of overlapping m/z? (default: FALSE)
#' @param missingvalue How are missing values represented, e.g., 0 or NA (default: 0)
#'
#' @return Returns a matrix with columns of unique m/z values, elution times, and signal strengths
#'   in each spectrum after merging results
#'
#' @author Karan Uppal <kuppal2@emory.edu>
#'
#' @keywords merge
merge.Results = function(
    dataA, dataB, feat.eval.A, feat.eval.B, max.mz.diff = 15, max.rt.diff = 300, 
    merge.eval.pvalue = 0.05, alignment.tool = "apLCMS", numnodes = 1, 
    mult.test.cor = FALSE, mergecorthresh = 0.7, missingvalue = 0) {

    # Sort input data by m/z for both datasets and their evaluations
    dataA = dataA[order(dataA$mz), ]
    dataB = dataB[order(dataB$mz), ]
    feat.eval.A = feat.eval.A[order(feat.eval.A$mz), ]
    feat.eval.B = feat.eval.B[order(feat.eval.B$mz), ]

    # Combine datasets based on alignment tool type
    if (alignment.tool == "apLCMS") {
        sample.col.start = 5
        
        # Merge feature data with their evaluations
        dataA = cbind(dataA, feat.eval.A[, c(sample.col.start:(dim(feat.eval.A)[2]))])
        dataB = cbind(dataB, feat.eval.B[, c(sample.col.start:(dim(feat.eval.B)[2]))])
        curdata = rbind(dataA, dataB)
        curdata = unique(curdata)
        curdata = curdata[order(curdata$mz), ]
        curdata = as.data.frame(curdata)

        # Count peaks per feature
        npeaks = apply(curdata[, sample.col.start:(dim(curdata)[2] - 8)], 1, countpeaks)
        curdatatemp = cbind(curdata[, c(1:4)], npeaks)
        curdata = cbind(curdatatemp, curdata[, sample.col.start:dim(curdata)[2]])
        sample.col.start = 6
        
        curdata = as.data.frame(curdata)
    } else if (alignment.tool == "XCMS") {
        sample.col.start = 9
        
        # Standardize column names for XCMS format
        cnames = colnames(dataA)
        cnames[1] = "mz"
        cnames[4] = "time"
        colnames(dataA) = cnames
        colnames(dataB) = cnames
        
        # Merge feature data with their evaluations
        dataA = cbind(dataA, feat.eval.A[, c(sample.col.start:(dim(feat.eval.A)[2]))])
        dataB = cbind(dataB, feat.eval.B[, c(sample.col.start:(dim(feat.eval.B)[2]))])
        curdata = rbind(dataA, dataB)
        
        curdata = curdata[order(curdata$mz), ]
        curdata = as.data.frame(curdata)
        
        curdata[, dim(curdata)[2]] = 1
    } else {
        stop(paste("Invalid value for alignment.tool. Please use either \"apLCMS\" or \"XCMS\"", sep = ""))
    }

    # Initialize variables for grouping features
    sub_data_a = new("list")
    sub_data_b = new("list")
    lindex = 1
    
    min_mz = min(curdata[, 1])
    max_mz = max(curdata[, 1])
    mz_group = 10
    mzdefect = 1 * ((curdata$mz - floor(curdata$mz)))
    
    curdata = as.data.frame(curdata)
    curdata = unique(curdata)
    max_rt_thresh = max(curdata$time, na.rm = TRUE)
    
    diff_mz_num = 1
    
    # STEP 1: Group features by m/z with initial tolerance (500 ppm)
    mz_groups = lapply(1:dim(curdata)[1], function(j) {
        commat = {}
        diffmz = new("list")
        ppmb = (500) * (curdata$mz[j] / 1000000)
        getbind_same = which(abs(curdata$mz - curdata$mz[j]) <= ppmb)
        diffmz[[diff_mz_num]] = getbind_same
        diff_mz_num = diff_mz_num + 1
        return(diffmz)
    })

    options(warn = -1)

    # Merge overlapping m/z groups
    del_list = {}
    for (m in 1:length(mz_groups)) {
        if ((m %in% del_list) == FALSE) {
            for (n in (m + 1):length(mz_groups)) {
                if (n > length(mz_groups)) {
                    break;
                }
                com1 = intersect(mz_groups[[m]][[1]], mz_groups[[n]][[1]])
                if (length(com1) > 0) {
                    mz_groups[[m]][[1]] = c(mz_groups[[m]][[1]], mz_groups[[n]][[1]])
                    del_list = c(del_list, n)
                }
            }
            mz_groups[[m]][[1]] = unique(mz_groups[[m]][[1]])
        }
    }
    if (length(del_list) > 0) {
        mz_groups = mz_groups[-del_list]
    }

    mz_groups = unique(mz_groups)

    # Extract data for each m/z group
    sub_data_a = lapply(1:length(mz_groups), function(j) {
        commat = {}
        getbind_same = mz_groups[[j]][[1]]
        diffmz = curdata[getbind_same, ]
        return(diffmz)
    })
    rm(mz_groups)
    lindex = length(sub_data_a)
    sub_data_a = unique(sub_data_a)

    # Process features: use parallel processing if multiple groups exist
    if (lindex > 2) {
        cl = makeSOCKcluster(numnodes)

        # Nested function to perform detailed merging within each m/z group
        merge.Results.child.ttest = function(dataA, max.mz.diff = 15, max.rt.diff = 300, 
                                              merge.eval.pvalue = 0.05, alignment.tool = "apLCMS", 
                                              mult.test.cor = FALSE, mergecorthresh = 0.7, 
                                              col.rm.index = NA, missingvalue = 0) {
            diff_mz_num = 1
            unique_mz = {}
            ppm_v = {}
            rt_v = {}
            cnames = colnames(dataA)
            dataA = as.data.frame(dataA)
            
            # Return if not enough data
            if (nrow(dataA) < 2) {
                return(dataA)
            }

            # Remove specified columns if requested
            if (is.na(col.rm.index) == FALSE) {
                dataA = as.data.frame(dataA[, -c(col.rm.index)])
            } else {
                dataA = as.data.frame(dataA)
            }

            # Set column indices based on alignment tool
            if (alignment.tool == "apLCMS") {
                sample.col.start = 6
                timeindex = 2
            } else if (alignment.tool == "XCMS") {
                sample.col.start = 9
                cnames[1] = "mz"
                cnames[4] = "time"
                colnames(dataA) = cnames
                timeindex = 4
                dataA[, dim(dataA)[2]] = 1
            } else {
                stop(paste("Invalid value for alignment.tool. Please use either \"apLCMS\" or \"XCMS\"", sep = ""))
            }

            # Replace missing values with NA
            if (is.na(missingvalue) == FALSE) {
                dataA = replace(as.matrix(dataA), which(dataA == missingvalue), NA)
            }
            dataA = as.data.frame(dataA)

            # Function to compare intensity profiles using t-tests and correlation
            compare_intensities_ttest = function(other_feats, y, merge.eval.pvalue, mergecorthresh = 0.6) {
                ttest_sum = apply(other_feats, 1, function(x) {
                    diff_rt = abs(x[1] - y[1])
                    
                    # Extract intensity values (remove RT column)
                    x = x[-c(1)]
                    y = y[-c(1)]
                    x = as.matrix(x)
                    y = as.matrix(y)

                    # If RT difference is very small, consider them the same
                    if (diff_rt < 2) {
                        return(1)
                    }
                    
                    # Handle missing values
                    yind = which(is.na(y) == TRUE)
                    xind = which(is.na(x) == TRUE)
                    naind = c(yind, xind)

                    # Ensure matrices have compatible dimensions
                    if (dim(x)[1] > dim(y)[1]) {
                        x = t(as.numeric(x))
                    }
                    if (dim(y)[1] > dim(x)[1]) {
                        y = t(as.numeric(y))
                    }

                    # Remove NAs
                    if (length(naind) > 0) {
                        x = x[-naind]
                        y = y[-naind]
                    }

                    # Perform statistical tests if enough data points
                    if (length(x) > 1 & length(y) > 1) {
                        num_com = length(which(abs(x - y) < 0.5))

                        if (num_com < 1) {
                            # Calculate log2 fold change
                            mean_x = mean((x + 1), na.rm = TRUE)
                            mean_y = mean((y + 1), na.rm = TRUE)
                            log2fc = abs(log2(mean_x / mean_y))

                            if (log2fc > 0.1) {
                                # Perform paired t-test
                                ttest_res = try(t.test(x, y, paired = TRUE, na.omit = TRUE), silent = TRUE)

                                if (is(ttest_res, "try-error")) {
                                    ttest_pval = 0
                                    ttest_pval2 = 0
                                } else {
                                    ttest_pval = ttest_res$p.value
                                    if (is.na(ttest_pval) == TRUE) {
                                        ttest_pval = 1
                                    }

                                    # Perform unpaired t-test as backup
                                    ttest_res2 = try(t.test(x, y, paired = FALSE, na.omit = TRUE), silent = TRUE)
                                    ttest_pval2 = ttest_res2$p.value
                                    if (is.na(ttest_pval2) == TRUE) {
                                        ttest_pval2 = 1
                                    }
                                }

                                # Use maximum p-value from both tests
                                ttest_pval = max(ttest_pval, ttest_pval2, na.rm = TRUE)

                                # Perform correlation tests if enough samples
                                if (length(x) > 2 & length(y) > 2) {
                                    # Try Spearman correlation first
                                    cortest_res = try(cor.test(as.numeric(x), as.numeric(y), 
                                                               method = "spearman", 
                                                               use = "pairwise.complete.obs"), silent = TRUE)
                                    if (is(cortest_res, "try-error")) {
                                        cortest_pval = 1
                                        cortest_est = 0
                                    } else {
                                        cortest_pval = cortest_res$p.value
                                        cortest_est = cortest_res$estimate

                                        # If Spearman correlation meets threshold, accept as same feature
                                        if (cortest_est >= mergecorthresh) {
                                            ttest_pval = 1
                                            cortest_est = 1
                                            cortest_pval = 0
                                        }

                                        # If Spearman correlation is low, try Pearson correlation
                                        if (cortest_est < mergecorthresh) {
                                            cortest_pval = 1
                                            cortest_res = try(cor.test(as.numeric(x), as.numeric(y), 
                                                                       method = "pearson", 
                                                                       use = "pairwise.complete.obs"), silent = TRUE)
                                            if (is(cortest_res, "try-error")) {
                                                cortest_pval = 1
                                                cortest_est = 0
                                            } else {
                                                cortest_pval = cortest_res$p.value
                                                cortest_est = cortest_res$estimate

                                                # If Pearson correlation meets threshold, accept as same feature
                                                if (cortest_est >= mergecorthresh) {
                                                    ttest_pval = 1
                                                    cortest_est = 1
                                                    cortest_pval = 0
                                                }

                                                if (cortest_est < mergecorthresh) {
                                                    cortest_pval = 1
                                                    cortest_est = 0
                                                }
                                            }
                                        }
                                    }

                                    # Final decision based on RT difference and correlation
                                    if (diff_rt > 30) {
                                        # For large RT differences, require both high correlation AND non-significant t-test
                                        if (cortest_est >= mergecorthresh & ttest_pval >= merge.eval.pvalue) {
                                            ttest_pval = 1
                                        } else {
                                            ttest_pval = 0
                                        }
                                    } else {
                                        # For small RT differences, accept if either criterion is met
                                        if (cortest_est >= mergecorthresh | ttest_pval >= merge.eval.pvalue) {
                                            ttest_pval = 1
                                        }
                                        if (diff_rt < 2) {
                                            ttest_pval = 1
                                        }
                                    }
                                } else {
                                    ttest_pval = ttest_pval
                                }
                            } else {
                                ttest_pval = 1
                            }
                        } else {
                            ttest_pval = 1
                        }
                    } else {
                        ttest_pval = 1
                    }

                    return(ttest_pval)
                })
                return(ttest_sum)
            }

            # STEP 1: Group features by m/z with user-defined tolerance
            mz_groups = lapply(1:dim(dataA)[1], function(j) {
                commat = {}
                diffmz = new("list")
                ppmb = (max.mz.diff) * (dataA$mz[j] / 1000000)
                getbind_same = which(abs(dataA$mz - dataA$mz[j]) <= ppmb)
                diffmz[[diff_mz_num]] = getbind_same
                diff_mz_num = diff_mz_num + 1
                return(diffmz)
            })

            # Merge overlapping m/z groups
            del_list = {}
            for (m in 1:length(mz_groups)) {
                if ((m %in% del_list) == FALSE) {
                    for (n in (m + 1):length(mz_groups)) {
                        if (n > length(mz_groups)) {
                            break;
                        }
                        com1 = intersect(mz_groups[[m]][[1]], mz_groups[[n]][[1]])
                        if (length(com1) > 0) {
                            mz_groups[[m]][[1]] = c(mz_groups[[m]][[1]], mz_groups[[n]][[1]])
                            del_list = c(del_list, n)
                        }
                    }
                    mz_groups[[m]][[1]] = unique(mz_groups[[m]][[1]])
                }
            }
            if (length(del_list) > 0) {
                mz_groups = mz_groups[-del_list]
            }

            mz_groups = unique(mz_groups)
            diff_mz_num = 1

            # Extract actual data for each m/z group
            mz_groups = lapply(1:length(mz_groups), function(j) {
                commat = {}
                diffmz = new("list")
                getbind_same = mz_groups[[j]][[1]]
                diffmz[[diff_mz_num]] = dataA[getbind_same, ]
                diff_mz_num = diff_mz_num + 1
                return(diffmz)
            })

            fname = paste("mz_groups", max.mz.diff, ".Rda", sep = "")

            # Calculate number of comparisons for multiple testing correction
            if (mult.test.cor == TRUE) {
                mz_group_size = lapply(1:length(mz_groups), function(j) {
                    num_rows = dim(mz_groups[[j]][[1]])
                    n = num_rows[[1]][[1]]
                    num_comp = (n * (n - 1)) / 2
                })
                num_comparisons = sum(unlist(mz_group_size))
            } else {
                num_comparisons = 1
            }

            # STEP 2: Sub-group features from Step 1 by retention time
            # Find features with RT values within the defined range compared to the query feature
            diffmat = {} 
            diffmatres = lapply(1:length(mz_groups), function(j) {
                temp_diff = {}
                tempdata = mz_groups[[j]][[1]]

                if (dim(tempdata)[1] > 1) {
                    # Sort by Qscore (highest quality first)
                    tempdata = tempdata[order(tempdata$Qscore, decreasing = TRUE), ]
                    tempdata = unique(tempdata)
                    rem_ind = {}
                    rem_ind = which(rem_ind == TRUE)
                    if (length(rem_ind) > 0) {
                        tempdata = tempdata[-rem_ind, ]
                    }
                    allrownames = rownames(tempdata)

                    dup_list = {}
                    temp_diff = {}
                    dup_ind = {}
                    curdupnames = {}
                    diffmat = {}
                    
                    # Process each feature in the group
                    for (d in 1:dim(tempdata)[1]){
                        if (d %in% dup_ind == FALSE & d %in% curdupnames == FALSE) {
                            rowname = rownames(tempdata[d, ])
                            cur_feat = tempdata[d, ]
                            other_feats = tempdata

                            # Find features with similar retention time
                            getbind_rtsame = which(abs(other_feats$time - cur_feat$time) <= max.rt.diff)
                            commat = {}
                            same_feat_ind = {}

                            if (length(getbind_rtsame) > 1) {
                                other_feats = other_feats[getbind_rtsame, ]

                                # Extract RT and intensities for comparison
                                y = cur_feat[c(timeindex, sample.col.start:(dim(tempdata)[2] - 9))]
                                diff_rt = abs(other_feats[, timeindex] - y[timeindex])

                                # Compare intensity profiles
                                ttest_sum = compare_intensities_ttest(
                                    other_feats[, c(timeindex, sample.col.start:(dim(tempdata)[2] - 9))], 
                                    y, merge.eval.pvalue, mergecorthresh)

                                # Identify features with similar intensity profiles
                                same_feat_ind = which(ttest_sum > (merge.eval.pvalue / num_comparisons))
                                same_feat_ind = c(same_feat_ind, which(is.na(ttest_sum)))
                                dup_list = c(dup_list, names(same_feat_ind))
                                curnames = names(same_feat_ind)
                                curdupnames = which(allrownames %in% curnames)
                                curnames = curnames[-which(curnames == rowname)]

                                if (length(which(curdupnames %in% dup_ind == TRUE)) < 1) {
                                    dup_ind = c(dup_ind, curdupnames)

                                    if (length(same_feat_ind) > 1) {
                                        same_ind = as.numeric(same_feat_ind)
                                        other_feats = as.data.frame(other_feats)

                                        commat = other_feats[c(same_ind), ]
                                        
                                        # Calculate weighted Qscore based on maximum intensity
                                        maxint = apply(commat, 1, function(x) {
                                            max(x, na.rm = TRUE)
                                        })
                                        maxint = log((maxint + 1), 10)
                                        maxint = maxint + 0.001
                                        maxint = maxint / max(maxint, na.rm = TRUE)

                                        # Weight Qscore by intensity
                                        commat_qscore = as.numeric(commat$Qscore) * maxint
                                        best_level_index = which(as.numeric(commat_qscore) == max(as.numeric(commat_qscore), na.rm = TRUE))
                                        if (length(best_level_index) > 0) {
                                            best_level_index = best_level_index[1]
                                        }
                                        best_level_data = commat[best_level_index, ]
                                    } else {
                                        best_level_index = d
                                        best_level_data = cur_feat
                                    }

                                    diffmat = rbind(diffmat, best_level_data)
                                    temp_diff = rbind(temp_diff, best_level_data)
                                    dup_ind = c(dup_ind, best_level_index)
                                } else {
                                    if (d %in% dup_ind == FALSE) {
                                        diffmat = rbind(diffmat, cur_feat)
                                        temp_diff = rbind(temp_diff, tempdata[d, ])
                                        dup_ind = c(dup_ind, d)
                                    }
                                }
                            } else {
                                if (d %in% dup_ind == FALSE) {
                                    diffmat = rbind(diffmat, cur_feat)
                                    temp_diff = rbind(temp_diff, tempdata[d, ])
                                    dup_ind = c(dup_ind, d)
                                }
                            }
                        }
                    }
                } else {
                    # Single feature in group - no merging needed
                    cur_feat = as.matrix(mz_groups[[j]][[1]])
                    diffmat = rbind(diffmat, cur_feat)
                    temp_diff = rbind(temp_diff, tempdata)
                }

                diffmat = unique(diffmat)
                best_level_data = {}
                return(diffmat)
            })

            # Combine results from all groups
            diffmat = do.call(rbind, diffmatres)
            diffmat = unique(diffmat)
            return(diffmat)
        }

        # Export nested functions to cluster
        clusterEvalQ(cl, "merge.Results.child.ttest")
        clusterEvalQ(cl, "compare_intensities_ttest")

        # Process each m/z group in parallel
        merge.res = parLapply(cl, sub_data_a, merge.Results.child.ttest,
            max.mz.diff = max.mz.diff, max.rt.diff = max.rt.diff, 
            merge.eval.pvalue = merge.eval.pvalue,
            alignment.tool = alignment.tool, mult.test.cor = mult.test.cor, 
            mergecorthresh = mergecorthresh, col.rm.index = NA, missingvalue = missingvalue
        )

        stopCluster(cl)

        # Filter out empty results
        end_ind = dim(curdata)[2] - 9
        l1 = lapply(1:length(merge.res), function(x) {
            nrow(merge.res[[x]])
        })
        l2 = unlist(l1)

        if (length(which(l2 < 1)) > 0) {
            merge.res = merge.res[-which(l2 < 1)]
        }

        # Filter out results with NA values
        l1 = lapply(1:length(merge.res), function(x) {
            is.na(merge.res[[x]][1])[1]
        })
        l2 = unlist(l1)

        if (length(which(l2 == TRUE)) > 0) {
            merge.res = merge.res[-which(l2 == TRUE)]
        }

        # Combine all results
        final.res = {}
        for (s in 1:length(merge.res)){
            tempd = as.data.frame(merge.res[[s]])
            final.res = rbind(final.res, tempd)
        }

        final.res = unique(final.res)
    } else {
        # Process without parallelization for small datasets
        final.res = merge.Results.child.ttest(curdata,
            max.mz.diff = max.mz.diff, max.rt.diff = max.rt.diff, 
            merge.eval.pvalue = merge.eval.pvalue,
            alignment.tool = alignment.tool, mult.test.cor = mult.test.cor, 
            mergecorthresh = mergecorthresh, col.rm.index = NA, missingvalue = missingvalue
        )
    }

    # Finalize results
    final.res = as.data.frame(final.res)
    final.res = unique(final.res)
    final.res = final.res[order(final.res$mz), ]

    # Secondary merge step: refine results using global correlation analysis
    {
        curdata = final.res
        curdata = as.data.frame(curdata)

        # Calculate global correlation matrix
        system.time(global_cor = try(WGCNA::cor(t(curdata[, c(sample.col.start:end_ind)]), 
                                                nThreads = numnodes, use = 'p'), silent = TRUE))

        if (is(global_cor, "try-error")) {
            non_cor_data = curdata
        } else {
            # Identify features with high correlation to others
            count_cor = lapply(1:dim(curdata)[1], function(j) {
                diff_mz = 10^6 * abs(curdata[j, 1] - curdata[, 1]) / curdata[j, 1]
                diff_rt = abs(curdata[j, 2] - curdata[, 2])
                length(which(diff_mz < max.mz.diff & diff_rt < 90 & global_cor[j, ] >= 0.7))
            })

            count_cor = unlist(count_cor)
            if (length(which(count_cor <= 1)) > 0) {
                non_cor_data = curdata[which(count_cor <= 1), ]
                curdata = curdata[-which(count_cor <= 1), ]
            }
        }

        # Further merge highly correlated features
        if (dim(curdata)[1] > 0) {
            final.res2 = merge.Results.child.ttest(curdata, max.mz.diff = max.mz.diff, 
                                                    max.rt.diff = max.rt.diff, 
                                                    merge.eval.pvalue = merge.eval.pvalue, 
                                                    alignment.tool = alignment.tool, 
                                                    mult.test.cor = mult.test.cor, 
                                                    mergecorthresh = mergecorthresh, 
                                                    col.rm.index = NA, missingvalue = missingvalue)
            final.res2 = unique(final.res2)
            final.res = rbind(final.res2, non_cor_data)
            final.res = as.data.frame(final.res)
            final.res = final.res[order(final.res$mz), ]
            final.res = unique(final.res)
        }

        curdata = final.res
        rm(curdata)
    }

    # Replace NA values with the specified missing value representation
    if (is.na(missingvalue) == FALSE) {
        final.res = replace(as.matrix(final.res), which(is.na(final.res) == TRUE), missingvalue)
    }

    final.res = as.data.frame(final.res)

    print("dim of final res")
    final.res = unique(final.res)
    print(dim(final.res))

    options(warn = 0)
    return(final.res)
}
