#' Batch correction used when the standard ComBat fails
#'
#' Variant of ComBat that xMSwrapper.apLCMS uses when the standard method stops with an error,
#' for example when a feature is missing from a whole batch.
#'
#' @param dat Feature table with four description columns, then one column per sample.
#' @param saminfo Sample information: file name, sample ID, batch, and optional covariates.
#' @param type,write,covariates,par.prior,filter,skip,prior.plots Options of the original ComBat script.
#'
#' @return Feature table with adjusted intensities.
#'
#' @export MetabComBat
MetabComBat = function(dat, saminfo, type = 'txt', write = T, covariates = 'all', par.prior = T, filter = F, skip = 0, prior.plots = T) {
    if (sum(colnames(saminfo) == "Batch") != 1) {
        stop('ERROR: Sample Information File does not have a Batch column!');
        return('ERROR: Sample Information File does not have a Batch column!')
    }

    # Separate the feature description from the intensities
    if (skip > 0) {
        geneinfo = as.matrix(dat[, 1:skip])
        dat = dat[, -c(1:skip)]
    } else {
        geneinfo = dat[, c(1:4)]; dat = dat[, -c(1:4)]
    }

    # filters data based on presence/absence call
    filter.absent = function(x, pct) {
        present = T
        col = length(x) / 2
        pct.absent = (sum(x[2 * (1:col)] == "A") + sum(x[2 * (1:col)] == "M")) / col
        if (pct.absent > pct) {
            present = F
        }
        present
    }

    if (filter) {
        nfeatures = nrow(dat)
        col = ncol(dat) / 2
        present = apply(dat, 1, filter.absent, filter)
        dat = dat[present, -(2 * (1:col))]
        if (skip > 0) {
            geneinfo = geneinfo[present, ]
        }
        cat('Filtered features absent in more than', filter, 'of samples. features remaining:', nrow(dat), '; features filtered:', nfeatures - nrow(dat), '\n')
    }

    if (any(apply(dat, 2, mode) != 'numeric')) {
        stop('ERROR: Array expression columns contain non-numeric values! (Check your .xls file for non-numeric values and if this is not the problem, make a .csv file and use the type=csv option');return('ERROR: Array expression columns contain non-numeric values! (Check your .xls file for non-numeric values and if this is not the problem, make a .csv file and use the type=csv option)')
    }


    tmp = match(colnames(dat), saminfo[, 1])

    if (any(is.na(tmp))) {
        stop('ERROR: Sample Information File and Data Array Names are not the same!');return('ERROR: Sample Information File and Data Array Names are not the same!')
    }

    if (ncol(dat) != nrow(saminfo)) {
        stop('ERROR: Sample Information File and Data Array Names are not the same!');return('ERROR: Sample Information File and Data Array Names are not the same!')
    }

    # Put the sample information in the order of the intensity columns
    saminfo = saminfo[tmp, ]

    if (any(covariates != 'all')) {
        saminfo = saminfo[, c(1:2, covariates)]
    }
    design = design.mat(saminfo)

    # Makes a list with elements pointing to which array belongs to which batch
    list.batch = function(saminfo) {
        tmp1 = as.factor(saminfo[, which(colnames(saminfo) == 'Batch')])
        batches = NULL
        for (i in 1:nlevels(tmp1)) {
            batches = append(batches, list((1:length(tmp1))[tmp1 == levels(tmp1)[i]]))
        }
        batches
    }

    batches = list.batch(saminfo)
    n.batch = length(batches)
    n.batches = sapply(batches, length)
    n.array = sum(n.batches)

    ## Check for missing values
    NAs = any(is.na(dat))
    if (NAs) {
        cat(c('Found', sum(is.na(dat)), 'Missing Data Values\n'), sep = ' ')
    }

    ## Standardize Data across features
    cat('Standardizing Data across features\n')


    # fits the L/S model in the presence of missing data values
    Beta.NA = function(y, X) {
        des = X[!is.na(y), ]
        sum_des = apply(des, 2, sum)


        bad_batches = which(sum_des == 0)
        if (length(bad_batches) > 0) {
            des = des[, -bad_batches]
        }
        y1 = y[!is.na(y)]
        B = solve(t(des) %*% des) %*% t(des) %*% y1

        Ball = matrix(0, nrow = length(sum_des), ncol = 1)
        if (length(bad_batches) > 0) {
            Ball[-bad_batches, ] = B
        } else {
            Ball = B
        }

        Ball
    }


    if (!NAs) {
        B.hat = solve(t(design) %*% design) %*% t(design) %*% t(as.matrix(dat))
    } else {
        B.hat = apply(dat, 1, Beta.NA, design)
        B.hat_orig = B.hat

        numfeats = length(B.hat) / length(n.batches)
        dim(B.hat) = dim(matrix(0, nrow = length(n.batches), ncol = numfeats))
    } # Standardization model

    # rows: number of batches; columns: number of metabs
    print("standardization done")
    print(dim(B.hat))


    # Overall mean and variance of each feature, used to standardize it
    grand.mean = t(n.batches / n.array) %*% B.hat[1:n.batch, ]
    if (!NAs) {
        var.pooled = ((dat - t(design %*% B.hat))^2) %*% rep(1 / n.array, n.array)
    } else {
        var.pooled = apply(dat - t(design %*% B.hat), 1, var, na.rm = T)
    }

    stand.mean = t(grand.mean) %*% t(rep(1, n.array))
    if (!is.null(design)) {
        tmp = design;tmp[, c(1:n.batch)] = 0;stand.mean = stand.mean + t(tmp %*% B.hat)
    }
    s.data = (dat - stand.mean) / (sqrt(var.pooled) %*% t(rep(1, n.array)))

    ## Get regression batch effect parameters
    cat("Fitting L/S model and finding priors\n")
    batch.design = design[, 1:n.batch]
    if (!NAs) {
        gamma.hat = solve(t(batch.design) %*% batch.design) %*% t(batch.design) %*% t(as.matrix(s.data))
    } else {
        gamma.hat = apply(s.data, 1, Beta.NA, batch.design)
    }
    delta.hat = NULL
    for (i in batches) {
        delta.hat = rbind(delta.hat, apply(s.data[, i], 1, var, na.rm = T))
    }

    delta.hat = replace(delta.hat, which(is.na(delta.hat) == TRUE), 1)


    ## Find Priors
    gamma.bar = apply(gamma.hat, 1, mean)
    t2 = apply(gamma.hat, 1, var)

    aprior = function(gamma.hat) {
        m = mean(gamma.hat); s2 = var(gamma.hat); (2 * s2 + m^2) / s2
    }
    bprior = function(gamma.hat) {
        m = mean(gamma.hat); s2 = var(gamma.hat); (m * s2 + m^3) / s2
    }

    # a and b describe the inverse gamma prior of the batch variances
    a.prior = apply(delta.hat, 1, aprior)
    b.prior = apply(delta.hat, 1, bprior)


    ## Plot empirical and parametric priors
    if (prior.plots & par.prior) {
        par(mfrow = c(2, 2))
        tmp = density(gamma.hat[1, ])
        plot(tmp, type = 'l', main = "Density Plot")
        xx = seq(min(tmp$x), max(tmp$x), length = 100)
        lines(xx, dnorm(xx, gamma.bar[1], sqrt(t2[1])), col = 2)
        qqnorm(gamma.hat[1, ])
        qqline(gamma.hat[1, ], col = 2)

        tmp = density(delta.hat[1, ])
        invgam = 1 / rgamma(ncol(delta.hat), a.prior[1], b.prior[1])
        tmp1 = density(invgam)
        plot(tmp, typ = 'l', main = "Density Plot", ylim = c(0, max(tmp$y, tmp1$y)))
        lines(tmp1, col = 2)
        qqplot(delta.hat[1, ], invgam, xlab = "Sample Quantiles", ylab = 'Theoretical Quantiles')
        lines(c(0, max(invgam)), c(0, max(invgam)), col = 2)
        title('Q-Q Plot')
    }

    ## Find EB batch adjustments
    gamma.star = delta.star = NULL
    if (par.prior) {
        cat("Finding parametric adjustments\n")
        for (i in 1:n.batch) {
            # Pass in entire data set, the design matrix for the entire data, the batch means, the batch variances, priors (m, t2, a, b), columns of the data  matrix for the batch. Uses the EM to find the parametric batch adjustments
            it.sol = function(sdat, g.hat, d.hat, g.bar, t2, a, b, conv = .0001) {
                n = apply(!is.na(sdat), 1, sum)
                g.old = g.hat
                d.old = d.hat
                change = 1
                count = 0

                postmean = function(g.hat, g.bar, n, d.star, t2) {
                    (t2 * n * g.hat + d.star * g.bar) / (t2 * n + d.star)
                }
                postvar = function(sum2, n, a, b) {
                    (.5 * sum2 + b) / (n / 2 + a - 1)
                }

                while (change > conv) {
                    g.new = postmean(g.hat, g.bar, n, d.old, t2)
                    sum2 = apply((sdat - g.new %*% t(rep(1, ncol(sdat))))^2, 1, sum, na.rm = T)
                    d.new = postvar(sum2, n, a, b)
                    change = max(abs(g.new - g.old) / g.old, abs(d.new - d.old) / d.old, na.rm = TRUE)
                    g.old = g.new
                    d.old = d.new
                    count = count + 1
                }

                adjust = rbind(g.new, d.new)
                rownames(adjust) = c("g.star", "d.star")
                adjust
            }

            temp = it.sol(s.data[, batches[[i]]], gamma.hat[i, ], delta.hat[i, ], gamma.bar[i], t2[i], a.prior[i], b.prior[i])
            gamma.star = rbind(gamma.star, temp[1, ])
            delta.star = rbind(delta.star, temp[2, ])
        }
    } else {
        cat("Finding nonparametric adjustments\n")
        for (i in 1:n.batch) {
            bad_cols = which(is.na(delta.hat[i, ]) == TRUE)
            # Monte Carlo integration function to find the nonparametric adjustments
            int.eprior = function(sdat, g.hat, d.hat) {
                g.star = d.star = NULL
                r = nrow(sdat)
                for (i in 1:r) {
                    g = g.hat[-i]
                    d = d.hat[-i]
                    x = sdat[i, !is.na(sdat[i, ])]
                    n = length(x)
                    j = numeric(n) + 1
                    dat = matrix(as.numeric(x), length(g), n, byrow = T)
                    resid2 = (dat - g)^2
                    sum2 = resid2 %*% j
                    LH = 1 / (2 * pi * d)^(n / 2) * exp(-sum2 / (2 * d))
                    LH[LH == "NaN"] = 0
                    g.star = c(g.star, sum(g * LH) / sum(LH))
                    d.star = c(d.star, sum(d * LH) / sum(LH))
                    # if(i%%1000==0){cat(i,'\n')}
                }
                adjust = rbind(g.star, d.star)
                rownames(adjust) = c("g.star", "d.star")
                adjust
            }

            temp = int.eprior(as.matrix(s.data[, batches[[i]]]), gamma.hat[i, ], delta.hat[i, ])
            gamma.star = rbind(gamma.star, temp[1, ])
            delta.star = rbind(delta.star, temp[2, ])
        }
    }


    ### Normalize the Data ###
    cat("Adjusting the Data\n")

    bayesdata = s.data
    j = 1
    for (i in batches) {
        bayesdata[, i] = (bayesdata[, i] - t(batch.design[i, ] %*% gamma.star)) / (sqrt(delta.star[j, ]) %*% t(rep(1, n.batches[j])))
        j = j + 1
    }

    bayesdata = (bayesdata * (sqrt(var.pooled) %*% t(rep(1, n.array)))) + stand.mean
    if (write) {
        output_file = paste('Adjusted_data_parprior', par.prior, '.xls', sep = '_')
        outdata = cbind(ProbeID = geneinfo, bayesdata); write.table(outdata, file = output_file, sep = "\t")
        cat("Adjusted data saved in file:", output_file, "\n")
    } else {
        return(cbind(geneinfo, bayesdata))
    }
}