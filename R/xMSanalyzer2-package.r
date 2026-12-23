#' xMSanalyzer2: quality control, merging and batch correction of metabolomics data
#'
#' Improves untargeted LC-MS metabolomics feature tables made by apLCMS. The whole workflow is run
#' with \code{\link{xMSwrapper.apLCMS}}.
#'
#' @references Uppal K, et al. xMSanalyzer: automated pipeline for improved feature detection and
#'   downstream analysis of large-scale, non-targeted metabolomics data. BMC Bioinformatics 2013;14:15.
#'
#' @import graphics grDevices methods parallel stats utils
#' @importFrom ggplot2 .data
#' @keywords internal
"_PACKAGE"

#' Target metabolites for checking data quality
#'
#' m/z values of stable isotope standards and consistently detected metabolites, for positive
#' (\code{example_target_list_pos}) and negative (\code{example_target_list_neg}) ionization mode.
#' They are used when no target list is given to \code{\link{xMSwrapper.apLCMS}}.
#'
#' @format A data frame with 114 rows and the columns \code{mz} and \code{Name}.
#' @name example_target_list
#' @aliases example_target_list_pos example_target_list_neg
#' @docType data
#' @keywords datasets
NULL

#' Table of known metabolites
#'
#' Known metabolites and their M+H m/z values, in the format of the known-feature tables of apLCMS.
#'
#' @format A data frame with 15,273 rows and 18 columns, including \code{chemical_formula},
#'   \code{HMDB_ID}, \code{KEGG_compound_ID}, \code{mass}, \code{ion.type} and \code{m.z}.
#' @name known_table_dpj
#' @docType data
#' @keywords datasets
NULL
