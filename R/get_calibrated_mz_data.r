#' Calibrate m/z Values Based on Error Estimate
#'
#' Adjust m/z values in a dataset by applying a systematic correction based on
#' a measured or estimated mass accuracy error in parts per million (ppm).
#'
#' @param dataA Feature table with m/z values to calibrate
#' @param delta_ppm_error Mass accuracy error in ppm. If NA, will be calculated
#'   from reference masses using eval.target.mz. Default is NA
#' @param refMZ Vector of reference m/z values for calibration. Used when delta_ppm_error is NA
#' @param mzthresh Maximum m/z difference in ppm for matching reference masses. Default is 10
#' @param timethresh Maximum retention time difference in seconds for matching reference masses.
#'   Default is NA (m/z only matching)
#'
#' @details This function corrects systematic mass accuracy errors in m/z measurements by:
#' \itemize{
#'   \item If delta_ppm_error is not provided, it calculates the median ppm error using
#'         reference masses (refMZ) via \code{\link{eval.target.mz}}
#'   \item Applies a correction factor to each m/z value: correction = (delta_ppm_error * mz) / 10^6
#'   \item Adds the correction to the original m/z to get the calibrated value
#' }
#'
#' The correction assumes that the mass accuracy error is proportional to the m/z value,
#' which is typical for many mass spectrometry instruments.
#'
#' @return A data frame identical to dataA but with calibrated m/z values in the mz column
#'
#' @author Karan Uppal <kuppal2@emory.edu>
#'
#' @seealso \code{\link{eval.target.mz}}
#'
#' @examples
#' \dontrun{
#' # Calibrate m/z values using a known error estimate
#' calibrated_data <- get_calibrated_mz_data(dataA, delta_ppm_error = 5)
#'
#' # Calibrate m/z values by estimating error from reference masses
#' calibrated_data <- get_calibrated_mz_data(dataA, refMZ = known_masses, mzthresh = 10)
#' }
#'
get_calibrated_mz_data = function(dataA, delta_ppm_error = NA, refMZ = NA, mzthresh = 10, timethresh = NA) {
    
    # Convert input to data frame
    dataA = as.data.frame(dataA)

    # Extract original m/z values
    original_mz = dataA$mz

    # Calculate delta_ppm_error if not provided
    if (is.na(delta_ppm_error) == TRUE) {
        # Calculate mass accuracy error using reference masses
        targeted_feat_raw = eval.target.mz(
            dataA = dataA, refMZ = refMZ, feature.eval.result = NA, mzthresh = mzthresh,
            timethresh = timethresh, outloc = outloc, folderheader = "", xMSanalyzer.outloc = outloc
        )

        # Use median error as representative correction value
        delta_ppm_error = median(targeted_feat_raw$delta_ppm_error, na.rm = TRUE)
    }

    # Calculate corrected m/z values for all features
    adjusted_mz_vec = lapply(1:length(original_mz), function(j) {
        # Ensure m/z is numeric
        original_mz[j] = as.numeric(as.character(original_mz[j]));

        # Calculate correction factor: ppm error converted to absolute mass error
        correction_factor = (delta_ppm_error * original_mz[j]) / (10^6)

        # Apply correction to adjust m/z
        adjusted_mz = original_mz[j] + correction_factor

        return(adjusted_mz);
    })
    adjusted_mz_vec = unlist(adjusted_mz_vec)

    # Replace original m/z values with calibrated values
    dataA$mz = adjusted_mz_vec

    # Return data frame with calibrated m/z values
    return(dataA)
}