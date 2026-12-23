#' Count the number of detected peaks in an intensity vector
#'
#' Counts how many elements in the intensity vector represent detected signals
#' (non-missing values). Missing values can be represented as either NA or 0.
#'
#' @param intensity_vec Numeric vector of feature intensities across samples.
#' @param missing_val Value used to represent missing data: either NA or 0 (default: 0).
#' @return Integer count of peaks with detected signals (non-missing values).
#' @export
countpeaks = function(intensity_vec, missing_val = 0) {
    # Determine which elements represent detected signals based on missing value type
    if (is.na(missing_val) == TRUE) {
        # If missing values are NA, find all non-NA entries
        zeroind = which(is.na(intensity_vec) == FALSE)
    } else {
        if (missing_val == 0) {
            # If missing values are 0, find all positive intensities
            zeroind = which(intensity_vec > 0)
        } else {
            # Invalid missing_val parameter
            stop(paste("Invalid value for \"missing_val\". Please use either \"NA\" or \"0\"", sep = ""))
        }
    }
    
    # Return the count of detected peaks
    return(length(zeroind))
}