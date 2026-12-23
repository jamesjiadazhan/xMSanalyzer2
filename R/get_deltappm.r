#' Calculate Parts Per Million (ppm) Difference
#'
#' Calculate the mass accuracy error in parts per million between a reference value
#' and an observed value.
#'
#' @param x Numeric vector of length 2 where x[1] is the reference/expected value
#'   and x[2] is the observed/measured value
#'
#' @details This function calculates the ppm error as:
#'   ppm = 10^6 * |reference - observed| / reference
#'
#' If the reference value is NA, the function returns 0.
#'
#' @return The ppm difference between the two values (numeric)
#'
#' @author Karan Uppal <kuppal2@emory.edu>
#'
#' @examples
#' # Calculate ppm error between reference and observed m/z values
#' reference_mz <- 200.0528
#' observed_mz <- 200.0535
#' ppm_error <- get_deltappm(c(reference_mz, observed_mz))
#' # Returns: 3.5 ppm
#'
#'
#' @export get_deltappm
get_deltappm = function(x) {
    # Check if reference value exists
    if (is.na(x[1]) == FALSE) {
        # Calculate ppm error: 10^6 * |reference - observed| / reference
        return(10^6 * (abs(x[1] - x[2]) / x[1]))
    } else {
        # Return 0 if reference value is missing
        return(0)
    }
}