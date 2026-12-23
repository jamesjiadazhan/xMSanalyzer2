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
