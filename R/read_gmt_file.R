read_gmt_file <- function(gmt_path) {
    # one gene set per line: name, description, then the member genes,
    # tab-separated
    lines <- readLines(gmt_path, warn = FALSE)
    lines <- lines[nzchar(trimws(lines))]
    if (length(lines) == 0) {
        stop("No gene sets found in ", gmt_path, call. = FALSE)
    }
    fields <- strsplit(lines, "\t", fixed = TRUE)
    fields <- lapply(fields, trimws)
    n_max <- max(lengths(fields), 3L)
    # a character matrix: one column per gene set, one row per member
    # position (V3, V4, ...), padded with ""
    gmt <- vapply(
        fields, function(f) c(f, rep("", n_max - length(f))),
        character(n_max)
    )
    gmt <- matrix(gmt, nrow = n_max)
    rownames(gmt) <- paste0("V", seq_len(n_max))
    colnames(gmt) <- gmt[1, ]
    gmt <- gmt[-c(1, 2), , drop = FALSE]
    message("Total signature records: ", ncol(gmt))
    gmt
}
