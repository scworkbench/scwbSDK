# A local vocabulary. No global registry or implicit lookup by output name.
column_set <- function(...) {
    definitions <- .named(list(...), "Shared columns", FALSE)
    check <- function(x, k) {
        .assert(is.list(x) && identical(names(x), c("type", "description",
            if (!is.null(x$when)) "when")), paste("Use column() for", k))
        column(x$type, x$description, x$when)
    }
    for (k in names(definitions)) check(definitions[[k]], k)
    function(...) {
        args <- list(...)
        keys <- names(args)
        if (is.null(keys)) keys <- rep("", length(args))
        result <- list()
        for (i in seq_along(args)) {
            value <- args[[i]]
            k <- keys[[i]]
            if (nzchar(k)) {
                .assert(is.null(result[[k]]), paste("Duplicate output column", k))
                result[[k]] <- check(value, k)
            } else {
                .strings(value, "shared column names")
                for (id in value) {
                    .assert(!is.null(definitions[[id]]), paste("Unknown shared column", id))
                    .assert(is.null(result[[id]]), paste("Duplicate output column", id))
                    result[[id]] <- definitions[[id]]
                }
            }
        }
        result
    }
}

retained_fields <- function(output, fields) {
    output <- .text(output, "metadata output")
    lapply(.strings(fields, "metadata fields"), function(field)
        list(name = field, source = "output_meta", output = output, field = field))
}

ancestry_reads <- function(inputs) {
    ids <- .strings(inputs, "ancestry inputs")
    lapply(ids, function(id)
        list(name = paste0(id, "_ancestry"), kind = "artifact_ancestry", input = id))
}
