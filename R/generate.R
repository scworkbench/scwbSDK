generate_pack <- function(spec, path = ".", check = FALSE) {
    path <- normalizePath(path, mustWork = TRUE)
    product <- compile_pack(spec, path)
    files <- c("inst/scworkbench/operation-pack.json" = product$json,
               "R/register-generated.R" = product$registration)
    targets <- file.path(path, names(files))
    bytes <- lapply(unname(files), function(s) charToRaw(enc2utf8(s)))
    old <- lapply(targets, function(f)
        if (file.exists(f)) readBin(f, "raw", n = file.size(f)))
    stale <- which(!vapply(seq_along(targets), function(i) identical(old[[i]],bytes[[i]]), logical(1)))
    if (!length(stale)) return(invisible(product))
    if (check) stop("Regenerate stale files: ", paste(names(files)[stale],collapse = ", "), call. = FALSE)
    # Validate both products before replacing either. Restore the first if the second fails.
    replace <- function(i, data) {
        target <- targets[i]
        if (is.null(data)) return(unlink(target))
        dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
        temp <- tempfile(tmpdir = dirname(target))
        on.exit(unlink(temp))
        writeBin(data, temp)
        .assert(file.rename(temp, target), paste("Cannot replace", target))
    }
    done <- integer()
    on.exit(for (i in done) replace(i,old[[i]]))
    for (i in stale) {
        replace(i,bytes[[i]])
        done <- c(i,done)
    }
    done <- integer()
    invisible(product)
}
