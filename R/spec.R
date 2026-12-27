.assert <- function(ok, msg) {
    if (!isTRUE(ok)) stop(msg, call. = FALSE)
}

.text <- function(x, label) {
    .assert(is.character(x) && length(x) == 1L && !is.na(x) &&
        nzchar(trimws(x)), paste("Supply nonempty", label))
    unname(x)
}

.named <- function(x, label, empty = TRUE) {
    .assert(is.list(x) && (empty || length(x) > 0) &&
        (!length(x) || (!is.null(names(x)) && !anyNA(names(x)) &&
        all(nzchar(names(x))) && !anyDuplicated(names(x)))),
        paste(label, "must be a list with unique names"))
    x
}

.strings <- function(x, label) {
    .assert(is.character(x) && length(x) && !anyNA(x) &&
        all(nzchar(trimws(x))) && !anyDuplicated(x), paste("Invalid", label))
    as.list(unname(x))
}

.join <- function(x, extra, label) {
    .named(extra, label)
    clash <- intersect(names(extra), names(x))
    .assert(!length(clash), paste(label, "would redefine", paste(clash, collapse = ", ")))
    c(x, extra)
}

dependency <- function(package, version, probe) {
    package <- .text(package, "package name")
    list(disposition = "required", import_probe = .text(probe, "exported symbol"),
         kind = "r_package", name = package,
         requirement_id = paste0(gsub("[.]", "_", tolower(package)), "_runtime"),
         version = list(scheme = "r_package_version_constraint_v1",
                        specifier = .text(version, "version constraint")))
}

parameter <- function(type, help, default, nullable = FALSE, constraints = list()) {
    types <- c(integer = "int", number = "dbl", string = "string", boolean = "bool")
    .assert(.text(type, "parameter type") %in% names(types), "Unsupported scalar type")
    .assert(is.logical(nullable) && length(nullable)==1L && !is.na(nullable), "Invalid nullable flag")
    .named(constraints, "Parameter constraints")
    .assert(!any(names(constraints) %in% c("type","default")), "Declare type and default directly")
    if (!is.null(constraints$enum)) {
        .assert(length(constraints$enum) > 0L && !anyDuplicated(constraints$enum), "Invalid enum")
        constraints$enum <- as.list(unname(constraints$enum))
    }
    if (type == "string" && !is.null(constraints$enum)) {
        .assert(all(vapply(constraints$enum, function(x) (nullable && is.null(x)) ||
            (is.character(x) && length(x)==1L && !is.na(x)), logical(1))), "Invalid choice values")
        types[["string"]] <- "choice"
    }
    schema <- list(type = if (nullable) list(type, "null") else type)
    if (!missing(default)) {
        ok <- if (is.null(default)) nullable else length(default) == 1L &&
            !is.na(default) && switch(type,
              integer = is.numeric(default) && is.finite(default) && default == floor(default),
              number = is.numeric(default) && is.finite(default),
              boolean = is.logical(default), string = is.character(default))
        .assert(ok, paste("Default is incompatible with", type))
        if (is.null(default) && !is.null(constraints$enum))
            .assert(any(vapply(constraints$enum, is.null, logical(1))), "Null default outside enum")
        if (!is.null(default)) {
            if (type == "string") {
                if (!is.null(constraints$minLength))
                    .assert(nchar(default) >= constraints$minLength, "Default violates minLength")
                if (!is.null(constraints$maxLength))
                    .assert(nchar(default) <= constraints$maxLength, "Default violates maxLength")
            }
            for (bound in c("minimum","maximum","exclusiveMinimum","exclusiveMaximum")) {
                b <- constraints[[bound]]
                if (!is.null(b)) .assert(switch(bound, minimum = default >= b,
                    maximum = default <= b, exclusiveMinimum = default > b,
                    exclusiveMaximum = default < b), paste("Default violates", bound))
            }
            if (!is.null(constraints$enum))
                .assert(default %in% unlist(constraints$enum), "Default outside enum")
        }
        schema["default"] <- list(default)
    }
    structure(list(schema = .join(schema, constraints, "Parameter constraints"),
        doc = list(type = types[[type]], help = .text(help, "parameter help"))),
        class = "scwb_parameter")
}

input <- function(kind, label, help, fields = list()) {
    structure(list(spec = .join(list(kind = .text(kind, "input kind")), fields, "Input fields"),
        doc = list(label = .text(label, "input label"), help = .text(help, "input help")),
        params = list()), class = "scwb_input")
}

matrix_input <- function(measurement, label, help, feature_types = NULL,
                         reader = "matrix_chunks", mode = "ordered_cells",
                         block = "chunk_size", chunk = 2000, chunk_max = NULL, chunk_help =
                         "Number of axis entries requested per reader call.",
                         features = NULL, required = NULL, paired = NULL) {
    contract <- if (is.null(measurement)) list(layers = "any") else list(measurement = .text(measurement, "measurement"))
    if (!is.null(feature_types)) contract$feature_types <- .strings(feature_types, "feature types")
    x <- input("matrix", label, help, list(matrix_contract = contract,
        participation = "selected", read_mode = mode, block_size_parameter = block,
        reader_name = .text(reader, "matrix reader")))
    if (!is.null(features)) {
        features <- .text(features, "feature selection parameter")
        .assert(features != block, "Use distinct block and feature parameter names")
        x$spec$feature_selection_parameter <- features
        x$params[[features]] <- string_vector("Optional ordered feature IDs. Omit to use all admitted features.",
            default = NULL, nullable = TRUE, unique = TRUE, min_items = 1L, min_length = 1L)
    }
    if (!is.null(required)) {
        .assert(isTRUE(required) || identical(required, FALSE), "Use a logical required flag")
        x$spec$required <- required
    }
    if (!is.null(paired)) {
        .assert(is.list(paired) && identical(sort(names(paired)), c("input","output","peer_output")),
                "Pairing requires input, output and peer_output")
        x$spec$paired_matrix <- lapply(paired, .text, label = "pair role")
        x$doc$help <- paste(help, "Supply", paired$output, "from the same run as",
                             paste0(paired$input, " (",paired$peer_output,")."))
    }
    bounds <- list(minimum = 1)
    if (!is.null(chunk_max)) {
        .assert(length(chunk_max) == 1L && is.numeric(chunk_max) && is.finite(chunk_max) &&
                chunk_max >= 1 && chunk_max == floor(chunk_max), "Invalid chunk maximum")
        bounds <- c(list(maximum = chunk_max), bounds)
    }
    x$params[[.text(block, "block parameter")]] <- parameter("integer", chunk_help,
        chunk, constraints = bounds)
    x
}

cell_vector_input <- function(value_kinds, label, help, role = "any",
                              family = FALSE, required = NULL, selection = FALSE) {
    for (flag in list(family, selection, if (is.null(required)) TRUE else required))
        .assert(is.logical(flag) && length(flag) == 1L && !is.na(flag), "Use TRUE or FALSE for vector flags")
    fields <- list()
    if (!is.null(required)) fields$required <- required
    fields$participation <- "selected"
    roles <- .strings(role, "vector roles")
    kinds <- .strings(value_kinds, "value kinds")
    if (selection) {
        .assert(length(kinds) == 1L, "A vector selection needs one value kind")
        fields$vector_selection <- list(role = roles[[1L]])
        if (length(roles) > 1L) fields$vector_selection$additional_roles <- roles[-1L]
        fields$vector_selection$value_kind <- kinds[[1L]]
    } else {
        .assert(length(roles) == 1L, "A vector contract needs one role")
        fields$vector_contract <- list(role = roles[[1L]], value_kinds = kinds)
    }
    input(if (family) "cell_vector_family" else "cell_vector", label, help, fields)
}

column <- function(type, description, when = NULL) {
    x <- list(type = .text(type, "column type"), description = .text(description, "column description"))
    if (!is.null(when)) x$when <- .text(when, "column availability")
    x
}

output <- function(kind, description, fields = list(), columns = list()) {
    doc <- list(description = .text(description, "output description"))
    .named(columns, "Columns")
    if (length(columns)) doc$columns <- lapply(names(columns), function(k)
        .join(list(name = k), columns[[k]], "Column"))
    structure(list(spec = .join(list(kind = .text(kind, "output kind")), fields, "Output fields"),
        doc = doc, params = list()), class = "scwb_output")
}

obs_table <- function(type, entity, description, columns) {
    output("obs_table", description, list(entity_kind = entity, table_type = type), columns)
}

feature_table <- function(type, features_from, description, columns) {
    output("feature_table", description, list(table_type = type,
        feature_associations = list(policy = "supplied", registry_source = features_from)), columns)
}

matrix_output <- function(from, measurement, layer, description,
                          id = "output_matrix_id", overwrite = "overwrite", required_id = FALSE) {
    x <- output("matrix", description, list(measurement = measurement, axis_source = from,
        matrix_id_parameter = id, overwrite_parameter = overwrite, layer = layer))
    .assert(!identical(id, overwrite), "Matrix ID and overwrite parameters must differ")
    x$params[[id]] <- parameter("string",
        "Identifier for the new matrix in the bundle. Choose an unused name.", nullable = TRUE)
    .assert(isTRUE(required_id) || identical(required_id, FALSE), "Use a logical required_id flag")
    if (required_id) {
        x$params[[id]] <- parameter("string", "New nonempty matrix identifier. Use a distinct ID for each output.",
                                    constraints = list(minLength = 1L))
        x$required_id <- id
    }
    x$params[[overwrite]] <- parameter("boolean",
        "Permit replacement of an existing output with the requested identifier where supported.", FALSE)
    x
}
