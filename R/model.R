schema_parameter <- function(schema, display = NULL, help = NULL, scientific = NULL) {
    .named(schema, "Native schema", FALSE)
    .assert(!is.null(schema$type), "Missing parameter type")
    doc <- NULL
    if (!is.null(display) || !is.null(help) || !is.null(scientific)) {
        doc <- list(type = .text(display, "display type"), help = .text(help, "parameter help"))
        if (!is.null(scientific)) doc$scientific <- .named(scientific, "Scientific parameter fields", FALSE)
    }
    structure(list(schema = schema, doc = doc), class = "scwb_parameter")
}

.model_limits <- function(files, bytes) {
    for (n in list(files, bytes))
        .assert(length(n) == 1L && is.numeric(n) && is.finite(n) && n > 0 && n == floor(n),
                "Model limits must be positive integers")
    list(maximum_file_count = files, maximum_total_bytes = bytes)
}

model_input <- function(label, help, models, reader, files, bytes) {
    .assert(is.character(models), "Supply a named vector of model types by engine")
    types <- as.list(models)
    .assert(length(types)>0 && !is.null(names(types)) && !anyNA(names(types)) &&
        all(nzchar(names(types))) && !anyDuplicated(data.frame(engine=names(types),type=unname(models))),
        "Accepted models need unique names for engine/type pairs")
    x <- input("model_ref", label, help, list(participation = "reference", required = TRUE))
    x$read <- c(list(name = .text(reader, "model reader name"),
        reader = "read_self_linked_contained_model_payload",
        allowed_models = lapply(seq_along(types), function(k)
            list(engine = names(types)[k], model_type = .text(types[[k]], "model type"))),
        linkage_policy = "authenticated_existing_source_and_cell_linkage_v1",
        call_discipline = "exactly_once"), .model_limits(files, bytes))
    x
}

model_output <- function(description, engine, type, path, source, siblings,
                         files, bytes, axis_limits, dimensions = NULL, companions = character()) {
    x <- output("model_ref", description)
    x$fit <- c(list(policy = "staged_contained_model_sibling_closure_v1",
        engine = .text(engine, "engine"), model_type = .text(type, "model type"),
        primary_path = .text(path, "model path"), source_space_input = .text(source, "source space"),
        dimensions_parameter = if (!is.null(dimensions)) .text(dimensions, "dimensions parameter"),
        required_sibling_terminals = .strings(c(siblings, companions), "fitted siblings"),
        file_order = "utf8_path_lexicographic_v1"), .model_limits(files, bytes))
    x$axis_siblings <- .strings(siblings, "fitted siblings")
    x$limits <- .named(axis_limits, "Fitted axis limits", FALSE)
    x
}

.model_ports <- function(op, params) {
    reads <- list()
    for (k in names(op$inputs)) {
        reader <- op$inputs[[k]]$read
        if (!is.null(reader)) reads[[length(reads)+1L]] <- c(reader, list(input = k))
    }
    if (length(reads)) op$fields <- .join(op$fields,
        list(self_linked_contained_model_reads = reads), "Model readers")
    for (k in names(op$outputs)) {
        port <- op$outputs[[k]]
        fit <- port$fit
        if (is.null(fit)) next
        terminals <- unlist(fit$required_sibling_terminals, use.names = FALSE)
        .assert(all(terminals %in% setdiff(names(op$outputs), k)), "Unknown model sibling")
        from <- fit$source_space_input
        .assert(identical(op$inputs[[from]]$spec$kind, "space"), "Unknown fitted source space")
        dims <- fit$dimensions_parameter
        .assert(is.null(dims) || dims %in% names(params), "Unknown dimensions parameter")
        siblings <- lapply(port$axis_siblings, function(id) {
            kind <- op$outputs[[id]]$spec$kind
            .assert(length(kind) == 1L && kind %in% c("cell_vector", "cell_vector_family"),
                    paste("Expected fitted cell vector or family for", id))
            list(name = id, kind = kind, coverage_policy = if (kind == "cell_vector")
                "exact_fitted_axis_v1" else "per_key_source_relative_subset_v1")
        })
        axis <- .join(list(mode = "source_relative_subset_v1", source_space_input = from,
            model_output = k, required_siblings = siblings,
            declaration_discipline = "exactly_once_before_cell_indexed_writes"),
            port$limits, "Fitted axis limits")
        op$outputs[[k]]$spec$contained_model_sibling_closure_policy <- fit
        op$outputs[[k]]$spec$derived_fitted_axis_policy <- axis
    }
    op
}

matrix_model_output <- function(description, engine, type, path, source, siblings,
                                files, bytes, id = "model_id", derived = FALSE) {
    .assert(isTRUE(derived) || identical(derived, FALSE), "Use a logical derived flag")
    policy <- list(policy = "matrix_trained_contained_model_closure.v1",
        engine = .text(engine,"engine"), model_type = .text(type,"model type"),
        primary_path = .text(path,"model path"))
    policy[[if (derived) "source_model_input" else "source_matrix_input"]] <- .text(source,"training input")
    policy <- c(policy, list(paired_space_output = NULL, latent_dimensions_parameter = NULL,
        model_id_parameter = .text(id,"model ID parameter"),
        required_sibling_terminals = .strings(siblings,"model siblings"),
        file_order = "utf8_path_lexicographic_v1"), .model_limits(files,bytes))
    output("model_ref",description,list(matrix_trained_contained_model_closure_policy = policy))
}
