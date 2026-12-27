graph_input <- function(label, help, contract) {
    input("graph", label, help, list(participation = "reference",
        source_policy = "completed_staged_or_retained_v1",
        graph_contract = .text(contract, "graph contract"), binding_policy = "forbidden"))
}

graph_output <- function(description, budgets, columns = list()) {
    output("graph", description, list(binding_policy = "forbidden", axis_sources = list(),
        resource_budgets = .named(budgets, "Graph budgets", empty = FALSE)), columns)
}

table_input <- function(label, help, type = NULL, columns = NULL,
                        column_parameters = NULL, bound = TRUE, optional = FALSE) {
    .assert(is.logical(bound) && length(bound) == 1L && !is.na(bound) &&
        is.logical(optional) && length(optional) == 1L && !is.na(optional),
        "Use TRUE or FALSE for bound and optional")
    .assert(is.null(type) == is.null(columns), "Supply both table type and columns")
    .assert(is.null(type) || is.null(column_parameters),
        "Choose fixed columns or column_parameters, not both")
    fields <- list(participation = "reference")
    if (optional) fields$required <- FALSE
    if (bound) fields$reference_policy <- "completed_producer_bound_v1"
    if (!is.null(column_parameters))
        fields$column_parameters <- .strings(column_parameters, "column parameters")
    if (!is.null(type) || !is.null(columns)) {
        cols <- .named(as.list(columns), "Table columns", empty = FALSE)
        fields$table_contract <- list(type = .text(type, "table type"), columns = cols)
    }
    input("obs_table", label, help, fields)
}

string_vector <- function(help, default, min_items = NULL, min_length = NULL,
                          nullable = FALSE, unique = FALSE, scientific = NULL) {
    for (flag in list(nullable, unique))
        .assert(is.logical(flag) && length(flag) == 1L && !is.na(flag), "Use TRUE or FALSE for vector flags")
    size <- function(x) {
        .assert(length(x) == 1L && is.numeric(x) && is.finite(x) && x >= 0 &&
            x == floor(x), "Use nonnegative integer limits")
        x
    }
    schema <- list(type = "array", items = list(type = "string"))
    if (nullable) schema$type <- list("array", "null")
    if (unique) schema$uniqueItems <- TRUE
    if (!is.null(min_items)) schema$minItems <- size(min_items)
    if (unique) schema <- schema[intersect(c("type", "minItems", "uniqueItems", "items"), names(schema))]
    if (!is.null(min_length)) schema$items$minLength <- size(min_length)
    if (!missing(default) && is.null(default) && nullable) {
        schema["default"] <- list(NULL)
    } else if (!missing(default)) {
        .assert(!unique || !anyDuplicated(default), "Duplicate string vector default")
        .assert(is.character(default) && !anyNA(default) &&
            (is.null(min_items) || length(default) >= min_items) &&
            (is.null(min_length) || all(nchar(default) >= min_length)), "Invalid string vector default")
        schema$default <- as.list(unname(default))
    }
    schema_parameter(schema, "string_vec", help, scientific)
}
