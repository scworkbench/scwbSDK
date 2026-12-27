space_output <- function(from, description, dimensions, prefix, axis = "components",
                         id = "space_id_out", cell_offset = -1L, feature_offset = 0L) {
    offset <- function(x) {
        .assert(is.numeric(x) && length(x) == 1L && is.finite(x) && x <= 0 &&
                x >= -.Machine$integer.max && x == floor(x), "Use non-positive integer rank offsets")
        as.integer(x)
    }
    port <- output("space", paste(.text(description, "space description"),
        "The client presents two-component results as cell_id, x and y."),
        list(axis_source = .text(from, "matrix input"),
             space_id_parameter = .text(id, "space identifier parameter")))
    port$embedding <- list(axis = .text(axis, "axis name"),
        parameter = .text(dimensions, "dimension parameter"), prefix = .text(prefix, "component prefix"),
        cell_offset = offset(cell_offset), feature_offset = offset(feature_offset))
    port
}

.space_ports <- function(op, params) {
    axes <- policies <- list()
    for (name in names(op$outputs)) {
        port <- op$outputs[[name]]
        x <- port$embedding
        if (is.null(x)) next
        src <- op$inputs[[port$spec$axis_source]]$spec
        .assert(identical(src$kind, "matrix") && identical(src$read_mode, "ordered_cells"),
                "space_output needs an ordered_cells matrix_input")
        reader <- .text(src$reader_name, "matrix reader")
        id <- params[[port$spec$space_id_parameter]]$schema
        .assert(identical(id$type, "string"), "Declare a string space ID parameter")
        d <- params[[x$parameter]]$schema
        .assert(identical(d$type, "integer"), "Declare an integer dimension parameter")
        minimum <- max(2L, d$minimum)
        .assert(is.finite(minimum) && minimum == floor(minimum) &&
                (is.null(d$default) || d$default >= minimum) &&
                (is.null(d$maximum) || d$maximum >= minimum) &&
                (is.null(d$exclusiveMaximum) || d$exclusiveMaximum > minimum),
                "A space needs at least two components. Check dimension bounds and default.")
        params[[x$parameter]]$schema$minimum <- minimum
        axis <- list(name = x$axis, policy = "integer_parameter_axis_v1",
            parameter = x$parameter, minimum = minimum,
            maximum = list(source = "typed_slice_rank_upper_bound_v1", typed_slice_read = reader,
                cell_offset = x$cell_offset, feature_offset = x$feature_offset),
            labels = list(policy = "prefix_one_based_v1", prefix = x$prefix))
        .assert(is.null(axes[[x$axis]]) || identical(axes[[x$axis]], axis),
                "Conflicting space axis definitions. Use distinct axis names.")
        axes[[x$axis]] <- axis
        policies[[length(policies)+1L]] <- list(output = name, policy = "cell_by_parameter_axis_v1",
            cell_axis = list(source = "typed_slice_read_v1", typed_slice_read = reader),
            dimension_axis = x$axis, row_order = "typed_slice_cell_order_v1",
            column_order = "parameter_axis_order_v1")
    }
    if (length(axes)) op$fields <- .join(op$fields, list(parameter_axes = unname(axes),
        dimension_policies = policies), "Space fields")
    list(op = op, params = params)
}
