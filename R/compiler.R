.check_specs <- function(x, kind, empty = TRUE) {
    .named(x, kind, empty)
    for (k in names(x)) .assert(inherits(x[[k]], paste0("scwb_", kind)),
        paste("Invalid", kind, k))
}

operation <- function(name, title, description, run = paste0(".run_", name), intent, inputs, outputs,
                      parameters = list(), dependencies = list(),
                      requires = list(), fields = list(), required = NULL,
                      together = FALSE, empty_array = FALSE) {
    .assert(is.null(together) || is.list(together) || (is.logical(together) && length(together) == 1L && !is.na(together)),
        "Use TRUE, FALSE, NULL or a list of output groups")
    .assert(is.logical(empty_array) && length(empty_array) == 1L && !is.na(empty_array),
            "Use TRUE or FALSE for empty_array")
    .check_specs(inputs, "input")
    .check_specs(outputs, "output", FALSE)
    .check_specs(parameters, "parameter")
    run <- .text(run, "runner")
    .assert(grepl("^[.a-zA-Z][.a-zA-Z_0-9]*$", run) && make.names(run) == run &&
        run != "...", "Runner must be an R function name")
    structure(list(name = .text(name, "operation name"), title = .text(title, "title"),
        description = .text(description, "description"), run = run,
        intent = .strings(intent, "search terms"), inputs = inputs, outputs = outputs,
        parameters = parameters, dependencies = dependencies,
        requires = requires, fields = fields, required = required, together = together, empty_array = empty_array), class = "scwb_operation")
}

pack <- function(..., dependencies = list(), namespace = NULL, plot_notes = list(),
                 retention_order = c("declared", "lexical")) {
    retention_order <- match.arg(retention_order)
    ops <- unname(list(...))
    .assert(length(ops) > 0L && all(vapply(ops, inherits, logical(1), "scwb_operation")),
        "Supply at least one operation")
    ids <- vapply(ops, `[[`, "", "name")
    .assert(!anyDuplicated(ids), "Duplicate operation name")
    structure(list(operations = ops, retention_order = retention_order, dependencies = dependencies, plot_notes = .named(plot_notes, "Plot notes"), namespace = namespace),
              class = "scwb_pack")
}

.closure <- function(keys, requires) {
    .named(requires, "Output requirements")
    .assert(all(names(requires) %in% keys), "Unknown output in requires")
    for (k in names(requires)) {
        .strings(requires[[k]], "required outputs")
        .assert(all(requires[[k]] %in% keys), paste("Unknown required output for", k))
    }
    # Output order is the declaration order, even for mutual requirements.
    out <- lapply(keys, function(k) {
        seen <- k
        repeat {
            more <- union(seen, unlist(requires[intersect(seen,names(requires))], use.names = FALSE))
            if (length(more) == length(seen)) break
            seen <- more
        }
        as.list(keys[keys %in% seen])
    })
    names(out) <- keys
    out
}

.deps <- function(common, local) {
    index <- function(x) {
        .assert(is.list(x), "Use a list of dependencies")
        if (!length(x)) return(x)
        names(x) <- vapply(x, function(item) .text(item$requirement_id, "requirement_id"), "")
        .named(x, "Dependencies")
    }
    deps <- index(common)
    for (item in index(local)) deps[[item$requirement_id]] <- item
    unname(deps)
}

.compile_op <- function(op, ns, common, retention_order) {
    params <- list()
    for (port in c(op$inputs, op$outputs)) for (k in names(port$params)) {
        .assert(is.null(params[[k]]) || identical(params[[k]], port$params[[k]]),
            paste("Conflicting generated parameter", k))
        params[[k]] <- port$params[[k]]
    }
    params <- .join(params, op$parameters, "Explicit parameters")
    spaces <- .space_ports(op, params)
    op <- spaces$op
    params <- spaces$params
    properties <- lapply(params, `[[`, "schema")
    .assert(!op$empty_array || !length(params), "empty_array requires no parameters")
    op <- .model_ports(op, params)
    if (!length(params) && !op$empty_array) names(properties) <- character()
    gather <- function(items, field) lapply(names(items), function(k)
        .join(list(name = k), items[[k]][[field]], k))
    schema <- list(type = "object", additionalProperties = FALSE, properties = properties)
    ids <- unlist(lapply(op$outputs, function(port) port$required_id), use.names = FALSE)
    .assert(!anyDuplicated(ids), "Matrix outputs need distinct ID parameters")
    if (length(ids)) op$required <- union(op$required, ids)
    if (!is.null(op$required)) {
        .assert(is.character(op$required) && !anyDuplicated(op$required) &&
            all(op$required %in% names(params)), "Invalid required parameter")
        schema$required <- as.list(unname(op$required))
    }
    for (port in op$inputs) {
        refs <- port$spec$column_parameters
        .assert(all(unlist(refs, use.names = FALSE) %in% names(params)),
            "Undeclared table column parameter")
    }
    closure <- .closure(names(op$outputs), op$requires)
    together <- op$together
    mandatory <- any(vapply(op$outputs, function(out)
        out$spec$kind %in% c("graph", "model_ref"), logical(1)))
    if (is.null(together) || is.list(together)) {
        .assert(!length(op$requires), "Do not mix output groups and requires")
        if (is.null(together)) {
            .assert(!mandatory, "Model or graph retention cannot be omitted")
            closure <- NULL
        } else {
            keys <- unlist(together, use.names = FALSE)
            .assert(!anyDuplicated(keys) && setequal(keys, names(op$outputs)) &&
                (!mandatory || length(together) == 1L), "Invalid output groups")
            for (group in together) {
                members <- .strings(group, "output group")
                for (id in group) closure[[id]] <- members
            }
        }
    } else if (together || mandatory) {
        ids <- names(op$outputs)
        if (retention_order == "lexical") ids <- sort(ids, method = "radix")
        closure <- lapply(closure, function(x) as.list(ids))
    }
    visible <- Filter(function(p) !is.null(p$doc), params)
    result <- list(name = op$name, qualified_name = paste0(ns, "::", op$name),
        title = op$title, description = op$description, runner = op$run,
        dependencies = .deps(common, op$dependencies),
        params_schema = schema,
        inputs = gather(op$inputs, "spec"), outputs = gather(op$outputs, "spec"),
        promotion_closure = closure,
        public_interface = list(intent = op$intent, inputs = gather(op$inputs, "doc"),
            parameters = gather(visible, "doc"), outputs = gather(op$outputs, "doc")))
    if (is.null(closure)) result$promotion_closure <- NULL
    .join(result, op$fields, "Operation fields")
}

compile_pack <- function(spec, path = ".") {
    .assert(inherits(spec, "scwb_pack"), "Expected pack()")
    d <- read.dcf(file.path(path, "DESCRIPTION"))
    package <- d[1L, "Package"]
    ns <- if (is.null(spec$namespace)) tolower(package) else spec$namespace
    .assert(grepl("^[A-Za-z][A-Za-z0-9.]*$", package) &&
            grepl("^[a-z][a-z0-9_]*$", ns), "Invalid package name or namespace")
    ops <- lapply(spec$operations, .compile_op, ns = ns, common = spec$dependencies,
                  retention_order = spec$retention_order)
    manifest <- list(backend = "R", entry_point = paste0(package, "::register_operation_pack"),
        namespace = ns, operations = ops, package = list(name = package, version = d[1L, "Version"]),
        schema_version = "scworkbench.operation_pack.current")
    json <- as.character(jsonlite::toJSON(manifest, auto_unbox = TRUE, digits = NA,
        null = "null", na = "null", pretty = TRUE, always_decimal = TRUE))
    scworkbench::wb_operation_pack_manifest_validate(jsonlite::fromJSON(json, simplifyVector = FALSE))
    lines <- vapply(ops, function(x) {
        .assert(grepl("^[a-z][a-z0-9_]*$", x$name), "Invalid operation name")
        sprintf("            `%s` = %s", x$qualified_name, x$runner)
    }, "")
    notes <- if (length(spec$plot_notes)) paste0(",\n        plot_notes = ",
        paste(deparse(spec$plot_notes, width.cutoff = 90L), collapse = "\n")) else ""
    code <- paste0("# Generated by scwbSDK. Edit the pack declaration.\n",
        "register_operation_pack <- function() {\n",
        "    scworkbench::wb_operation_pack_register(\n",
        '        system.file("scworkbench", "operation-pack.json", package = "', package, '"),\n',
        "        list(\n", paste(lines, collapse = ",\n"), "\n        )", notes, ")\n}\n")
    parse(text = code)
    list(manifest = manifest, json = paste0(json, "\n"), registration = code)
}
