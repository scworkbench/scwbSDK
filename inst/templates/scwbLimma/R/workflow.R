.fail <- function(...) stop(..., call. = FALSE)

.table <- function(reader) {
    scworkbench::wb_primitive_to_table(reader(), include_context = FALSE)
}

.emit_table <- function(writers, name, rows, type, entity) {
    writers$write_terminal_primitive(name, scwbBioc::extract_obs_table(rows, type, entity))
}

.read_assay <- function(reader, axis) {
    parts <- scworkbench::wb_partition_axis(axis$cells, axis$requested_chunk_size)
    assay <- do.call(cbind, lapply(parts, function(cells) {
        as.matrix(scwbBioc::read_assay(reader, axis$features, cells))
    }))
    if (any(!is.finite(assay))) .fail("The selected assay must contain only finite numbers.")
    assay
}

.identifiers <- function(x) {
    is.character(x) && !anyNA(x) && all(nzchar(trimws(x)))
}

.coefficient_names <- function(x) {
    if (!.identifiers(x) || !identical(x, make.names(x)) || any(x == "...") ||
            any(grepl("^\\.\\.[0-9]+$", x))) {
        .fail("Design coefficient names must be ordinary syntactic R identifiers.")
    }
}

.entries_matrix <- function(rows, row_key, col_key, row_ids = unique(rows[[row_key]])) {
    col_ids <- unique(rows[[col_key]])
    if (!length(row_ids) || !length(col_ids) || !.identifiers(rows[[row_key]]) ||
            !.identifiers(rows[[col_key]]) || !setequal(row_ids, rows[[row_key]])) {
        .fail("Matrix entries must identify every selected ", row_key, " and a named ", col_key, ".")
    }
    if (nrow(rows) != length(row_ids) * length(col_ids) ||
            anyDuplicated(rows[c(row_key, col_key)]) || any(!is.finite(rows$value))) {
        .fail("Supply one finite numeric value for each ", row_key, " and ", col_key, " pair.")
    }
    out <- matrix(0, length(row_ids), length(col_ids), dimnames = list(row_ids, col_ids))
    out[cbind(match(rows[[row_key]], row_ids), match(rows[[col_key]], col_ids))] <- rows$value
    out
}

.validate_design <- function(design) {
    .coefficient_names(colnames(design))
    if (nrow(design) <= ncol(design)) .fail("The design needs positive residual degrees of freedom.")
    if (qr(design)$rank != ncol(design)) .fail("The design must have full column rank.")
    design
}

.design <- function(reader, cells = NULL) {
    rows <- .table(reader)
    if (is.null(cells)) cells <- unique(rows$sample_id)
    .validate_design(.entries_matrix(rows, "sample_id", "coefficient", cells))
}

.design_digest <- function(design) {
    digest::digest(design[order(rownames(design), method = "radix"), , drop = FALSE],
        algo = "sha256", serializeVersion = 2)
}

.records <- function(records, ...) {
    columns <- list(...)
    out <- lapply(names(columns), function(key) {
        vapply(records, function(record) record[[key]], columns[[key]], USE.NAMES = FALSE)
    })
    as.data.frame(stats::setNames(out, names(columns)), stringsAsFactors = FALSE)
}

.labels <- function(reader, cells, label) {
    vector <- reader()
    if (anyDuplicated(vector$cell_id) || !setequal(vector$cell_id, cells) ||
            !.identifiers(vector$value)) .fail(label, " must label every selected sample exactly once.")
    stats::setNames(as.character(vector$value[match(cells, vector$cell_id)]), cells)
}

.run_make_design <- function(readers, writers, params, context) {
    has_group <- !is.null(context$inputs$group)
    if (has_group == !is.null(params$entries)) .fail("Supply either group or entries.")
    if (has_group) {
        cells <- context$inputs$group$cells
        labels <- .labels(readers$group, cells, "Groups")
        groups <- if (is.null(params$group_order)) sort(unique(labels), method = "radix")
        else unlist(params$group_order, use.names = FALSE)
        if (!setequal(groups, labels) || anyDuplicated(groups)) .fail("group_order must name each selected group exactly once.")
        design <- outer(unname(labels), groups, "==") * 1
        dimnames(design) <- list(cells, groups)
    } else {
        if (!is.null(params$group_order)) .fail("group_order requires group.")
        rows <- .records(params$entries, sample_id = "", coefficient = "", value = 0)
        design <- .entries_matrix(rows, "sample_id", "coefficient")
    }
    design <- .validate_design(design)
    rows <- data.frame(sample_id = rep(rownames(design), ncol(design)),
        coefficient = rep(colnames(design), each = nrow(design)), value = as.vector(design))
    .emit_table(writers, "design", rows, "limma_design_v1", "design_entry")
}

.block <- function(readers, context, cells) {
    if (is.null(context$inputs$block)) return(NULL)
    labels <- .labels(readers$block, cells, "Blocks")
    sizes <- table(labels)
    if (length(sizes) < 2L || max(sizes) < 2L) {
        .fail("Use at least two blocks and at least one repeated block.")
    }
    labels
}

.block_digest <- function(block) {
    digest::digest(block[order(names(block), method = "radix")],
        algo = "sha256", serializeVersion = 2)
}

.correlation <- function(readers, context, params, design, block) {
    estimate <- !is.null(context$inputs$correlation_estimate)
    numeric <- !is.null(params$correlation)
    if (is.null(block) && !estimate && !numeric) return(NULL)
    if (is.null(block) || estimate == numeric) {
        .fail("Blocking requires block and exactly one of correlation or correlation_estimate.")
    }
    correlation <- params$correlation
    if (estimate) {
        rows <- .table(readers$correlation_estimate)
        if (nrow(rows) != 1L || !identical(rows$design_digest, .design_digest(design)) ||
                !identical(rows$block_digest, .block_digest(block))) {
            .fail("The correlation estimate must match the selected design and block labels.")
        }
        correlation <- rows$correlation
    }
    if (!is.finite(correlation) || correlation <= -1 / (max(table(block)) - 1) || correlation >= 1) {
        .fail("Within-block correlation must give positive definite compound-symmetric blocks.")
    }
    correlation
}

.design_arguments <- function(readers, context, params, axis) {
    design <- .design(readers$design, axis$cells)
    block <- .block(readers, context, axis$cells)
    list(design = design, block = block,
         correlation = .correlation(readers, context, params, design, block))
}

.voom <- function(readers, writers, params, context, quality) {
    axis <- context$inputs$counts
    args <- .design_arguments(readers, context, params, axis)
    counts <- .read_assay(readers$counts_blocks, axis)
    if (nrow(counts) < 2L || any(counts < 0 | counts != floor(counts)) || any(colSums(counts) <= 0)) {
        .fail("Voom requires at least two genes, nonnegative integer counts and positive selected totals for all samples.")
    }
    sizes <- NULL
    if (!is.null(readers$library_sizes)) {
        if (!is.null(params$lib_sizes)) .fail("Choose library_sizes or external lib_sizes, not both.")
        sizes <- scwbBioc::validate_library_sizes(.table(readers$library_sizes), counts)$effective_size
    } else if (!is.null(params$lib_sizes)) {
        rows <- .records(params$lib_sizes, sample_id = "", size = 0)
        if (anyDuplicated(rows$sample_id) || !setequal(rows$sample_id, axis$cells) ||
                any(!is.finite(rows$size) | rows$size <= 0)) {
            .fail("Supply one positive effective library size for each selected sample.")
        }
        sizes <- rows$size[match(axis$cells, rows$sample_id)]
    }
    args <- c(list(counts = counts, lib.size = sizes, normalize.method = params$normalize_method,
        span = params$span, adaptive.span = params$adaptive_span, plot = FALSE), args)
    if (quality) {
        args <- c(args, list(method = params$quality_method, maxiter = params$max_iter, tol = params$tolerance))
        voom <- do.call(limma::voomWithQualityWeights, args)
    } else {
        voom <- do.call(limma::voom, args)
    }
    w <- voom$weights
    if (!identical(dimnames(voom$E), dimnames(counts)) || !identical(dim(w), dim(counts)) ||
            any(!is.finite(voom$E)) || any(!is.finite(w) | w <= 0)) {
        .fail("limma did not produce finite expression and positive weights on the selected axes.")
    }
    dimnames(w) <- dimnames(counts)
    writers$write_matrix("expression", scworkbench::wb_prim_matrix_values(voom$E))
    writers$write_matrix("precision", scworkbench::wb_prim_matrix_values(w))
    if (quality) {
        sample_weights <- as.double(voom$targets$sample.weights)
        if (length(sample_weights) != ncol(counts) || any(!is.finite(sample_weights) | sample_weights <= 0)) {
            .fail("limma did not produce one positive quality weight per sample.")
        }
        rows <- data.frame(sample_id = axis$cells, quality_weight = sample_weights)
        .emit_table(writers, "quality", rows, "limma_quality_weights_v1", "sample")
    }
    invisible(NULL)
}

.run_voom <- function(readers, writers, params, context) .voom(readers, writers, params, context, FALSE)
.run_voom_quality <- function(readers, writers, params, context) .voom(readers, writers, params, context, TRUE)

.read_weights <- function(readers, context, axis) {
    weight_axis <- context$inputs$weights
    if (is.null(weight_axis)) return(NULL)
    if (!setequal(weight_axis$features, axis$features) || !setequal(weight_axis$cells, axis$cells)) {
        .fail("Precision weights must cover the selected expression features and sample IDs exactly.")
    }
    w <- .read_assay(readers$weight_blocks, weight_axis)[axis$features, axis$cells, drop = FALSE]
    if (any(w <= 0)) .fail("All selected precision weights must be positive.")
    w
}

.run_duplicate_correlation <- function(readers, writers, params, context) {
    axis <- context$inputs$expression
    design <- .design(readers$design, axis$cells)
    block <- .block(readers, context, axis$cells)
    if (nrow(design) - ncol(design) < 2L) .fail("Correlation estimation requires at least two residual degrees of freedom.")
    assay <- .read_assay(readers$expression_blocks, axis)
    weights <- .read_weights(readers, context, axis)
    estimate <- limma::duplicateCorrelation(assay, design, block = block, trim = params$trim, weights = weights)
    if (!is.finite(estimate$consensus.correlation)) .fail("limma did not estimate a finite consensus correlation.")
    rows <- data.frame(correlation = estimate$consensus.correlation,
        design_digest = .design_digest(design), block_digest = .block_digest(block),
        sample_count = nrow(design), valid_features = as.integer(sum(is.finite(estimate$atanh.correlations))))
    .emit_table(writers, "estimate", rows, "limma_consensus_correlation_v1", "fit")
}

.run_lm_fit <- function(readers, writers, params, context) {
    axis <- context$inputs$expression
    args <- .design_arguments(readers, context, params, axis)
    assay <- .read_assay(readers$expression_blocks, axis)
    weights <- .read_weights(readers, context, axis)
    fit <- do.call(limma::lmFit, c(list(object = assay, weights = weights, method = "ls"), args))
    if (!identical(rownames(fit$coefficients), axis$features) ||
            !identical(colnames(fit$coefficients), colnames(args$design)) ||
            any(!is.finite(fit$coefficients)) || any(!is.finite(fit$sigma))) {
        .fail("limma did not return a finite, identifiable fit on the selected axes.")
    }
    version <- as.character(utils::packageVersion("limma"))
    design_digest <- .design_digest(args$design)
    saved <- list(format = 1L, fit = fit, limma_version = version, design_digest = design_digest)
    ref <- scworkbench::wb_prim_model_ref(params$model_id, "", "limma")
    ref$meta <- list(limma_version = version, design_digest = design_digest, weighted = !is.null(weights),
        blocked = !is.null(args$block))
    if (!is.null(args$correlation)) ref$meta$correlation <- args$correlation
    scwbBioc::extract_model(saved, ref, writers, output = "model")
    rows <- data.frame(sample_count = ncol(assay), feature_count = nrow(assay),
        design_digest = design_digest, coefficient_count = ncol(args$design),
        weighted = !is.null(weights), blocked = !is.null(args$block),
        correlation = if (is.null(args$correlation)) NA_real_ else args$correlation,
        limma_version = version)
    .emit_table(writers, "summary", rows, "limma_fit_summary_v1", "fit")
}
