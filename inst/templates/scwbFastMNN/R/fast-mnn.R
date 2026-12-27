.run_fast_mnn <- function(readers, writers, params, context) {
    axis <- context$inputs$matrix
    batch <- readers$batch()
    if (!setequal(batch$cell_id, axis$cells) || anyDuplicated(batch$cell_id)) {
        stop("Batch labels must cover the selected expression cells exactly.", call. = FALSE)
    }
    labels <- batch$value[match(axis$cells, batch$cell_id)]
    if (anyNA(labels) || any(!nzchar(trimws(labels)))) {
        stop("Each selected cell must have a nonempty batch label.", call. = FALSE)
    }
    observed <- sort(unique(labels), method = "radix")
    if (length(observed) < 2L) {
        stop("Select cells from at least two batches.", call. = FALSE)
    }
    order <- if (is.null(params$batch_order)) observed else unlist(params$batch_order, use.names = FALSE)
    if (anyDuplicated(order) || !setequal(order, observed)) {
        stop("batch_order must contain each selected batch label exactly once.", call. = FALSE)
    }
    groups <- factor(labels, levels = order)
    names(groups) <- axis$cells
    sizes <- table(groups)
    if (any(sizes <= params$k)) {
        stop(sprintf("k must be smaller than each batch size. Smallest selected batch has %d cells.", min(sizes)),
            call. = FALSE)
    }

    parts <- scworkbench::wb_partition_axis(axis$cells, axis$requested_chunk_size)
    blocks <- lapply(parts, function(cells) {
        block <- scwbBioc::read_assay(readers$matrix_chunks, axis$features, cells)
        bounds <- range(block)
        if (any(!is.finite(bounds)) || bounds[[1L]] < 0) {
            stop("Use finite, nonnegative log-normalized RNA values.", call. = FALSE)
        }
        if (params$cos_norm && any(Matrix::colSums(block != 0) == 0)) {
            stop("Cosine normalization requires positive expression in each selected cell.", call. = FALSE)
        }
        block
    })
    expression <- do.call(cbind, blocks)
    sce <- scwbBioc::make_sce(list(logcounts = expression), col_data = list(batch = groups))
    corrected <- withr::with_seed(params$seed, batchelor::fastMNN(sce,
        batch = groups, assay.type = "logcounts", d = params$d, k = params$k,
        cos.norm = params$cos_norm, ndist = params$ndist, min.batch.skip = params$min_batch_skip))

    coordinates <- SingleCellExperiment::reducedDim(corrected, "corrected")
    if (!identical(rownames(coordinates), axis$cells) || ncol(coordinates) != params$d ||
            any(!is.finite(coordinates))) {
        stop("fastMNN returned invalid corrected coordinates for the declared axes.", call. = FALSE)
    }
    colnames(coordinates) <- paste0("fastMNN", seq_len(params$d))
    SingleCellExperiment::reducedDim(corrected, "corrected") <- coordinates

    info <- S4Vectors::metadata(corrected)$merge.info
    merges <- data.frame(
        step = seq_len(nrow(info)),
        left_batches = vapply(as.list(info$left), function(labels) {
            paste(encodeString(labels, quote = '"'), collapse = ",")
        }, character(1)),
        right_batch = vapply(as.list(info$right), as.character, character(1)),
        n_pairs = vapply(as.list(info$pairs), nrow, integer(1)),
        relative_batch_size = as.numeric(info$batch.size),
        skipped = as.logical(info$skipped)
    )
    writers$write_space("space", scwbBioc::extract_space(corrected, "corrected"))
    writers$write_terminal_primitive("merges", scwbBioc::extract_obs_table(
        merges, "fast_mnn_merges", "merge_step"))
    invisible(NULL)
}
