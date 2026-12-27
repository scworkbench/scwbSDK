args <- commandArgs(TRUE)
if (length(args)) .libPaths(c(args[[1L]], .libPaths()))
library(scworkbench)
wb_operation_pack_load("scwbFastMNN")

tolerance <- 1e-10
max_error <- function(x, y) {
    stopifnot(identical(dim(x), dim(y)), length(x) == length(y))
    max(abs(x - y))
}

fixture <- function() {
    set.seed(544)
    cells <- sprintf("cell%03d", seq_len(72L))
    genes <- sprintf("gene%03d", seq_len(96L))
    batch <- rep(c("north", "south", "west"), times = 24L)
    biology <- rep(rep(c("type1", "type2"), each = 3L), times = 12L)
    rates <- matrix(2.5, length(genes), length(cells))
    rates[1:12, biology == "type1"] <- 9
    rates[13:24, biology == "type2"] <- 9
    rates[25:36, batch == "north"] <- 6
    rates[37:48, batch == "south"] <- 7
    rates[49:60, batch == "west"] <- 8
    counts <- matrix(rpois(length(rates), rates), length(genes), dimnames = list(genes, cells))
    path <- tempfile("fastmnn-bundle-")
    b <- wb_init_bundle(path)
    on.exit(wb_close_bundle(b))
    wb_define_cells(b, cells, metadata = data.frame(cell_id = cells, batch = batch))
    wb_attach_matrix(b, "rna", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
    list(path = path, cells = cells, counts = counts, batch = setNames(batch, cells))
}

open_packs <- function(f) {
    scwbClient::scwb_open(f$path, packs = c("scwbRNA", "scwbFastMNN", "scwbRepresentation"))
}

stage_inputs <- function(wb) {
    batch <- wb$ops$core$metadata_cell_vector(source_column = "batch", value_type = "categorical",
        vector_name = "batch")
    normalized <- wb$ops$scwbrna$matrix_log_normalize(matrix = "rna", scale_factor = 10000,
        output_matrix_id = "logrna")
    list(matrix = normalized$matrix, batch = batch$vector)
}

reference_agreement <- function() {
    f <- fixture()
    wb <- open_packs(f)
    on.exit(wb$close())
    inputs <- stage_inputs(wb)
    cells <- c(f$cells[72:39], f$cells[1:29])
    order <- c("west", "south", "north")
    fit <- wb$ops$scwbfastmnn$fast_mnn(matrix = inputs$matrix, batch = inputs$batch,
        cell_ids = cells, d = 8L, k = 6L, ndist = 2.25, seed = 19L, batch_order = order,
        chunk_size = 7L)

    logged <- log1p(sweep(f$counts, 2L, colSums(f$counts), "/") * 10000)
    reference <- withr::with_seed(19L, batchelor::fastMNN(logged[, cells, drop = FALSE],
        batch = factor(f$batch[cells], levels = order), d = 8L, k = 6L, ndist = 2.25))
    expected <- SingleCellExperiment::reducedDim(reference, "corrected")
    observed <- fit$space$data()
    stopifnot(setequal(rownames(observed), cells), !anyDuplicated(rownames(observed)))
    observed <- observed[cells, , drop = FALSE]
    coord_error <- max_error(observed, expected)
    distance_error <- max_error(as.vector(dist(observed)), as.vector(dist(expected)))
    stopifnot(identical(rownames(expected), cells), identical(rownames(observed), cells),
        identical(colnames(observed), paste0("fastMNN", 1:8)), coord_error <= tolerance,
        distance_error <= tolerance)

    native_merges <- S4Vectors::metadata(reference)$merge.info
    merges <- fit$merges$data()
    effect_error <- max_error(merges$relative_batch_size, native_merges$batch.size)
    stopifnot(identical(names(merges), c("step", "left_batches", "right_batch", "n_pairs",
        "relative_batch_size", "skipped")), identical(merges$step, 1:2),
        identical(merges$left_batches, c('"west"', '"west","south"')),
        identical(merges$right_batch, order[-1L]),
        identical(merges$n_pairs, vapply(as.list(native_merges$pairs), nrow, integer(1))),
        identical(merges$skipped, as.logical(native_merges$skipped)),
        all(!merges$skipped), all(merges$n_pairs > 0L), effect_error <= tolerance)
    cat(sprintf("Reference (%d cells, %d components): max coordinate error %.17g, distance error %.17g, batch effect error %.17g.\n",
        nrow(observed), ncol(observed), coord_error, distance_error, effect_error))
}

composition <- function() {
    f <- fixture()
    wb <- open_packs(f)
    on.exit(wb$close())
    inputs <- stage_inputs(wb)
    fit <- wb$ops$scwbfastmnn$fast_mnn(matrix = inputs$matrix, batch = inputs$batch,
        d = 6L, k = 5L, cos_norm = FALSE, min_batch_skip = 2, space_id_out = "corrected", chunk_size = 19L)
    coords <- fit$space$data()
    merges <- fit$merges$data()
    stopifnot(all(merges$skipped), identical(merges$right_batch, c("south", "west")))

    queries <- f$cells[1:6]
    candidates <- f$cells[-(1:6)]
    search <- wb$ops$scwbrepresentation$knn_neighbors(space = fit$space,
        query_cells = queries, candidate_cells = candidates, k = 4L)
    neighbors <- search$neighbors$data()
    expected <- lapply(queries, function(query) {
        differences <- sweep(coords[candidates, , drop = FALSE], 2L, coords[query, ], "-")
        distances <- sqrt(rowSums(differences^2))
        best <- order(distances)[1:4]
        data.frame(query_cell_id = query, cell_id = candidates[best], distance = distances[best])
    })
    expected <- do.call(rbind, expected)
    error <- max_error(neighbors$distance, expected$distance)
    stopifnot(identical(neighbors$query_cell_id, expected$query_cell_id),
        identical(neighbors$cell_id, expected$cell_id), error <= tolerance)

    upstream <- wb$plan_keep(search$neighbors)
    stopifnot(inputs$batch$key %in% upstream$key[upstream$pending_ancestor])
    preview <- wb$plan_keep(search$neighbors, fit$space)
    stopifnot(identical(preview$key[preview$pending_ancestor], inputs$batch$key),
              all(c("merges", "matrix") %in% preview$output[preview$companion]))
    kept <- wb$keep(space = fit$space, batch = inputs$batch, neighbors = search$neighbors, .warn = FALSE)
    keys <- wb$keys(kept)
    receipt <- wb$receipt()
    merge_row <- receipt$op_name == "scwbfastmnn::fast_mnn" & receipt$output == "merges"
    stopifnot(sum(merge_row) == 1L, !receipt$requested[merge_row], receipt$status[merge_row] == "ok")
    merge_key <- with(receipt[merge_row, ], paste(snapshot_id, run_id, output, sep = "/"))
    wb$close()
    wb <- scwbClient::scwb_open(f$path, read_only = TRUE)
    reopened <- wb$reopen(keys)
    stopifnot(identical(reopened$space$data(), coords), identical(wb$get(merge_key)$data(), merges),
        identical(reopened$neighbors$data(), neighbors))
    cat(sprintf("Composition: %d neighbour rows, max independent Euclidean error %.17g. Space, merge table and neighbours survived reopening.\n",
        nrow(neighbors), error))
}

rejects_incompatible_inputs <- function() {
    f <- fixture()
    wb <- open_packs(f)
    on.exit(wb$close())
    inputs <- stage_inputs(wb)
    original <- wb$staged()$key
    expect_failure <- function(expr, pattern) {
        error <- tryCatch(force(expr), error = identity)
        stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error), ignore.case = TRUE),
            identical(wb$staged()$key, original))
    }
    fast <- wb$ops$scwbfastmnn$fast_mnn
    expect_failure(fast(matrix = "rna", batch = inputs$batch, k = 5L, d = 6L), "measurement|log1p_relative_counts")
    expect_failure(fast(matrix = inputs$matrix, batch = inputs$batch, k = 24L, d = 6L), "smaller than each batch size")
    expect_failure(fast(matrix = inputs$matrix, batch = inputs$batch, k = 5L, d = 6L,
        batch_order = c("north", "south", "absent")), "batch_order must contain")
    expect_failure(fast(matrix = inputs$matrix, batch = inputs$batch, k = 5L, d = 6L,
        cell_ids = names(f$batch)[f$batch == "north"]), "at least two batches")
    expect_failure(fast(matrix = inputs$matrix, batch = inputs$batch, k = 5L, d = 73L), "rank|maximum|bound")
    expect_failure(fast(matrix = inputs$matrix, batch = inputs$batch, k = 5L, d = 1L), "minimum|at least|>=|bound")
    smallest <- fast(matrix = inputs$matrix, batch = inputs$batch, k = 5L, d = 2L, space_id_out = "two_components")
    coordinates <- smallest$space$data()
    stopifnot(is.data.frame(coordinates), identical(names(coordinates), c("cell_id", "x", "y")),
        identical(coordinates$cell_id, f$cells), all(is.finite(coordinates$x)), all(is.finite(coordinates$y)))
    cat("Incompatible measurement, invalid k and d, invalid merge order and single-batch selection all failed without changing staged keys. Two components produced a labelled space.\n")
}

report <- wb_operation_pack_sdk_cases(list(
    reference_agreement = reference_agreement,
    composition = composition,
    rejects_incompatible_inputs = rejects_incompatible_inputs
))
print(report$cases)
if (length(args) >= 2L) saveRDS(report, args[[2L]])
quit(status = if (isTRUE(report$qualified)) 0L else 1L)
