library(scworkbench)

run_example <- function() {
    wb_operation_pack_load("scwbRNA")
    wb_operation_pack_load("scwbFastMNN")
    set.seed(42)
    cells <- sprintf("cell%02d", seq_len(48L))
    genes <- sprintf("gene%02d", seq_len(64L))
    batch <- rep(c("lane1", "lane2"), times = 24L)
    cell_type <- rep(c("one", "one", "two", "two"), times = 12L)
    counts <- matrix(rpois(length(genes) * length(cells), 3), length(genes), dimnames = list(genes, cells))
    counts[1:12, cell_type == "one"] <- counts[1:12, cell_type == "one"] + 5L
    counts[13:24, cell_type == "two"] <- counts[13:24, cell_type == "two"] + 5L
    counts[25:36, batch == "lane2"] <- counts[25:36, batch == "lane2"] + 3L

    bundle <- wb_init_bundle(tempfile("fastmnn-example-"))
    on.exit(wb_close_bundle(bundle), add = TRUE)
    wb_define_cells(bundle, cells, metadata = data.frame(cell_id = cells, batch = batch))
    wb_attach_matrix(bundle, "rna", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
    labels <- wb_session_run_op(wb_session_new(), bundle, "metadata_cell_vector", inputs = list(
        source_column = "batch", value_type = "categorical", vector_name = "batch"))
    normalized <- wb_session_run_op(labels$session, bundle, "scwbrna::matrix_log_normalize", inputs = list(
        matrix = "rna", output_matrix_id = "logrna"))
    fit <- wb_session_run_op(normalized$session, bundle, "scwbfastmnn::fast_mnn", inputs = list(
        matrix = wb_ref_run(normalized$run$run_id, "matrix"), batch = wb_ref_run(labels$run$run_id, "vector"),
        d = 5L, k = 6L, batch_order = c("lane2", "lane1"), space_id_out = "corrected", chunk_size = 12L))
    on.exit(wb_session_discard(fit$session), add = TRUE, after = FALSE)
    coordinates <- wb_space(fit$session$staging_bundle, "corrected", cells = cells)
    stopifnot(identical(dim(coordinates), c(48L, 5L)), identical(rownames(coordinates), cells),
        identical(colnames(coordinates), paste0("fastMNN", 1:5)), all(is.finite(coordinates)))
    print(head(coordinates))
}

run_example()
