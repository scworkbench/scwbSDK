# scwbFastMNN

`scwbFastMNN` adds one operation, `scwbfastmnn::fast_mnn`, to scworkbench. It runs `batchelor::fastMNN` on log-normalized gene expression and publishes a corrected cell embedding and a merge diagnostic table. The installed runner uses `scwbBioc` for validated matrix I/O and temporary `SingleCellExperiment` conversion. `scwbSDK` is required only for authoring and regenerating the manifest.

## Install and run

Install the source archive with `R CMD INSTALL scwbFastMNN_0.1.0.tar.gz` in an R environment with the runtime dependencies from `DESCRIPTION`. The client workflow below also uses `scwbClient`, `scwbRNA` and `scwbRepresentation`. It assumes the writable bundle already contains an RNA counts matrix named `rna` and a metadata field named `batch`.

```r
wb <- scwbClient::scwb_open("analysis.bundle",
    packs = c("scwbRNA", "scwbFastMNN", "scwbRepresentation"))
labels <- wb$ops$core$metadata_cell_vector(source_column = "batch",
    vector_name = "batch", value_type = "categorical")
log_rna <- wb$ops$scwbrna$matrix_log_normalize(matrix = "rna", output_matrix_id = "logrna")
fit <- wb$ops$scwbfastmnn$fast_mnn(matrix = log_rna$matrix, batch = labels$vector,
    d = 20L, k = 15L, space_id_out = "corrected")
head(fit$space$data())
fit$merges$data()
# Choose disjoint cell ID sets in the fitted space for this directed search.
coords <- fit$space$data()
query <- head(rownames(coords), 10L)
candidates <- setdiff(rownames(coords), query)
knn <- wb$ops$scwbrepresentation$knn_neighbors(space = fit$space, query_cells = query,
    candidate_cells = candidates, k = 5L)
saved <- wb$keep(corrected = fit$space, batch = labels$vector, neighbors = knn$neighbors,
    .warn = FALSE)
keys <- wb$keys(saved)
wb$close()
```

Keeping the space also keeps its merge diagnostics. Keep the staged batch vector explicitly if you want its own durable reference. Reopen retained results with `wb$reopen(keys)`. Use cell IDs to align the returned coordinates with other data. The client can retrieve stored coordinates in bundle order after a reordered fitting selection. With `d = 2`, `$data()` returns a data frame with `cell_id`, `x` and `y`. Higher-dimensional fits return coordinate matrices with cell IDs as row names.

Run the complete bundled synthetic teaching example in a fresh R process with `source(system.file("examples", "fast_mnn.R", package = "scwbFastMNN", mustWork = TRUE))`. It uses `scwbRNA` and the public scworkbench session API. Method notes and input contracts are discoverable from `wb$method("scwbfastmnn::fast_mnn")` and `wb$help("scwbfastmnn::fast_mnn")`.

## Choose inputs and read the results

Use finite, nonnegative log1p relative counts with shared genes in rows. Select comparable biological populations and use batch labels that represent technical groups. `cos_norm = TRUE` requires a positive expression norm per cell. Core fits the intersection of requested cells, matrix coverage and batch-label coverage. Review the effective cell IDs when either input has partial coverage.

`k` must be smaller than the smallest selected batch, with at least two batches present. `d` must be at least two for a native space, and is bounded by the selected gene count and by one fewer than the selected cells. The defaults `k = 20` and `d = 50` match batchelor's defaults. Choose smaller values for small datasets. Supply `batch_order` explicitly when scientific or technical knowledge suggests which batch should be the initial reference. The default radix order makes the choice reproducible. It can be sensitive to labels and need not be the best order biologically.

Use the corrected space for cell-level comparisons such as neighbours, clustering, and visualization. Use measured expression for gene-level inference. The merge table shows the batches in each merge, pair counts, effect sizes and skip status. Review it alongside biological labels and checks of cell-type preservation. The batch-correction assumptions and diagnostics are documented in `?batchelor::fastMNN`.

The wrapper fits in memory with batchelor's default PCA, nearest-neighbour and serial execution backends. `chunk_size` controls reads, while fitting still requires the complete selected assay. The exposed merge order is progressive. Advanced batchelor arguments such as hierarchical merge trees, reference-cell restrictions and alternate backends are available via the original R API. The pack publishes corrected coordinates and compact merge diagnostics. Its output contract has no projection model, reconstructed expression layer, individual pair table or lost-variance table.

## Author checks

From the package root, run `Rscript tools/contracts.R --check` to verify that the generated manifest and registration entry point agree with the SDK declaration. Run `scworkbench::wb_operation_pack_check(".", level = "contract", trusted = TRUE)` for the isolated installed qualification with `BPCells`, `scwbClient`, `scwbRNA` and `scwbRepresentation` available. In a regular R library, `R CMD check` also runs `tests/run_contract_tests.R`. The tests use synthetic counts and do not require external data.
