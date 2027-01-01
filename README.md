# scwbSDK

[Start here with scwbClient](https://github.com/scworkbench/scwbClient/blob/candidate/release-01/START-HERE.md) · Open a synthetic investigation and compare two analyses.


Write one R declaration for each operation. Generate the current scworkbench manifest and the R registration function during development. Commit those two files with the declaration. An installed operation pack can run without scwbSDK.

## Build and test a learned space

Copy the installed fastMNN example into a new directory from R. It contains a complete package, synthetic data generator and tests. Replace the pilot author and licence details before distribution.

```r
guides <- system.file("sdk/operation-packs", package = "scworkbench", mustWork = TRUE)
file.show(file.path(guides, "DOCUMENTATION.md"))
src <- system.file("templates/scwbFastMNN", package = "scwbSDK", mustWork = TRUE)
stopifnot(!file.exists("scwbFastMNN"), file.copy(src, ".", recursive = TRUE))
```

Open `tools/contracts.R`. The output below uses the matrix input's ordered reader, the declared integer `d` and the string `space_id_out`. The SDK enforces a minimum of two dimensions and supplies the two-dimensional view in the output help. The default upper bound is the smaller of the selected feature count and cell count minus one. Check this assumption for your method.

```r
space_output("matrix", "Batch-corrected coordinates.", dimensions = "d",
             prefix = "fastMNN", axis = "corrected_components")
```

Read `R/fast-mnn.R` alongside the declaration. It obtains the selected axes from `context$inputs$matrix`, aligns the categorical payload from `readers$batch()`, reads ordered blocks with `scwbBioc::read_assay()` and writes the coordinates through `writers$write_space()`. Chunking limits reads. The fit still needs the entire selected assay in memory.

Use `inst/scworkbench/methods.json` to connect method claims to named validation cases. Register the example from `inst/examples/` in `inst/scworkbench/examples.tsv`. Follow the installed documentation guide above for evidence requirements. The same directory contains `SPACE_GUIDE.md`, `MATRIX_SELECTIONS.md` and `callbacks.json`.

With the dependencies in DESCRIPTION installed, run these commands from the copy. BPCells is a test dependency because the synthetic fixture writes a sparse counts matrix. The composition test uses scwbRNA for normalization and scwbRepresentation for neighbour search, then saves and reopens results.

```sh
Rscript tools/contracts.R
Rscript tools/contracts.R --check
R CMD INSTALL .
Rscript tests/run_contract_tests.R
```

## Train and transform a model without an embedding

See the complete `templates/scwbLimma` example installed with this SDK. Start at `tools/contracts.R`, then follow `inst/examples/workflow.R`. Run `tests/run_contract_tests.R` after installing the pack to compare native results and reopen a saved fit in a separate R process.

```r
fit <- matrix_model_output("Unmoderated coefficients.", "limma", "limma_marraylm_v1",
    "fit.rds", "expression", "summary", files = 8L, bytes = 268435456L)
```

Declare the string `model_id` parameter and the summary output. For a transform use a self-linked `model_input()` as the source, set `derived = TRUE` and choose a new ID. The transform retains the original training identity. Use the actual model reference so the immediate dependency appears in the DAG.

- `matrix_input(NULL, ...)` accepts unrestricted layers. Validate the scientific scale in the runner. Use `features = "features"` to generate an ordered feature selector.
- Use `required_id = TRUE` in `matrix_output()` for mandatory nonempty IDs. Give each matrix its own identifier.
- Use `paired = list(input = "expression", output = "precision", peer_output = "expression")` on weights to require matching output roles from one run. Inspect the read-only producer through `context$inputs$weights$producer_association$producer_occurrence`.
- Supply optional pack inputs explicitly. Omitting one or supplying NULL ignores active aliases. Declared model defaults still apply.
- Declare arrays of records with `schema_parameter(schema, display = "list", help = "...")`. Set the schema type to array, item type to object, declare properties and required names, and disable additional properties.
- Source example helpers with `source(system.file("examples", "workflow_helpers.R", package = "scwbLimma"), local = TRUE)` so the checker traces calls. Independent DAG branches may appear in any topological order. Test dependencies and counts.

## Start with one operation

Create a standard R operation pack with DESCRIPTION and NAMESPACE. Its NAMESPACE must export `register_operation_pack`. Declare runtime packages in DESCRIPTION, including scworkbench. Put the scientific runner in R with the signature `function(readers, writers, params, context)`. Keep the authoring script under tools so installation does not execute it.

By default, the runner for `depth` is `.run_depth`. Use `run` to specify another name. Here is a compact example for a runner named `.qc` that reads RNA counts and returns an observation table. Save it as `tools/contracts.R` in your pack.

```r
library(scwbSDK)
spec <- pack(
    dependencies = list(dependency("scworkbench", ">=0.1.14", "wb_prim_obs_table")),
    operation("depth", "Measure RNA depth",
        "Sum gene counts for each selected cell.",
        run = ".qc", intent = c("depth", "counts"),
        inputs = list(matrix = matrix_input("counts", "RNA",
            "Raw counts with genes in rows.", feature_types = "gene")),
        outputs = list(depth = obs_table("cell_depth", "cell",
            "Total counts per cell.", list(
                cell_id = column("character", "Input barcode."),
                total = column("double", "Sum across selected genes.")))))
)
generate_pack(spec, check = "--check" %in% commandArgs(TRUE))
```

From the pack root, run `Rscript tools/contracts.R`. Inspect the changes in `inst/scworkbench/operation-pack.json` and `R/register-generated.R`. Remove any previous definition of the registration function when migrating a pack. Run `Rscript tools/contracts.R --check` in CI. It exits with an error on drift and leaves both files untouched.

Use `compile_pack(spec)` for a preview. Generation asks core to validate the manifest before writing. Run `scworkbench::wb_operation_pack_check(".", level = "contract", trusted = TRUE)` against your own trusted source to test installed behavior. The author supplies the runnable contract tests, method notes and examples. A successful compilation cannot establish the correctness of a callback.

## Decisions for the author

- Supply scientific requirements, units, labels, table columns in returned order and parameter bounds. The compiler does not infer a measurement from an assay name.
- A matrix input generates the reader and its chunk parameter. Choose an upper limit explicitly if the operation requires one. Shared block parameters must agree. A matrix output adds a nullable ID and a false overwrite default.
- Put common requirements on the pack. An operation can override a requirement with the same ID. Dependency probes describe execution requirements. They do not update DESCRIPTION.
- To retain B with A and C with B, use `requires = list(a = "b", b = "c")`. Saving A now requires all three. For mutual retention of every output use `together = TRUE`. Core requires every sibling for multi-output graphs and model outputs.
- Use `input()`, `output()` and `operation(fields = ...)` to pass explicit current-schema fields. Use lists for JSON arrays, including one-element arrays. Use `schema_parameter()` for structured parameter types beyond the scalar and string vector helpers.

The installed file `system.file("examples", "scrapper.R", package = "scwbSDK")` contains the complete four-operation example. Run it only in its matching pack. For a new pack, adapt the declarations and supply matching scientific runners.

## Describe a repeated field once

A pack can use one local vocabulary for columns with the same name, type, meaning and availability. Each table lists its columns in the order the runner returns them.

```r
cols <- column_set(
    cell_id = column("character", "Cell barcode."),
    depth = column("double", "Total observed counts per cell.")
)
qc <- cols("cell_id", "depth", detected = column("integer", "Detected features."))
adjusted <- cols("cell_id", depth = column("double", "Depth after subsampling."))
```

The second table defines its own depth. The original definition stays available to other tables. Misspelled shared names and duplicate columns fail during declaration.

## Reusing contracts

Define a common graph input once and reuse it across operations. Each operation still declares its own scientific constraints.

```r
network <- graph_input("Source", "Undirected graph.", "ordinary_undirected_auto_v1")
scores <- table_input("Scores", "Numeric node properties.", column_parameters = "variables")
inputs <- list(source = network, scores = scores)
parameters <- list(variables = string_vector("Columns to compare.", min_items = 1L))
```

Pass these inputs and parameters to `operation()` with `required = "variables"`. The compiler checks the column parameter names. For a fixed table schema, supply `type` and a named vector of required column types instead. Use `column(..., when = "Present for weighted graphs")` to explain conditional output columns. The runner implements the condition.

Ordinary graphs use unbound identities. Declare their limits once and pass the same budget list to each `graph_output()`. Use explicit native declarations for other graph binding policies.

## From fitting to projection

A model producer names its source space and the outputs aligned to its fitted cells. A consumer names the accepted engine and type, and the payload reader used by its runner. The compiler derives the links using the actual port names.

```r
limits <- list(maximum_selected_cells = 1000000L, maximum_combined_id_bytes = 67108864L,
               maximum_id_bytes = 1024L, maximum_family_keys = 64L)
fit <- model_output("Fitted trajectory.", "slingshot", "slingshot", "model.rds",
    source = "fit_space", siblings = c("pseudotime", "lineage_weights"),
    files = 8L, bytes = 1073741824L, axis_limits = limits)
projection_input <- model_input("Fit", "Project this trajectory.",
    models = c(slingshot = "slingshot"), reader = "fitted_model",
    files = 8L, bytes = 1073741824L)
```

A plain cell vector must cover the fitted axis. Each member of a vector family may cover a subset. Use companions for additional required model terminals such as curves and an adoption summary. Check the numerical alignment in the scientific tests. For metadata-only access, use an explicit input declaration with the corresponding read mode.

For independent retention groups, use `together = list(c("scores", "diagnostics"), c("trend", "summary"))`. Groups partition the outputs. A contained model or graph requires a single group.

Use `schema_parameter()` for structured arrays and union types. Include display and help for new public parameters. Omitting both preserves a schema-only field for exact migration. Use the ordinary scalar helpers whenever possible for their additional authoring checks.


## Choosing input and provenance helpers

Use `cell_vector_input("continuous", "Time", "Pseudotime for each cell.")` for one selected vector. Choose `family = TRUE` only if the runner reads a family. When a selection needs a specific role, use `selection = TRUE` and supply the role. A reference-only input needs an explicit reference declaration. The compiler never chooses from free text.

For a unique set of strings that also accepts NULL, use `string_vector("Requested keys.", nullable = TRUE, unique = TRUE)`. Omitting the default leaves the parameter without a default.

When a runner uses the standard registry read names and copies named metadata from a summary, these helpers replace the repeated fields inside an operation.

```r
fields <- list(
    registry_reads = ancestry_reads(c("signal", "depth")),
    retained_parameters = retained_fields("summary", c("n_cells", "n_features"))
)
```

The first helper declares reads called `signal_ancestry` and `depth_ancestry`. Keep custom names explicit. For existing packs whose all-output retention groups use sorted names, choose `pack(..., retention_order = "lexical")`. This preserves output declaration order and leaves explicit groups untouched.

## Match upstream R names

The installed scwbLimma template shows how a pack can expose functions such as `lmFit` and `contrasts.fit`. Set `Config/scwbClient/Calls` in DESCRIPTION to an exported function name. Its sole argument is a named list of the pack's ordinary operation handles. Return a named list with one entry per public spelling, each containing `operation` (the canonical local name) and `call` (the function). Use that handle to run the operation and return its outputs unchanged. Translate only arguments and reference selections in the client. Keep scientific work, validation and typed publication inside the registered runner. Reject unsupported arguments. Existing names may only map to themselves.

Use repeated engine names in `model_input()` to allow distinct model types for the same engine, for example `c(limma="limma_ebayes_v1",limma="limma_treat_v1")`. Identical pairs are rejected.

### Document structured arguments

Declare record fields, types and required names in each list parameter's schema.
Include a complete R value in the parameter help, including the outer list.
For repeated records show two items so the nesting is visible. Check the installed
operation with `wb$guide(id, format = "compact")`. The client derives field
summaries from the contract. The full declarations remain accessible through
`wb$guide(id, format = "list")$parameters[[key]]$schema`.
