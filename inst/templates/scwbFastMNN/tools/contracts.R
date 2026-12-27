library(scwbSDK)

spec <- pack(
    namespace = "scwbfastmnn",
    dependencies = list(
        dependency("scworkbench", ">=0.1.14", "wb_partition_axis"),
        dependency("scwbBioc", ">=0.1.0", "make_sce"),
        dependency("batchelor", ">=1.24.0", "fastMNN")
    ),
    operation(
        "fast_mnn", "Correct RNA batches with fastMNN",
        "Estimate mutual nearest neighbour corrections in a joint PCA of normalized RNA. Use the corrected coordinates for cell-level comparisons where batches share biological populations.",
        intent = c("rna", "integration", "batch correction", "fastmnn", "embedding"),
        inputs = list(
            matrix = matrix_input(
                "log1p_relative_counts", "Log-normalized RNA",
                "Finite nonnegative natural log1p relative counts with shared gene rows and cells in columns. A staged or retained scwbRNA normalized matrix can supply this input.",
                feature_types = "gene", chunk_help = "Maximum cells per input read. The full selected assay and method workspace must fit in memory."
            ),
            batch = cell_vector_input("categorical", "Batch labels",
                "Categorical technical batch per cell. Every admitted cell needs a nonempty label. Pass a staged or retained cell vector explicitly.")
        ),
        outputs = list(
            space = space_output("matrix",
                "Corrected cell-by-component coordinates in fastMNN1, fastMNN2, and subsequent component order. Use Euclidean distances for cell-level neighbour search or visualization.",
                dimensions = "d", prefix = "fastMNN", axis = "corrected_components"),
            merges = obs_table("fast_mnn_merges", "merge_step",
                "One row per progressive merge in execution order. Interpret pair counts and relative effect sizes with the corrected coordinates.",
                list(
                    step = column("integer", "One-based merge index."),
                    left_batches = column("character", "Prior reference batch labels encoded as comma-separated quoted strings."),
                    right_batch = column("character", "Batch label added to the reference."),
                    n_pairs = column("integer", "Number of mutual nearest neighbour pairs found."),
                    relative_batch_size = column("double", "Relative magnitude of the batch effect reported by batchelor."),
                    skipped = column("logical", "Whether batchelor skipped correction at this merge.")
                ))
        ),
        parameters = list(
            d = parameter("integer", "Number of corrected components. Minimum is two for a native space. Maximum is the smaller of selected gene count and selected cell count minus one.",
                default = 50L),
            k = parameter("integer", "Number of neighbours for MNN detection. Must be less than the size of every admitted batch.",
                default = 20L, constraints = list(minimum = 1L)),
            cos_norm = parameter("boolean", "Use cosine normalization before PCA. Each admitted cell must have a positive expression norm when enabled.", default = TRUE),
            ndist = parameter("number", "Bandwidth multiplier of the median neighbour distance for the correction kernel.",
                default = 3, constraints = list(exclusiveMinimum = 0)),
            min_batch_skip = parameter("number", "Skip corrections with a relative batch effect below this threshold.",
                default = 0, constraints = list(minimum = 0)),
            batch_order = string_vector("Batch labels in progressive merge order. Supply every admitted label once. NULL sorts labels in radix order.",
                default = NULL, nullable = TRUE, unique = TRUE, min_items = 2L, min_length = 1L),
            seed = parameter("integer", "Local RNG seed for the Bioconductor PCA. The caller's RNG state is restored.",
                default = 1L, constraints = list(minimum = 0L, maximum = .Machine$integer.max)),
            space_id_out = parameter("string", "New identifier for the corrected space.",
                default = "fast_mnn", constraints = list(minLength = 1L))
        ),
        requires = list(space = "merges")
    )
)

generate_pack(spec, check = "--check" %in% commandArgs(TRUE))
