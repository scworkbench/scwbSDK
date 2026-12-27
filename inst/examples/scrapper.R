# Run from this package directory. Only developers need scwbSDK.
library(scwbSDK)
rna <- function(measurement, help) matrix_input(measurement, "RNA matrix",
    paste("Gene rows and cell columns.", help), feature_types = "gene", chunk_max = 1000000,
    chunk_help = "Cells per I/O block. The complete selected assay must fit in memory.")
counts <- rna("counts", "Supply nonnegative integer counts.")
logged <- rna("log1p_relative_counts", "Use log1p relative counts from normalize_rna.")
method <- function(symbol) list(
    dependency("scrapper", ">=1.8.0", symbol),
    dependency("SummarizedExperiment", ">=1.36.0", "assay"),
    dependency("Matrix", ">=1.5.0", "colSums"))
gene <- column("character", "Input gene identifier.")

spec <- pack(
    dependencies = list(dependency("scworkbench", ">=0.1.14", "wb_partition_axis"),
                        dependency("scwbBioc", ">=0.1.0", "make_se")),
    operation("rna_qc", "Assess RNA count quality",
        "Report library size, detected genes and a suggested QC flag without changing the cell selection.",
        run = ".qc", intent = c("rna", "qc", "depth", "detected"),
        dependencies = method("quickRnaQc.se"),
        inputs = list(matrix = counts),
        outputs = list(metrics = obs_table("scrapper_rna_qc", "cell",
            "Per-cell counts, detection and suggested retention.", list(
                sum = column("numeric", "Library total across selected genes."),
                detected = column("numeric", "Number of genes with nonzero counts."),
                keep = column("logical", "Whether this cell passes the suggested thresholds."),
                cell_id = column("character", "Input cell identifier."))))),
    operation("normalize_rna", "Normalize RNA library sizes",
        "Calculate natural log of one plus counts scaled to the target library total. Exclude zero-depth cells first.",
        run = ".normalize", intent = c("rna", "normalize", "logcounts"),
        dependencies = method("normalizeRnaCounts.se"),
        inputs = list(matrix = counts),
        parameters = list(scale_factor = parameter("number",
            "Target library size before applying log1p to normalized counts.",
            default = 10000, constraints = list(exclusiveMinimum = 0L))),
        outputs = list(matrix = matrix_output("matrix", "log1p_relative_counts",
            layer = list(parameter = "scale_factor", prefix = "log1p_cp"),
            description = "Gene-by-cell log1p relative counts for variable gene selection."))),
    operation("variable_genes", "Select highly variable genes",
        "Fit a mean-variance trend on log1p relative RNA counts. Return statistics and selection for every gene.",
        run = ".hvg", intent = c("rna", "hvg", "variance", "selection"),
        dependencies = method("chooseRnaHvgs.se"),
        inputs = list(matrix = logged),
        parameters = list(top = parameter("integer", "Target number of genes ranked by excess variance.",
                                          default = 2000L, constraints = list(minimum = 1L))),
        outputs = list(genes = feature_table("scrapper_variable_genes", "matrix",
            "Per-gene variance statistics and selection flag.", list(
                means = column("double", "Mean log expression."),
                variances = column("double", "Observed variance."),
                fitted = column("double", "Variance fitted by the trend."),
                residuals = column("double", "Observed variance minus fitted trend."),
                hvg = column("logical", "Selected as highly variable."),
                feature_id = gene)))),
    operation("pseudobulk", "Sum RNA counts by group",
        "Aggregate counts across cells within each categorical group and report the group size.",
        run = ".aggregate", intent = c("rna", "aggregate", "sum", "group", "pseudobulk"),
        dependencies = method("aggregateAcrossCells.se"),
        inputs = list(matrix = counts, groups = cell_vector_input("categorical", "Groups",
            "One categorical label per selected cell, such as a biological replicate.")),
        outputs = list(totals = obs_table("scrapper_pseudobulk", "feature_group",
            "A long table with one row per gene and group.", list(
                feature_id = gene, group = column("character", "Group label."),
                n_cells = column("integer", "Number of cells assigned to this group."),
                total = column("double", "Summed counts for this gene and group.")))))
)
generate_pack(spec, check = "--check" %in% commandArgs(TRUE))
