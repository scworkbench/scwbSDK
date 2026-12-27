library(scwbSDK)

str_param <- function(help, default) {
    if (missing(default)) parameter("string", help, constraints = list(minLength = 1L))
    else parameter("string", help, default = default, constraints = list(minLength = 1L))
}
choice <- function(values, default, help) {
    parameter("string", help, default = default, constraints = list(enum = as.list(values)))
}
num <- function(help, default, low, high, strict_low = FALSE) {
    limits <- if (strict_low) list(exclusiveMinimum = low, maximum = high)
    else list(minimum = low, maximum = high)
    if (missing(default)) parameter("number", help, constraints = limits)
    else parameter("number", help, default = default, constraints = limits)
}
integer_param <- function(help, default, low, high) {
    parameter("integer", help, default = default, constraints = list(minimum = low, maximum = high))
}
flag <- function(help, default = FALSE) parameter("boolean", help, default = default)
record_array <- function(properties, help, nullable = FALSE, max_items = 100000L) {
    schema <- list(type = if (nullable) list("array", "null") else "array",
        minItems = 1L, maxItems = max_items,
        items = list(type = "object", additionalProperties = FALSE,
            properties = properties, required = as.list(names(properties))))
    if (nullable) schema["default"] <- list(NULL)
    schema_parameter(schema, help = help, display = "list")
}
text <- list(type = "string", minLength = 1L)
number <- list(type = "number")

assay_input <- function(label, help, reader, contract, required = TRUE) {
    matrix_input(contract$measurement, label, help, feature_types = unlist(contract$feature_types),
        reader = reader, chunk = 256L, chunk_max = 2000L, features = "features", required = required,
        chunk_help = "Maximum samples per read. The full selected assay must fit in memory.",
        paired = if (!required) list(input = "expression", output = "precision", peer_output = "expression"))
}
counts <- assay_input("RNA counts", "Nonnegative integer RNA counts per gene and sample. Samples use the bundle cell axis.",
    "counts_blocks", list(measurement = "counts", feature_types = list("gene")))
expression <- assay_input("Log-scale expression",
    "Finite log-scale gene expression with samples in columns. Use voom log2 CPM or a suitable explicitly selected numeric log-scale matrix.",
    "expression_blocks", list(layers = "any"))
weights <- assay_input("Precision weights", "Optional positive observation-level precision weights with exactly the expression gene and sample IDs.",
    "weight_blocks", list(measurement = "limma_precision_weights", feature_types = list("gene")), required = FALSE)
design_in <- table_input("Design", "Design from scwblimma::make_design. Must cover the selected samples exactly.",
    type = "limma_design_v1", columns = c(sample_id = "character", coefficient = "character", value = "double"),
    bound = FALSE)
group <- input("cell_vector", "Sample groups", "Optional categorical vector of groups. Supply either groups or numeric design entries.", fields = list(
    participation = "selected", required = FALSE, vector_contract = list(role = "any", value_kinds = list("categorical"))))
block <- input("cell_vector", "Sample blocks", "Optional categorical vector naming the independent subject or block for each selected sample. Include at least two blocks and at least one repeated block.", fields = list(
    participation = "selected", required = FALSE, vector_contract = list(role = "any", value_kinds = list("categorical"))))
corr_in <- table_input("Correlation estimate", "Optional consensus estimate from duplicate_correlation, with matching selected design and block membership. Use either this estimate or a numerical correlation.", type = "limma_consensus_correlation_v1",
    columns = c(correlation = "double", design_digest = "character", block_digest = "character"), bound = FALSE, optional = TRUE)
contrast_in <- table_input("Contrasts", "Optional contrast_matrix output from make_contrasts using the identical design. Omit or pass NULL to evaluate the supplied coefficients.", type = "limma_contrasts_v1",
    columns = c(contrast = "character", coefficient = "character", value = "double", design_digest = "character"), bound = FALSE, optional = TRUE)

cols <- column_set(
    sample_id = column("character", "Sample identifier on the bundle cell axis."),
    coefficient = column("character", "Syntactic R design coefficient name."),
    value = column("double", "Numeric matrix entry."),
    design_digest = column("character", "SHA-256 of the canonically ordered sample-by-coefficient design using R serialization version 2."),
    contrast = column("character", "Contrast identifier, or original coefficient name without a contrast table."),
    feature_id = column("character", "Original fitted gene or feature identifier."),
    correlation = column("double", "Consensus within-block correlation on the correlation scale."),
    block_digest = column("character", "SHA-256 of the sample-keyed block vector using R serialization version 2."),
    sample_count = column("integer", "Number of fitted samples."),
    feature_count = column("integer", "Number of fitted features.")
)

fit_type <- "limma_marraylm_v1"
fit_bytes <- 268435456L
fit_ref <- matrix_model_output("Native unmoderated MArrayLM with authenticated expression axes and fitted design.",
    "limma", fit_type, "fit.rds", "expression", "summary", 8L, fit_bytes)
fit_in <- model_input("Linear fit", "Unmoderated fit from lm_fit or contrast_fit, staged or retained. Apply new contrasts to the original lm_fit. The model carries the original fitted sample and feature axes.",
    models = c(limma = fit_type), reader = "fitted_model", files = 8L, bytes = fit_bytes)

cor_param <- parameter("number", "Explicit within-block correlation. It must define positive definite compound-symmetric block matrices. Omit when using correlation_estimate.", nullable = TRUE,
    default = NULL, constraints = list(exclusiveMinimum = -1, exclusiveMaximum = 1))

sizes <- scwbBioc::effective_library_schema()
sizes_in <- table_input("Effective library sizes",
    "Reference the normalization table for these exact counts. Omit for raw column sums. Exclusive with external lib_sizes.",
    sizes$type, sizes$columns, optional = TRUE)
voom_params <- list(
    
    lib_sizes = record_array(list(sample_id = text, size = list(type = "number", exclusiveMinimum = 0)),
        "External numeric sizes only, e.g. list(list(sample_id = 's1', size = 12000), list(sample_id = 's2', size = 15000)). Use library_sizes for recorded normalization. Supply one per selected sample, including any external scaling factors. Omission uses selected column sums.", nullable = TRUE),
    normalize_method = choice(c("none", "scale", "quantile", "cyclicloess"), "none", "Between-sample normalization applied by limma to log2 CPM."),
    span = num("LOWESS window as a fraction of genes.", 0.5, 0, 1, TRUE),
    adaptive_span = flag("Allow limma to choose a span based on the number of genes."),
    correlation = cor_param
)
voom_op <- function(name, quality) {
    params <- voom_params
    if (quality) params <- c(params, list(
        quality_method = choice(c("genebygene", "reml"), "genebygene", "Method for estimating sample quality weights."),
        max_iter = integer_param("Maximum quality-weight iterations for the REML algorithm.", 50L, 1L, 1000L),
        tolerance = num("Convergence tolerance for REML quality weights.", 1e-5, 0, 1, TRUE)))
    outputs <- list(
        expression = matrix_output("counts", "limma_log2_cpm", "limma_log2_cpm", "Voom log2 CPM on the selected gene and sample axes.",
            id = "expression_id", overwrite = "overwrite_expression", required_id = TRUE),
        precision = matrix_output("counts", "limma_precision_weights", "limma_precision_weights", "Observation-level inverse variance weights on the same axes as the voom expression matrix.",
            id = "weights_id", overwrite = "overwrite_weights", required_id = TRUE))
    if (quality) outputs$quality <- obs_table("limma_quality_weights_v1", "sample",
        "Estimated relative sample quality weights. The weights matrix already incorporates them.",
        cols("sample_id", quality_weight = column("double", "Relative per-sample quality weight.")))
    operation(name, if (quality) "Estimate voom and sample quality weights" else "Estimate mean–variance weights with voom",
        if (quality) "Use voomWithQualityWeights to jointly account for abundance-dependent variance and sample quality."
        else "Use voom to put counts on the log2 CPM scale and estimate observation-level precision weights.",
        intent = c("rna", "voom", "precision weights", "differential expression"),
        inputs = list(counts = counts, design = design_in, block = block, correlation_estimate = corr_in, library_sizes = sizes_in),
        outputs = outputs, parameters = params,
        together = TRUE)
}

eval_params <- list(
    trend = flag("Model the empirical Bayes prior variance as a function of mean log expression."),
    robust = flag("Use limma's robust prior variance estimation."),
    top_n = integer_param("Maximum rows per contrast in the ranked table. Zero returns every row passing the table filters.", 10L, 0L, .Machine$integer.max),
    adjust_method = choice(c("BH", "BY", "holm", "bonferroni", "none"), "BH", "Multiple-testing adjustment. Rankings adjust across all fitted features within a contrast. Calls use the chosen decision scope."),
    top_p = num("Maximum adjusted P value for inclusion in the ranked table.", 1, 0, 1),
    top_lfc = num("Minimum absolute estimated log2 fold change for inclusion in the ranked table.", 0, 0, 1000),
    call_p = num("Maximum adjusted P value for directional decisions.", 0.05, 0, 1)
)
eval_op <- function(name, thresholded) {
    params <- eval_params
    params$sort_by <- choice(c("P", "logFC", "AveExpr", "t", "none", if (!thresholded) "B"),
        if (thresholded) "P" else "B", "limma ranked table ordering within each contrast.")
    params$decision_method <- choice(c("separate", "global", if (!thresholded) c("hierarchical", "nestedF")),
        "separate", "Multiple-testing scope for decideTests. Separate adjusts each contrast and global adjusts across all contrast-feature tests.")
    if (thresholded) params$lfc <- num("Minimum absolute true log2 fold change tested by treat.", low = 0, high = 1000)
    else params$proportion <- num("Prior proportion of differentially expressed features for estimation of log odds.", 0.01, 0, 0.999999, TRUE)
    all_cols <- cols("contrast", "feature_id",
        rank = column("integer", "One-based position in this contrast's filtered ranked table."),
        log_fc = column("double", "Estimated log2 fold change when using log2 expression and a fold-change contrast."),
        average_expression = column("double", "Average expression on the input scale."),
        statistic = column("double", "limma moderated test statistic."),
        p_value = column("double", "Unadjusted test P value."),
        adjusted_p = column("double", "P value adjusted within this contrast over all fitted features."))
    if (!thresholded) all_cols$log_odds <- column("double", "Empirical Bayes log odds of differential expression.")
    operation(name, if (thresholded) "Test against a minimum effect using treat" else "Moderate variance with empirical Bayes",
        "Apply optional named contrasts and moderate the existing coefficients and standard errors. Publish a ranked table and directional decisions without refitting expression.",
        intent = c("limma", "differential expression", "contrasts", "ranked genes", if (thresholded) "minimum effect" else "empirical bayes"),
        inputs = list(fit = fit_in, contrasts = contrast_in),
        outputs = list(
            ranked = obs_table(if (thresholded) "limma_treat_rank_v1" else "limma_ebayes_rank_v1", "feature_contrast",
                "One ranked record per reported feature and contrast. Each contrast has its own rank and adjusted P values.", all_cols),
            decisions = obs_table("limma_decisions_v1", "feature_contrast",
                "Directional calls for every fitted feature in every evaluated contrast, before ranked-table filtering.",
                cols("contrast", "feature_id", decision = column("integer", "Down (-1), no directional call (0) or up (+1) by limma's directional test.")))),
        parameters = params, required = if (thresholded) "lfc" else character())
}

derived_op <- function(name, title, description, type, parameters = list(), contrast = FALSE) {
    inputs <- list(fit = fit_in)
    if (contrast) {
        inputs$fit$doc$help <- "Original unmoderated lm_fit result, staged or retained."
        inputs$contrasts <- contrast_in
        inputs$contrasts$spec$required <- TRUE
        inputs$contrasts$doc$help <- "Required contrast_matrix from make_contrasts using the original fit design."
    }
    operation(name, title, description, intent = c("limma","model",name),
        inputs = inputs, outputs = list(
            model = matrix_model_output(description, "limma", type, "fit.rds",
                "fit", "summary", 8L, fit_bytes, derived = TRUE),
            summary = obs_table("limma_transform_v1", "fit",
                "Number of genes and coefficients in this transformed fit.",
                list(genes = column("integer","Fitted genes."),
                     coefficients = column("integer","Output coefficients.")))),
        parameters = c(parameters,list(model_id = str_param("New identifier for this transformed model.", name))),
        required = if ("lfc" %in% names(parameters)) "lfc" else character(), together = TRUE)
}
moderation <- function(method) {
    threshold <- method == "treat"
    params <- eval_op(paste0("evaluate_",method),threshold)$parameters
    derived_op(paste0("moderate_",method), paste("Moderate a linear fit with",method),
        paste("Save the",method,"model for repeated ranking and decision thresholds without repeating moderation."),
        paste0("limma_",method,"_v1"),params[intersect(names(params),c("trend","robust","proportion","lfc"))])
}
report <- function(method) {
    name <- paste0("report_",method)
    base <- eval_op(paste0("evaluate_",method), method == "treat")
    operation(name, paste("Rank a saved",method,"model"),
        paste("Compute ranked results and directional calls directly from a saved",method,"fit."),
        intent = c("limma","rank","decisions",method),
        inputs = list(model = model_input("Moderated fit",paste("Use the model output of moderate_",method,sep=""),
            c(limma = paste0("limma_",method,"_v1")), "fitted_model", 8L, fit_bytes)),
        outputs = base$outputs, parameters = base$parameters[setdiff(names(base$parameters),
            c("trend","robust","proportion","lfc"))])
}

posterior <- model_input("Moderated model", "Use the model from eBayes or treat.",
    c(limma="limma_ebayes_v1",limma="limma_treat_v1"), "fitted_model", 8L, fit_bytes)
table_op <- operation("top_table", "Rank genes with limma topTable",
    "Rank a single coefficient by moderated t evidence or use the joint F test for multiple coefficients. Each selected coefficient has one row per ranked gene.",
    intent=c("topTable","rank","differential expression"),inputs=list(fit=posterior),
    outputs=list(ranked=obs_table("limma_top_table_v1","feature_contrast",
        "Rows share rank, F statistic and P values within a joint test. B is absent for joint and treat tests.",
        cols("contrast","feature_id",rank=column("integer","Gene rank in the selected test."),
             log_fc=column("double","Estimated coefficient."),average_expression=column("double","Mean expression."),
             statistic=column("double","Moderated t or joint F statistic."),test=column("character","Test statistic family."),
             p_value=column("double","Raw P value."),adjusted_p=column("double","Adjusted P value."),
             log_odds=column("double","Posterior log odds where available, otherwise missing.")))),
    parameters=list(coef=string_vector("Coefficient names or one-based indices encoded as strings. Omit for limma defaults.",
        default=NULL,nullable=TRUE,unique=TRUE,min_items=1L,min_length=1L),
        by_index=flag("Interpret coef entries as one-based column indices."),
        number=integer_param("Maximum ranked genes. Use -1 for all genes.",10L,-1L,.Machine$integer.max),
        adjust_method=eval_params$adjust_method, sort_by=choice(c("B","F","P","t","logFC","AveExpr","none"),"B",
            "Native sorting method. Select P for treat."),
        p_value=eval_params$top_p,lfc=eval_params$top_lfc))
calls_op <- operation("decide_tests", "Classify differential expression with limma decideTests",
    "Apply directional testing to the complete moderated model independently of ranking.",
    intent=c("decideTests","directional calls"),inputs=list(object=posterior),
    outputs=report("ebayes")$outputs["decisions"],
    parameters=list(method=choice(c("separate","global","hierarchical","nestedF"),"separate","Multiple testing scope."),
        adjust_method=eval_params$adjust_method,p_value=eval_params$call_p,
        lfc=num("Minimum absolute estimated fold change on the log scale.",0,0,1000)))

spec <- pack(namespace = "scwblimma", dependencies = list(
        dependency("scworkbench", ">=0.1.15", "wb_prim_model_ref"),
        dependency("scwbBioc", ">=0.1.2", "validate_library_sizes"),
        dependency("limma", ">=3.64.3", "voomWithQualityWeights"),
        dependency("statmod", ">=1.5.0", "mixedModel2Fit"),
        dependency("digest", ">=0.6.0", "digest")),
    operation("make_design", "Construct a sample-by-coefficient design",
        "Build a no-intercept design from a categorical sample vector, or explicitly provide every sample/coefficient/value entry of a numeric design.",
        intent = c("limma", "design matrix", "sample groups", "covariates"),
        inputs = list(group = group),
        outputs = list(design = obs_table("limma_design_v1", "design_entry", "Explicit numeric design entries in coefficient-major order.", cols("sample_id", "coefficient", "value"))),
        parameters = list(entries = record_array(list(sample_id = text, coefficient = text, value = number),
                "Explicit sample, coefficient and value for every numeric design entry. Coefficient order is first occurrence. Use either entries or group. Example entry inside the outer list is list(sample_id = 's1', coefficient = 'A', value = 1).", nullable = TRUE),
            group_order = string_vector("Optional group levels in coefficient order. Omission sorts them by identifier. Every selected group must occur once.",
                nullable = TRUE, default = NULL, min_length = 1L, min_items = 1L, unique = TRUE))),
    voom_op("voom", FALSE),
    voom_op("voom_quality", TRUE),
    operation("duplicate_correlation", "Estimate consensus within-block correlation",
        "Use duplicateCorrelation on log-scale expression and optional precision weights to estimate a common within-block correlation across fitted features.",
        intent = c("limma", "duplicate correlation", "paired", "repeated measures"),
        inputs = list(expression = expression, weights = weights, design = design_in, block = cell_vector_input("categorical", "Sample blocks", "Subject or block for each selected sample.")),
        outputs = list(estimate = obs_table("limma_consensus_correlation_v1", "fit",
            "Single consensus correlation using the trimmed mean of gene-wise Fisher-transformed estimates.",
            cols("correlation", "design_digest", "block_digest", "sample_count",
                valid_features = column("integer", "Number of features with finite Fisher-transformed correlation estimates.")))),
        parameters = list(trim = num("Proportion trimmed from each tail of Fisher-transformed correlations.", 0.15, 0, 0.499999))),
    operation("lm_fit", "Fit gene-wise linear models",
        "Use limma lmFit with a full-rank design, optional precision weights and optional compound-symmetric within-block correlation. Retain the native unmoderated fit for later contrasts.",
        intent = c("limma", "linear models", "weighted least squares", "differential expression"),
        inputs = list(expression = expression, weights = weights, design = design_in, block = block, correlation_estimate = corr_in),
        outputs = list(model = fit_ref, summary = obs_table("limma_fit_summary_v1", "fit",
            "Fit dimensions and blocking details. Retained together with the model.",
            cols("sample_count", "feature_count", "design_digest",
                coefficient_count = column("integer", "Number of design columns."),
                weighted = column("logical", "Whether observation precision weights were used."),
                blocked = column("logical", "Whether compound-symmetric within-block correlation was used."),
                correlation = column("double", "Within-block correlation. Missing for independent samples."),
                limma_version = column("character", "Version of limma that produced the model.")))),
        parameters = list(correlation = cor_param, model_id = str_param("Operational identifier of the retained native fitted model.", "limma_fit")),
        together = TRUE),
    operation("make_contrasts", "Construct named linear contrasts",
        "Use limma makeContrasts to express one or more named linear combinations of design coefficients.",
        intent = c("limma", "make contrasts", "linear hypotheses"),
        inputs = list(design = design_in),
        outputs = list(contrast_matrix = obs_table("limma_contrasts_v1", "contrast_entry",
            "Numeric contrast weights in contrast-major order with the originating design digest.",
            cols("contrast", "coefficient", "value", "design_digest"))),
        parameters = list(expressions = record_array(list(contrast = text, expression = text),
            "Supply expressions = list(list(contrast = 'B_vs_A', expression = 'B-A'), list(contrast = 'C_vs_A', expression = 'C-A')). Each record requires contrast and expression. Use design coefficient identifiers, +, -, parentheses and multiplication or division by finite constants.", max_items = 64L)),
        required = "expressions"),
    derived_op("contrast_fit", "Apply a contrast matrix to a linear fit",
        "Retain the unmoderated contrasted MArrayLM for alternative moderation methods.",
        fit_type, contrast = TRUE),
    moderation("ebayes"), moderation("treat"), report("ebayes"), report("treat"),
    table_op, calls_op,
    eval_op("evaluate_ebayes", FALSE),
    eval_op("evaluate_treat", TRUE)
)
generate_pack(spec, check = "--check" %in% commandArgs(TRUE))
