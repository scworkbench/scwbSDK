make_fixture <- function(path) {
    set.seed(544L)
    samples <- sprintf("sample%02d", 1:18)
    features <- sprintf("gene%03d", 1:96)
    group <- rep(c("A", "B", "C"), 6L)
    block <- rep(sprintf("subject%02d", 1:6), each = 3L)
    baseline <- rnorm(length(features), log(40), 0.65)
    subjects <- matrix(rnorm(length(features) * 6L, sd = 0.5), length(features))
    offsets <- matrix(rnorm(length(features) * length(samples), sd = 0.14), length(features))
    offsets[, 18L] <- rnorm(length(features), sd = 0.65)
    offsets[1:12, group == "B"] <- offsets[1:12, group == "B"] + 0.95
    offsets[13:24, group == "C"] <- offsets[13:24, group == "C"] - 0.8
    rates <- exp(baseline + subjects[, rep(1:6, each = 3L)] + offsets)
    counts <- matrix(rpois(length(rates), rates), length(features), dimnames = list(features, samples))
    design <- outer(group, c("A", "B", "C"), "==") * 1
    dimnames(design) <- list(samples, c("A", "B", "C"))
    bundle <- wb_init_bundle(path)
    wb_define_cells(bundle, samples, metadata = data.frame(cell_id = samples, group = group, block = block))
    wb_attach_matrix(bundle, "rna", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
    list(bundle = bundle, counts = counts, design = design, block = setNames(block, samples),
        samples = samples, features = features, path = path)
}

driver <- function(bundle, initial = wb_session_new()) {
    session <- initial
    run <- function(op, ..., core = FALSE) {
        id <- if (core) op else paste0("scwblimma::", op)
        result <- wb_session_run_op(session, bundle, id, inputs = list(...))
        session <<- result$session
        result$run
    }
    list(run = run, session = function() session)
}

reference <- function(run, name) wb_ref_run(run$run_id, name)
table_result <- function(run, name) wb_primitive_to_table(run$outputs[[name]], include_context = FALSE)
contrast_entry <- function(name, expression) list(contrast = name, expression = expression)

fit_workflow <- function(fixture, d) {
    run <- d$run
    groups <- reference(run("metadata_cell_vector", source_column = "group",
        value_type = "categorical", vector_name = "group", core = TRUE), "vector")
    blocks <- reference(run("metadata_cell_vector", source_column = "block",
        value_type = "categorical", vector_name = "block", core = TRUE), "vector")
    design <- run("make_design", group = groups, group_order = c("A", "B", "C"))
    design_ref <- reference(design, "design")
    plain <- run("voom", counts = "rna", design = design_ref, chunk_size = 5L,
        expression_id = "plain_logcpm", weights_id = "plain_weights")
    quality <- run("voom_quality", counts = "rna", design = design_ref, chunk_size = 7L,
        expression_id = "quality_logcpm", weights_id = "quality_weights")
    estimate <- run("duplicate_correlation", expression = reference(quality, "expression"),
        weights = reference(quality, "precision"), design = design_ref, block = blocks, trim = 0.1)
    estimate_ref <- reference(estimate, "estimate")
    blocked <- run("voom_quality", counts = "rna", design = design_ref, block = blocks,
        correlation_estimate = estimate_ref, chunk_size = 4L,
        expression_id = "blocked_logcpm", weights_id = "blocked_weights")
    fit <- run("lm_fit", expression = reference(blocked, "expression"),
        weights = reference(blocked, "precision"), design = design_ref, block = blocks,
        correlation_estimate = estimate_ref, model_id = "blocked_fit", chunk_size = 6L)
    list(plain = plain, quality = quality, estimate = estimate, blocked = blocked, fit = fit,
         design = design, groups = groups, blocks = blocks)
}

three_contrasts <- list(contrast_entry("B_vs_A", "B-A"), contrast_entry("C_vs_A", "C-A"),
    contrast_entry("mean_BC_vs_A", "(B+C)/2-A"))

split_workflow <- function(d, fit, contrast, trend=FALSE, robust=FALSE) {
    contrasted <- d$run("contrast_fit", fit=fit, contrasts=contrast)
    ref <- reference(contrasted, "model")
    moderated <- d$run("moderate_ebayes", fit=ref, trend=trend, robust=robust)
    thresholded <- d$run("moderate_treat", fit=ref, lfc=0.55)
    bayes <- d$run("report_ebayes", model=reference(moderated,"model"), top_n=0L, decision_method="global")
    treat <- d$run("report_treat", model=reference(thresholded,"model"), top_n=13L, adjust_method="holm", call_p=0.1)
    list(moderated=moderated, thresholded=thresholded, bayes=bayes, treat=treat)
}

keep_fit <- function(bundle, d, x, moderated) {
    receipt <- wb_session_promote_current(bundle, d$session(),
        outputs = list(reference(x$fit, "model"), reference(x$design, "design"), reference(moderated,"model")))
    ids <- function(output, run = x$fit) {
        rows <- receipt$promoted[receipt$promoted$output == output & receipt$promoted$run_id == run$run_id, , drop = FALSE]
        stopifnot(nrow(rows) == 1L, !is.na(rows$artifact_id), nzchar(rows$artifact_id))
        rows$artifact_id
    }
    list(model = ids("model", moderated), fit = ids("model"), design = ids("design", x$design), summary = ids("summary"), receipt = receipt)
}

replay <- function(path, ids, output_path) {
    bundle <- wb_open_bundle(path)
    on.exit(wb_close_bundle(bundle))
    desc <- wb_art_load(bundle, ids$fit, expected_kind = "model_ref")
    wb_operation_pack_load("scwbLimma")
    d <- driver(bundle)
    on.exit(wb_session_discard(d$session()), add = TRUE, after = FALSE)
    child <- wb_art_load(bundle,ids$model,expected_kind="model_ref")
    a <- child$model_source_linkage
    b <- desc$model_source_linkage
    for (field in c("source_matrix_id","source_matrix_content_identity","source_matrix_descriptor_identity",
                    "fitted_cell_ids","fitted_cell_order_identity","feature_order_identity"))
        stopifnot(!is.null(a[[field]]),identical(a[[field]],b[[field]]))
    stopifnot(identical(a$parent_model$model_id,"contrast_fit"),
              identical(a$parent_model$transform,"scwblimma::moderate_ebayes"))
    re <- d$run("report_ebayes",model=wb_ref_artifact(ids$model,"model"),top_n=7L,call_p=0.02)
    stopifnot(length(wb_session_dag(d$session())$run_order)==1L)
    ranked <- decisions <- vector("list", length(three_contrasts))
    for (i in seq_along(three_contrasts)) {
        contrast <- d$run("make_contrasts", design = wb_ref_artifact(ids$design, "design"),
            expressions = list(three_contrasts[[i]]))
        result <- d$run("evaluate_ebayes", fit = wb_ref_artifact(ids$fit, "model"),
            contrasts = reference(contrast, "contrast_matrix"), top_n = 5L)
        ranked[[i]] <- table_result(result, "ranked")
        decisions[[i]] <- table_result(result, "decisions")
    }
    dag <- wb_session_dag(d$session())
    runs <- dag$nodes[dag$nodes$node_type == "run", , drop = FALSE]
    operations <- runs$op_name[match(dag$run_order, runs$run_id)]
    expected_operations <- c("scwblimma::report_ebayes",rep(c("scwblimma::make_contrasts", "scwblimma::evaluate_ebayes"), 3L))
    if (!identical(sort(operations), sort(expected_operations))) {
        stop("Unexpected replay operations: ", paste(operations, collapse = ", "))
    }
    stopifnot(all(vapply(ranked, nrow, integer(1L)) == 5L),
        identical(vapply(ranked, function(x) unique(x$contrast), character(1)),
            vapply(three_contrasts, function(x) x$contrast, character(1))))
    saveRDS(list(reranked=table_result(re,"ranked"),recalls=table_result(re,"decisions"),ranked = ranked, decisions = decisions, model = desc, operations = operations,
        process = Sys.getpid()), output_path)
    invisible(NULL)
}

replay_process <- function(path, ids) {
    helper <- system.file("examples", "replay_fit.R", package = "scwbLimma", mustWork = TRUE)
    ids_path <- tempfile(fileext = ".rds")
    out_path <- tempfile(fileext = ".rds")
    on.exit(unlink(c(ids_path, out_path)))
    saveRDS(ids[c("fit", "design","model")], ids_path)
    statuses <- system2(file.path(R.home("bin"), "Rscript"),
        c("--vanilla", shQuote(helper), shQuote(path), shQuote(ids_path), shQuote(out_path)),
        stdout = TRUE, stderr = TRUE)
    if (!is.null(attr(statuses, "status")) || !file.exists(out_path)) {
        stop(paste(c("Fresh-process replay failed", statuses), collapse = "\n"), call. = FALSE)
    }
    result <- readRDS(out_path)
    stopifnot(result$process != Sys.getpid())
    result
}
