library(scworkbench)
source(system.file("examples", "workflow_helpers.R", package = "scwbLimma", mustWork = TRUE), local = TRUE)

example_workflow <- function() {
    wb_operation_pack_load("scwbLimma")
    path <- tempfile("limma-example-")
    f <- make_fixture(path)
    d <- driver(f$bundle)
    bundle_open <- TRUE
    stage_open <- TRUE
    on.exit({
        if (stage_open) wb_session_discard(d$session())
        if (bundle_open) wb_close_bundle(f$bundle)
        unlink(path, recursive = TRUE)
    })
    workflow <- fit_workflow(f, d)
    fit <- reference(workflow$fit, "model")
    contrasts <- d$run("make_contrasts", design = reference(workflow$design, "design"),
        expressions = list(
            list(contrast = "B_vs_A", expression = "B-A"),
            list(contrast = "C_vs_A", expression = "C-A"),
            list(contrast = "mean_BC_vs_A", expression = "(B+C)/2-A")))
    contrast_ref <- reference(contrasts, "contrast_matrix")
    moderated <- d$run("evaluate_ebayes", fit = fit, contrasts = contrast_ref, top_n = 5L)
    thresholded <- d$run("evaluate_treat", fit = fit, contrasts = contrast_ref, lfc = 0.5, top_n = 5L)
    stopifnot(nrow(table_result(moderated, "ranked")) == 15L,
        nrow(table_result(thresholded, "decisions")) == nrow(f$counts) * 3L)
    split <- split_workflow(d, fit, contrast_ref)
    model <- reference(split$moderated, "model")
    top <- d$run("top_table", fit=model, number=5L, coef="B_vs_A")
    calls <- d$run("decide_tests", object=model)
    stopifnot(nrow(table_result(top,"ranked")) == 5L, nrow(table_result(calls,"decisions")) == 288L)
    ids <- keep_fit(f$bundle, d, workflow, split$moderated)
    wb_session_discard(d$session())
    stage_open <- FALSE
    wb_close_bundle(f$bundle)
    bundle_open <- FALSE

    # Start clean and resolve the retained model and design by artifact ID.
    replayed <- replay_process(path, ids)
    print(do.call(rbind, replayed$ranked))
    cat("One retained fit supplied three contrast evaluations in a fresh R process.\n")
    invisible(replayed)
}
example_workflow()
