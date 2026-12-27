args <- commandArgs(TRUE)
if (length(args)) {
    .libPaths(c(args[[1L]], .libPaths()))
    # Preserve the qualification subprocess' private package library across Rscript.
    Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
}
library(scworkbench)
wb_operation_pack_load("scwbLimma")
source(system.file("examples", "workflow_helpers.R", package = "scwbLimma", mustWork = TRUE))

tol <- 1e-10
agreement <- function(actual, expected) {
    stopifnot(length(actual) == length(expected), identical(dim(actual), dim(expected)),
        identical(is.na(actual), is.na(expected)))
    error <- max(c(0, abs(actual[!is.na(actual)] - expected[!is.na(expected)])))
    stopifnot(is.finite(error), error <= tol)
    error
}

read_matrix <- function(d, id, f) {
    as.matrix(wb_slice(d$session()$staging_bundle, id, features = f$features, cells = f$samples))
}

check_voom <- function(d, prefix, f, reference) {
    observed <- read_matrix(d, paste0(prefix, "_logcpm"), f)
    weights <- read_matrix(d, paste0(prefix, "_weights"), f)
    stopifnot(identical(dimnames(observed), dimnames(reference$E)),
        identical(dimnames(weights), dimnames(reference$E)))
    c(expression = agreement(unname(observed), unname(reference$E)),
        precision = agreement(unname(weights), unname(reference$weights)))
}

check_ranked <- function(ranked, decisions, fit, method, count, adjusted, q, thresholded) {
    calls <- limma::decideTests(fit, method = method, p.value = q, adjust.method = adjusted)
    stopifnot(identical(decisions$feature_id, rep(rownames(calls), ncol(calls))))
    if (!identical(decisions$contrast, rep(colnames(calls), each = nrow(calls)))) {
        stop("Decision contrast IDs differ with method ", method, ". Observed: ",
            paste(unique(decisions$contrast), collapse = ", "), ". Expected: ",
            paste(colnames(calls), collapse = ", "))
    }
    stopifnot(identical(decisions$decision, as.integer(calls)))
    errors <- lapply(colnames(fit$coefficients), function(name) {
        expected <- limma::topTable(fit, coef = name, number = count, adjust.method = adjusted,
            sort.by = if (thresholded) "P" else "B")
        observed <- ranked[ranked$contrast == name, , drop = FALSE]
        if (!identical(observed$feature_id, rownames(expected))) {
            stop("Ranked feature IDs differ for ", name, " (observed ", nrow(observed), ", expected ",
                nrow(expected), "). First observed: ", paste(head(observed$feature_id), collapse = ", "),
                ". First expected: ", paste(head(rownames(expected)), collapse = ", "))
        }
        stopifnot(identical(observed$rank, seq_len(nrow(expected))))
        errors <- c(logFC = agreement(observed$log_fc, expected$logFC),
            mean = agreement(observed$average_expression, expected$AveExpr),
            t = agreement(observed$statistic, expected$t), p = agreement(observed$p_value, expected$P.Value),
            adjusted_p = agreement(observed$adjusted_p, expected$adj.P.Val))
        if (!thresholded) errors <- c(errors, B = agreement(observed$log_odds, expected$B))
        else stopifnot(!("log_odds" %in% names(observed)))
        errors
    })
    max(unlist(errors))
}

direct_workflow <- function(f) {
    plain <- limma::voom(f$counts, f$design)
    quality <- limma::voomWithQualityWeights(f$counts, f$design)
    correlation <- limma::duplicateCorrelation(quality, f$design, block = f$block, trim = 0.1)
    stopifnot(correlation$consensus.correlation > 0.05, diff(range(quality$targets$sample.weights)) > 0.05)
    blocked <- limma::voomWithQualityWeights(f$counts, f$design, block = f$block,
        correlation = correlation$consensus.correlation)
    fit <- limma::lmFit(blocked, f$design, block = f$block,
        correlation = correlation$consensus.correlation)
    list(plain = plain, quality = quality, correlation = correlation, blocked = blocked, fit = fit)
}

numerical_agreement <- function() {
    f <- make_fixture(tempfile("limma-numerics-"))
    d <- driver(f$bundle)
    on.exit({
        wb_session_discard(d$session())
        wb_close_bundle(f$bundle)
        unlink(f$path, recursive = TRUE)
    })
    x <- fit_workflow(f, d)
    expected <- direct_workflow(f)
    errors <- c(check_voom(d, "plain", f, expected$plain),
        check_voom(d, "quality", f, expected$quality), check_voom(d, "blocked", f, expected$blocked))
    for (name in c("quality", "blocked")) {
        rows <- table_result(x[[name]], "quality")
        stopifnot(identical(rows$sample_id, f$samples))
        errors <- c(errors, agreement(rows$quality_weight, expected[[name]]$targets$sample.weights))
    }
    selected <- f
    selected$samples <- rev(f$samples)
    selected$features <- f$features[c(96:70, 1:55)]
    lib_size <- colSums(f$counts) * seq(0.9, 1.1, length.out = length(f$samples))
    entries <- lapply(f$samples, function(id) list(sample_id = id, size = unname(lib_size[[id]])))
    d$run("voom", counts = "rna", design = reference(x$design, "design"),
        cell_ids = selected$samples, features = selected$features,
        lib_sizes = entries, normalize_method = "quantile", span = 0.7,
        expression_id = "reordered_logcpm", weights_id = "reordered_weights", chunk_size = 3L)
    reordered <- limma::voom(f$counts[selected$features, selected$samples], f$design[selected$samples, ],
        lib.size = unname(lib_size[selected$samples]), normalize.method = "quantile", span = 0.7)
    errors <- c(errors, check_voom(d, "reordered", selected, reordered))
    estimate <- table_result(x$estimate, "estimate")
    errors <- c(errors, agreement(estimate$correlation, expected$correlation$consensus.correlation))
    stopifnot(estimate$valid_features == sum(is.finite(expected$correlation$atanh.correlations)),
        table_result(x$fit, "summary")$blocked, table_result(x$fit, "summary")$weighted)
    contrasts <- d$run("make_contrasts", design = reference(x$design, "design"), expressions = three_contrasts)
    fit <- reference(x$fit, "model")
    contrast <- reference(contrasts, "contrast_matrix")
    native <- limma::makeContrasts(B_vs_A = B-A, C_vs_A = C-A, mean_BC_vs_A = (B+C)/2-A, levels = f$design)
    contrast_rows <- table_result(contrasts, "contrast_matrix")
    stopifnot(identical(contrast_rows$coefficient, rep(rownames(native), ncol(native))),
        identical(contrast_rows$contrast, rep(colnames(native), each = nrow(native))))
    errors <- c(errors, agreement(contrast_rows$value, as.vector(native)))

    fit_native <- limma::contrasts.fit(expected$fit, native)
    moderated <- d$run("evaluate_ebayes", fit = fit, contrasts = contrast,
        top_n = 0L, trend = TRUE, robust = TRUE, decision_method = "global")
    bayes_native <- limma::eBayes(fit_native, trend = TRUE, robust = TRUE)
    errors <- c(errors, check_ranked(table_result(moderated, "ranked"), table_result(moderated, "decisions"),
        bayes_native, "global", Inf, "BH", 0.05, FALSE))

    thresholded <- d$run("evaluate_treat", fit = fit, contrasts = contrast,
        lfc = 0.55, top_n = 13L, adjust_method = "holm", call_p = 0.1)
    treat_native <- limma::treat(fit_native, lfc = 0.55)
    errors <- c(errors, check_ranked(table_result(thresholded, "ranked"), table_result(thresholded, "decisions"),
        treat_native, "separate", 13L, "holm", 0.1, TRUE))

    split <- split_workflow(d, fit, contrast, trend = TRUE, robust = TRUE)
    errors <- c(errors, check_ranked(table_result(split$bayes, "ranked"), table_result(split$bayes, "decisions"),
        bayes_native, "global", Inf, "BH", 0.05, FALSE),
        check_ranked(table_result(split$treat, "ranked"), table_result(split$treat, "decisions"),
        treat_native, "separate", 13L, "holm", 0.1, TRUE))
    for (threshold in c(FALSE,TRUE)) {
        model <- reference(if(threshold) split$thresholded else split$moderated, "model")
        fitted <- if(threshold) treat_native else bayes_native
        selection <- d$run("top_table",fit=model,coef="B_vs_A",number=9L,sort_by="P")
        calls <- d$run("decide_tests",object=model,method="global",p_value=0.1)
        observed <- table_result(selection,"ranked")
        expected_rows <- limma::topTable(fitted,coef="B_vs_A",number=9L,sort.by="P")
        expected_calls <- limma::decideTests(fitted,method="global",p.value=0.1)
        stopifnot(identical(observed$feature_id,rownames(expected_rows)),
            identical(table_result(calls,"decisions")$decision, as.integer(expected_calls)))
        errors <- c(errors,agreement(observed$log_fc,expected_rows$logFC),
            agreement(observed$statistic,expected_rows$t),agreement(observed$p_value,expected_rows$P.Value),
            agreement(observed$adjusted_p,expected_rows$adj.P.Val))
    }
    joint <- table_result(d$run("top_table",fit=reference(split$moderated,"model")),"ranked")
    direct <- limma::topTable(bayes_native)
    stopifnot(all(joint$test=="F"),identical(joint$feature_id,rep(rownames(direct),3L)))
    errors <- c(errors,agreement(joint$statistic,rep(direct$F,3L)),
                agreement(joint$adjusted_p,rep(direct$adj.P.Val,3L)))
    # Exercise an exact alias collision, including explicit NULL.
    alias_driver <- driver(f$bundle, wb_session_set_active(d$session(), "contrasts", contrast))
    for (null in c(FALSE, TRUE)) {
        z <- if (null) alias_driver$run("evaluate_ebayes", fit = fit, contrasts = NULL, top_n = 3L) else
            alias_driver$run("evaluate_ebayes", fit = fit, top_n = 3L)
        stopifnot(identical(unique(table_result(z,"ranked")$contrast), colnames(f$design)))
    }
    d <- alias_driver
    original <- d$run("evaluate_ebayes", fit = fit, top_n = 3L)
    errors <- c(errors, check_ranked(table_result(original, "ranked"), table_result(original, "decisions"),
        limma::eBayes(expected$fit), "separate", 3L, "BH", 0.05, FALSE))
    empty <- d$run("evaluate_treat", fit = fit, contrasts = contrast, lfc = 0.55, top_p = 0)
    stopifnot(nrow(table_result(empty, "ranked")) == 0L,
        identical(names(table_result(empty, "ranked")), setdiff(names(table_result(moderated, "ranked")), "log_odds")))
    cat(sprintf("limma %s, %d features, %d samples, %d blocks. Consensus %.9f. Maximum absolute error %.17g.\n",
        as.character(packageVersion("limma")), length(f$features), length(f$samples), length(unique(f$block)),
        estimate$correlation, max(errors)))
}

fresh_process_replay <- function() {
    f <- make_fixture(tempfile("limma-retention-"))
    d <- driver(f$bundle)
    bundle_open <- stage_open <- TRUE
    on.exit({
        if (stage_open) wb_session_discard(d$session())
        if (bundle_open) wb_close_bundle(f$bundle)
        unlink(f$path, recursive = TRUE)
    })
    x <- fit_workflow(f, d)
    ct <- d$run("make_contrasts", design = reference(x$design, "design"), expressions = three_contrasts)
    split <- split_workflow(d, reference(x$fit,"model"), reference(ct,"contrast_matrix"))
    ids <- keep_fit(f$bundle, d, x, split$moderated)
    stopifnot(is.character(ids$summary), length(ids$summary) == 1L)
    wb_session_discard(d$session())
    stage_open <- FALSE
    wb_close_bundle(f$bundle)
    bundle_open <- FALSE

    restored <- replay_process(f$path, ids)
    stopifnot(!any(grepl("lm_fit", restored$operations, fixed = TRUE)), length(restored$ranked) == 3L)
    fit <- direct_workflow(f)$fit
    native <- limma::makeContrasts(B_vs_A=B-A,C_vs_A=C-A,mean_BC_vs_A=(B+C)/2-A,levels=f$design)
    check_ranked(restored$reranked,restored$recalls,limma::eBayes(limma::contrasts.fit(fit,native)),
        "separate",7L,"BH",0.02,FALSE)
    cat("Reopened saved moderation and changed thresholds using report_ebayes alone.\n")
    errors <- vapply(seq_along(three_contrasts), function(i) {
        entry <- three_contrasts[[i]]
        contrast <- limma::makeContrasts(contrasts = entry$expression, levels = f$design)
        colnames(contrast) <- entry$contrast
        expected <- limma::eBayes(limma::contrasts.fit(fit, contrast))
        check_ranked(restored$ranked[[i]], restored$decisions[[i]], expected, "separate", 5L, "BH", 0.05, FALSE)
    }, numeric(1L))
    cat(sprintf("Fresh R process evaluated three distinct contrasts from one retained fit. Maximum absolute error %.17g.\n",
        max(errors)))
}

fail_closed <- function() {
    f <- make_fixture(tempfile("limma-negative-"))
    d <- driver(f$bundle)
    on.exit({
        wb_session_discard(d$session())
        wb_close_bundle(f$bundle)
        unlink(f$path, recursive = TRUE)
    })
    x <- fit_workflow(f, d)
    expect_failure <- function(expr, expected) {
        before <- wb_session_dag(d$session())$run_order
        error <- tryCatch(force(expr), error = identity)
        if (!inherits(error, "error") || !grepl(expected, conditionMessage(error), ignore.case = TRUE)) {
            stop("Expected ", expected, ", got ", if (inherits(error, "error")) conditionMessage(error) else "success")
        }
        stopifnot(identical(wb_session_dag(d$session())$run_order, before))
    }
    design <- reference(x$design, "design")
    fit <- reference(x$fit, "model")
    expect_failure(d$run("lm_fit", expression = reference(x$plain,"expression"),
        weights = reference(x$quality,"precision"), design = design), "same producer run")
    expect_failure(d$run("make_design", group = x$groups, group_order = c("A", "B", "other")), "group_order")
    expect_failure(d$run("make_design", entries = list(list(sample_id = "one", coefficient = "A", value = 1))),
        "degrees of freedom")
    expect_failure(d$run("voom", counts = reference(x$plain, "expression"), design = design,
        expression_id = "bad_x", weights_id = "bad_w"),
        "measurement|counts")
    expect_failure(d$run("voom", counts = "rna", design = design, cell_ids = f$samples[1:12],
        expression_id = "bad_x", weights_id = "bad_w"),
        "every selected sample_id")
    expect_failure(d$run("lm_fit", expression = reference(x$plain, "expression"),
        weights = reference(x$plain, "expression"), design = design), "measurement|precision")
    expect_failure(d$run("lm_fit", expression = reference(x$plain, "expression"),
        design = design, correlation = 0.1), "Blocking requires")
    expect_failure(d$run("lm_fit", expression = reference(x$plain, "expression"),
        design = design, block = x$blocks, correlation = -0.75), "positive definite")
    expect_failure(d$run("lm_fit", expression = reference(x$plain, "expression"), design = design,
        block = x$groups, correlation_estimate = reference(x$estimate, "estimate")), "design and block labels")
    for (bad in c("mean(A)", "A*B", "A+1", "A-A", "A/0")) {
        expect_failure(d$run("make_contrasts", design = design,
            expressions = list(contrast_entry("bad", bad))), "contrast")
    }
    changed <- f$design
    changed[1L, 1L] <- 2
    entries <- lapply(seq_len(length(changed)), function(i) list(
        sample_id = rep(f$samples, ncol(changed))[[i]],
        coefficient = rep(colnames(changed), each = nrow(changed))[[i]], value = as.vector(changed)[[i]]))
    changed_design <- d$run("make_design", entries = entries)
    changed_contrast <- d$run("make_contrasts", design = reference(changed_design, "design"),
        expressions = list(contrast_entry("bad_basis", "A-B")))
    expect_failure(d$run("evaluate_ebayes", fit = fit, contrasts = reference(changed_contrast, "contrast_matrix")),
        "same design")
    cat("Rejected incompatible scales, weights, sample coverage, blocks, contrast expressions and design identity.\n")
}

report <- wb_operation_pack_sdk_cases(list(numerical_agreement = numerical_agreement,
    fresh_process_replay = fresh_process_replay, fail_closed = fail_closed))
print(report$cases)
if (length(args) >= 2L) saveRDS(report, args[[2L]])
quit(status = if (isTRUE(report$qualified)) 0L else 1L)
