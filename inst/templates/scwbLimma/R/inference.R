# A returned TRUE denotes a scalar subexpression, FALSE a linear one.
.linear_expression <- function(node, coefficients) {
    if (is.numeric(node) && length(node) == 1L && is.finite(node)) return(TRUE)
    if (is.symbol(node) && as.character(node) %in% coefficients) return(FALSE)
    if (!is.call(node) || !is.symbol(node[[1L]]) || !is.null(names(as.list(node)))) {
        .fail("Invalid contrast expression. Use named coefficients and ordinary linear arithmetic.")
    }
    operator <- as.character(node[[1L]])
    operands <- as.list(node)[-1L]
    n <- length(operands)
    if ((operator %in% c("+", "-") && n %in% c(1L, 2L)) || (operator == "(" && n == 1L)) {
        scalars <- vapply(operands, .linear_expression, logical(1), coefficients = coefficients)
        if (all(scalars) || !any(scalars)) return(all(scalars))
        .fail("Contrast expressions cannot add a numerical offset to a coefficient.")
    }
    if (operator %in% c("*", "/") && n == 2L) {
        left <- .linear_expression(operands[[1L]], coefficients)
        right <- .linear_expression(operands[[2L]], coefficients)
        if ((operator == "*" && (left || right)) || (operator == "/" && right)) return(left && right)
    }
    .fail("Invalid contrast expression. Use named coefficients and ordinary linear arithmetic.")
}

.run_make_contrasts <- function(readers, writers, params, context) {
    design <- .design(readers$design)
    entries <- .records(params$expressions, contrast = "", expression = "")
    if (!.identifiers(entries$contrast) || anyDuplicated(entries$contrast)) {
        .fail("Give every contrast a unique, nonempty identifier.")
    }
    for (expression in entries$expression) {
        if (nchar(expression, type = "bytes") > 2048L) .fail("Contrast expression exceeds 2048 bytes.")
        tree <- tryCatch(parse(text = expression, keep.source = FALSE), error = function(e) NULL)
        if (length(tree) != 1L || .linear_expression(tree[[1L]], colnames(design))) {
            .fail("Supply one linear expression involving design coefficients per contrast.")
        }
    }
    contrasts <- limma::makeContrasts(contrasts = entries$expression, levels = colnames(design))
    if (any(!is.finite(contrasts)) || any(colSums(abs(contrasts)) == 0)) {
        .fail("Each contrast must have finite weights and at least one nonzero weight.")
    }
    rows <- data.frame(contrast = rep(entries$contrast, each = nrow(contrasts)),
        coefficient = rep(rownames(contrasts), ncol(contrasts)), value = as.vector(contrasts),
        design_digest = .design_digest(design))
    .emit_table(writers, "contrast_matrix", rows, "limma_contrasts_v1", "contrast_entry")
}

.read_fit <- function(reader) {
    payload <- reader()
    saved <- readRDS(payload$runtime_private_path(payload$primary_path))
    version <- as.character(utils::packageVersion("limma"))
    if (!is.list(saved) || !identical(saved$format, 1L) || !identical(saved$limma_version, version) ||
            !inherits(saved$fit, "MArrayLM")) {
        .fail("This model requires the same limma version and a compatible scwbLimma payload.")
    }
    fit <- saved$fit
    if (!identical(rownames(fit$coefficients), payload$fitted_features) ||
            !identical(rownames(fit$design), payload$fitted_cells) ||
            !identical(saved$design_digest, .design_digest(fit$design))) {
        .fail("The fit does not match the authenticated fitted axes and design.")
    }
    saved
}

.contrast <- function(saved, readers) {
    fit <- saved$fit
    if (!is.null(fit$contrasts)) .fail("Apply contrasts to the original lm_fit model.")
    rows <- .table(readers$contrasts)
    if (!identical(unique(rows$design_digest), saved$design_digest)) {
        .fail("Contrasts require the same design as the fitted model.")
    }
    contrasts <- .entries_matrix(rows, "coefficient", "contrast", colnames(fit$coefficients))
    if (any(colSums(abs(contrasts)) == 0)) .fail("Each contrast needs a nonzero coefficient.")
    limma::contrasts.fit(fit, contrasts)
}

.moderate <- function(fit, params, thresholded) {
    if (thresholded) limma::treat(fit, lfc = params$lfc, trend = params$trend, robust = params$robust)
    else limma::eBayes(fit, trend = params$trend, robust = params$robust, proportion = params$proportion)
}

.transform_fit <- function(readers, writers, params, method) {
    saved <- .read_fit(readers$fitted_model)
    saved$fit <- if (method == "contrast") .contrast(saved, readers) else
        .moderate(saved$fit, params, method == "treat")
    ref <- scworkbench::wb_prim_model_ref(params$model_id, "", "limma")
    ref$meta <- list(limma_version = saved$limma_version, design_digest = saved$design_digest, method = method)
    scwbBioc::extract_model(saved, ref, writers, output = "model")
    co <- saved$fit$coefficients
    .emit_table(writers, "summary", data.frame(genes = nrow(co), coefficients = ncol(co)),
        "limma_transform_v1", "fit")
}

.run_contrast_fit <- function(readers,writers,params,context) .transform_fit(readers,writers,params,"contrast")
.run_moderate_ebayes <- function(readers,writers,params,context) .transform_fit(readers,writers,params,"ebayes")
.run_moderate_treat <- function(readers,writers,params,context) .transform_fit(readers,writers,params,"treat")
.run_report_ebayes <- function(readers,writers,params,context) .report(.read_fit(readers$fitted_model)$fit,writers,params,FALSE)
.run_report_treat <- function(readers,writers,params,context) .report(.read_fit(readers$fitted_model)$fit,writers,params,TRUE)

.evaluate <- function(readers, writers, params, context, thresholded) {
    saved <- .read_fit(readers$fitted_model)
    fit <- if (!is.null(context$inputs$contrasts)) .contrast(saved, readers) else saved$fit
    .report(.moderate(fit, params, thresholded), writers, params, thresholded)
}

.report <- function(fit, writers, params, thresholded) {
    calls <- limma::decideTests(fit, method = params$decision_method,
        adjust.method = params$adjust_method, p.value = params$call_p, lfc = 0)
    top_n <- if (params$top_n == 0L) Inf else params$top_n
    ranked <- lapply(seq_len(ncol(fit$coefficients)), function(j) {
        tab <- limma::topTable(fit, coef = j, number = top_n, adjust.method = params$adjust_method,
            sort.by = params$sort_by, p.value = params$top_p, lfc = params$top_lfc)
        rows <- data.frame(contrast = rep(colnames(fit$coefficients)[[j]], nrow(tab)),
            feature_id = rownames(tab), rank = seq_len(nrow(tab)), log_fc = as.double(tab$logFC),
            average_expression = as.double(tab$AveExpr), statistic = as.double(tab$t),
            p_value = as.double(tab$P.Value), adjusted_p = as.double(tab$adj.P.Val))
        if (!thresholded) rows$log_odds <- as.double(tab$B)
        rows
    })
    decisions <- data.frame(contrast = rep(colnames(calls), each = nrow(calls)),
        feature_id = rep(rownames(calls), ncol(calls)), decision = as.integer(calls))
    .emit_table(writers, "ranked", do.call(rbind, ranked),
        if (thresholded) "limma_treat_rank_v1" else "limma_ebayes_rank_v1", "feature_contrast")
    .emit_table(writers, "decisions", decisions, "limma_decisions_v1", "feature_contrast")
}

.run_evaluate_ebayes <- function(readers, writers, params, context) .evaluate(readers, writers, params, context, FALSE)
.run_evaluate_treat <- function(readers, writers, params, context) .evaluate(readers, writers, params, context, TRUE)

.run_top_table <- function(readers,writers,params,context) {
    fit <- .read_fit(readers$fitted_model)$fit
    cn <- colnames(fit$coefficients)
    coef <- unlist(params$coef, use.names=FALSE)
    if (is.null(coef)) {
        selected <- if (is.null(fit$treat.lfc)) which(cn != "(Intercept)") else length(cn)
    } else {
        if (params$by_index && any(!grepl("^[1-9][0-9]*$", coef))) .fail("Use positive integer indices.")
        selected <- if (params$by_index) as.integer(coef) else match(coef,cn)
    }
    if (!length(selected) || anyNA(selected) || any(selected < 1L | selected > length(cn)))
        .fail("Choose fitted coefficients from ",paste(cn,collapse=", "),".")
    if (!is.null(fit$treat.lfc) && (length(selected)>1L || params$sort_by == "B"))
        .fail("For a treat fit, select one coefficient and use sort.by = 'P'.")
    tab <- limma::topTable(fit,coef=selected,number=if (params$number == -1L) Inf else params$number,
        adjust.method=params$adjust_method,sort.by=params$sort_by,p.value=params$p_value,lfc=params$lfc)
    joint <- length(selected)>1L
    n <- nrow(tab)
    rows <- lapply(selected,function(i) data.frame(
        contrast=rep(cn[i],n),feature_id=rownames(tab),rank=seq_len(n),
        log_fc=as.double(fit$coefficients[rownames(tab),i]),average_expression=as.double(tab$AveExpr),
        statistic=as.double(if(joint) tab$F else tab$t),test=rep(if(joint) "F" else "t",n),
        p_value=as.double(tab$P.Value),adjusted_p=as.double(tab$adj.P.Val),
        log_odds=if(joint || is.null(tab$B)) rep(NA_real_,n) else as.double(tab$B)))
    .emit_table(writers,"ranked",do.call(rbind,rows),"limma_top_table_v1","feature_contrast")
}

.run_decide_tests <- function(readers,writers,params,context) {
    fit <- .read_fit(readers$fitted_model)$fit
    if (!is.null(fit$treat.lfc) && !params$method %in% c("separate","global"))
        .fail("Choose separate or global decisions for a treat fit.")
    calls <- limma::decideTests(fit,method=params$method,adjust.method=params$adjust_method,
                                p.value=params$p_value,lfc=params$lfc)
    rows <- data.frame(contrast=rep(colnames(calls),each=nrow(calls)),
        feature_id=rep(rownames(calls),ncol(calls)),decision=as.integer(calls))
    .emit_table(writers,"decisions",rows,"limma_decisions_v1","feature_contrast")
}
