# Assumes an open wb with scwbEdgeR and scwbLimma, counts, treatment and donor.
core <- wb$ops$core
edge <- wb$ops$scwbedger
lm <- wb$ops$scwblimma
group <- core$metadata_cell_vector(source_column="treatment", vector_name="trial_treatment")$keep()
block <- core$metadata_cell_vector(source_column="donor", vector_name="trial_donor")$keep()
mask <- edge$filter_by_expr(counts="counts", group=group$vector)$keep()
mask_data <- mask$filter$data()
filtered <- edge$materialize_filtered_counts(
    counts="counts", filter=mask$filter, features=mask_data$feature_id[mask_data$keep],
    output_matrix_id="filtered_counts")$keep()
norm <- edge$calc_norm_factors(counts=filtered$filtered_counts, method="TMM")$keep()
design <- lm$make_design(group=group$vector, group_order=c("Control","A","B"))$keep()
initial_voom <- lm$voom_quality(counts=filtered$filtered_counts, design=design$design,
    library_sizes=norm$library_sizes, expression_id="initial_voom_expression",
    weights_id="initial_voom_precision")$keep()
corr <- lm$duplicate_correlation(expression=initial_voom$expression,
    design=design$design, weights=initial_voom$precision, block=block$vector)$keep()
voom <- lm$voom_quality(counts=filtered$filtered_counts, design=design$design,
    library_sizes=norm$library_sizes, block=block$vector, correlation_estimate=corr$estimate,
    expression_id="paired_voom_expression", weights_id="paired_voom_precision")$keep()
fit <- lm$lm_fit(expression=voom$expression, weights=voom$precision,
    design=design$design, block=block$vector, correlation_estimate=corr$estimate)$keep()
contrasts <- lm$make_contrasts(design=design$design,
expressions=list(list(contrast="A_vs_Control", expression="A-Control"),
                 list(contrast="B_vs_Control", expression="B-Control")))$keep()
