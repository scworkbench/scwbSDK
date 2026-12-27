# Fit, contrast and report

> Tip: Use $model for every fit, or pass whole results to the familiar limma calls. Keep the contrasted model to try different moderation methods.

For a bundle with independent samples, counts named RNA and a group column containing control and treatment, activate scwbEdgeR and scwbLimma.

```r
op <- wb$ops$scwblimma
groups <- wb$ops$core$metadata_cell_vector(source_column = "group",
    vector_name = "condition", value_type = "categorical")
design <- op$make_design(group = groups$vector)
norm <- wb$ops$scwbedger$calcNormFactors("RNA")
v <- op$voom("RNA", design, lib.size = norm)
fit <- op$lmFit(v, design)
cm <- op$makeContrasts(effect = treatment - control, levels = design)
branch <- op$contrasts.fit(fit, cm)
posterior <- op$eBayes(branch)
calls <- op$decideTests(posterior, p.value = 0.01)
wb$keep(contrast = branch$model, posterior = posterior$model, calls = calls$decisions)
```

Pass a complete voom result to preserve precision weights. For repeated donors, create a categorical donor vector, estimate correlation with duplicateCorrelation and supply the block and correlation to both the final voom and lmFit.

Changing the decision cutoff only needs another decideTests call on the moderated model. Testing a minimum absolute log2 fold change of one uses `op$treat(branch, lfc = 1)` on the unmoderated contrasted model.

Migration from scwbLimma 0.2.0 changes the lm_fit output from $fit to $model. The input argument fit keeps its name.
