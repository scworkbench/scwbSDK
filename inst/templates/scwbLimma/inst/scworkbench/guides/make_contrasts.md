# Define multiple contrasts

> Tip: For two comparisons use expressions = list(list(contrast = "B_vs_A", expression = "B-A"), list(contrast = "C_vs_A", expression = "C-A")).

Given a make_design result with coefficients A, B and C, choose either call.
Both comparisons use A as the reference. Each inner list supplies a label
and a string using the exact coefficient names.

```r
op <- wb$ops$scwblimma
cm <- op$make_contrasts(design = design$design, expressions = list(
  list(contrast = "B_vs_A", expression = "B-A"),
  list(contrast = "C_vs_A", expression = "C-A")
))
```

The familiar limma spelling takes unquoted expressions.

```r
cm <- op$makeContrasts(B_vs_A = B-A, C_vs_A = C-A, levels = design)
```

For paired samples, use the same donor vector and estimated correlation in the
final voom calculation and fit. The donor belongs in the blocking argument.
These contrasts still use the treatment coefficients. See the installed
paired example in `system.file("examples", "paired.R", package = "scwbLimma")`.
