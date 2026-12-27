# scwbLimma

scwbLimma runs limma differential expression on gene-by-sample matrices in
scworkbench. A sample is a bundle cell ID. For replicated experiments, use each
independent sample or pseudobulk profile as an observation and supply the
experimental design. The pack does not aggregate counts or infer replication.

## Install and run

Install scworkbench 0.1.15 or newer, scwbBioc 0.1.2 or newer, limma 3.64.3 or
newer, digest 0.6.0 or newer, and statmod 1.5.0 or newer. The shipped example and
tests also use Matrix and BPCells for fixture storage. Install this package with
`R CMD INSTALL scwbLimma`. Activate with `wb_operation_pack_load("scwbLimma")`
or `scwbClient::scwb_open(path, packs = "scwbLimma")`. Use the
`scwblimma` namespace for operations.

```sh
Rscript --vanilla -e 'source(system.file("examples", "workflow.R", package = "scwbLimma", mustWork = TRUE))'
```

The example creates a temporary paired-donor bundle, uses the built-in metadata
vector operation for group and subject labels, fits once, and tests both
ordinary and thresholded hypotheses in the working session. It retains the
model and its required summary alongside the reusable design, closes the bundle,
and runs three different contrasts in a fresh R process. It displays the top
five features per contrast. The example uses simulated counts and a small set
of features. Choose filtering, design and multiple-testing scope for your study.

## Familiar limma calls

Use scwbClient 0.2.14 or newer. The example assumes an RNA counts matrix named `rna` with independent samples on the cell axis and a categorical group column containing A, B and C.

```r
wb <- scwbClient::scwb_open("analysis.bundle", packs = "scwbLimma")
op <- wb$ops$scwblimma
groups <- wb$ops$core$metadata_cell_vector(source_column = "group",
    vector_name = "groups", value_type = "categorical")
design <- op$make_design(group = groups$vector)
v <- op$voom("rna", design)
fit <- op$lmFit(v, design)
cm <- op$makeContrasts(B_vs_A = B - A, C_vs_A = C - A, levels = design)
branch <- op$contrasts.fit(fit, cm)
posterior <- op$eBayes(branch)
top <- op$topTable(posterior, coef = "B_vs_A", number = 20)
calls <- op$decideTests(posterior, method = "global")
top$ranked$data()
calls$decisions$data()
wb$keep(.all = TRUE)
wb$close()
```

The functions return workbench output collections. Pass the entire voom result to use its paired precision weights. Passing `v$expression` alone selects an unweighted fit. Supply a typed design explicitly. Matrix IDs default to unique generated names. Pass `expression_id` and `weights_id` to choose them. Prefer a saved normalization reference for `lib.size`. Name external numeric values by sample ID.

For blocked data with a subject reference `subject`, first use `q <- op$voomWithQualityWeights("rna", design)`, then `rho <- op$duplicateCorrelation(q, design, block = subject)`. Pass `block = subject, correlation = rho` to both the final voom call and lmFit. To test a minimum effect, use `tr <- op$treat(branch, fc = 1.2)` and `op$topTable(tr, coef = 1, sort.by = "P")`.

Use named arguments after the main inputs. Consult `args(op$topTable)` for the supported signature. Use `wb$guide("topTable")` for the canonical contract. Client names map to the following stable operation IDs.

| Client call | Recorded operation |
|---|---|
| voom | voom |
| voomWithQualityWeights | voom_quality |
| duplicateCorrelation | duplicate_correlation |
| lmFit | lm_fit |
| makeContrasts | make_contrasts |
| contrasts.fit | contrast_fit |
| eBayes | moderate_ebayes |
| treat | moderate_treat |
| topTable | top_table |
| decideTests | decide_tests |

A joint F test returns long rows per gene and coefficient, sharing rank, statistic and P values. A single-coefficient test reports moderated t statistics. Set `number = Inf` for all genes. The underlying integer parameter uses -1 for this request. Decisions cover all fitted genes regardless of ranking. This interface supports a subset of upstream options and uses typed tables with stable field names.

## Workflow and supported arguments

| Operation | Inputs and options | Result |
| --- | --- | --- |
| `make_design` | Choose one input. For a categorical group vector, build no-intercept indicators with optional `group_order`. For `entries`, provide list records named `sample_id`, `coefficient` and `value` for every cell of a numeric design, including zeros. Coefficients follow first occurrence for explicit entries. | A keyed sample-by-coefficient design. |
| `voom` | Gene counts, design, optional blocking as below. Use `library_sizes` for normalization references. External `lib_sizes` are optional records with `sample_id` and `size`. Omission uses the selected count column sums. `normalize_method` is `none`, `scale`, `quantile` or `cyclicloess`. `span` defaults to 0.5. `adaptive_span` defaults to false. | Voom log2 CPM and paired observation precision weights. |
| `voom_quality` | The voom arguments and limma sample quality options. `quality_method` is `genebygene` (default) or `reml`. `max_iter` defaults to 50. REML `tolerance` defaults to `1e-5`. | Voom matrices and a per-sample quality weight table. The precision matrix already includes sample quality. |
| `duplicate_correlation` | Finite log-scale expression, optional precision weights, design and required block labels. `trim` defaults to 0.15 and controls trimming on the Fisher z scale. At least two residual degrees of freedom are required. | One row with the consensus correlation, number of finite feature estimates, design and block identities. |
| `lm_fit` | Finite log-scale expression, optional precision weights, full-rank design and optional blocking. Uses limma's least-squares fitting including generalized least squares with blocks. `model_id` defaults to `limma_fit`. | Native unmoderated MArrayLM, sealed source matrix axes and required fit summary. |
| `make_contrasts` | A design and up to 64 records with `contrast` and `expression`. Every contrast name must be unique. Contrast expressions accept design coefficient names, unary and binary plus/minus, parentheses, multiplication by a scalar, and division by a scalar. Each expression is limited to 2048 bytes. | Named numeric contrast columns with the exact source design's digest. |
| `contrast_fit` | Unmoderated original fit and required contrast table. | Reusable contrasted fit and dimension summary. |
| `moderate_ebayes`, `moderate_treat` | Original or contrasted fit. Supply `lfc` for treat. | Moderated model and dimension summary. |
| `report_ebayes`, `report_treat` | Matching moderated model and reporting options. | Rankings and directional calls without another fit or moderation. |
| `evaluate_ebayes` | A staged or retained fit, plus optional matching contrasts. Uses `contrasts.fit`, `eBayes`, single-contrast `topTable` and `decideTests`. `proportion` defaults to 0.01 for the B statistic. | Ranked results with log odds and a full directional decision table. |
| `evaluate_treat` | A fit, optional matching contrasts and required `lfc` giving the minimum absolute true log2 fold change. Uses `contrasts.fit`, `treat`, single-contrast `topTable` and `decideTests`. | Ranked results and a full directional decision table. |

Design coefficient names must be ordinary syntactic R identifiers. Use explicit
numeric design entries for intercepts, covariates, interactions, or group labels
that need remapping. The design must have full column rank and positive
residual degrees of freedom. Design and block references are matched by sample
ID. The design must cover exactly the selected samples. Reordered inputs are
matched by ID. Choose the cohort explicitly before fitting when using a
subset, and regenerate the design for that cohort.

Voom requires finite nonnegative integer counts, at least two selected genes
and a positive selected count total per sample. Use library sizes from the
intended experiment when restricting the feature set and preserving the
original normalization denominator. Filter low-expression genes upstream and pass their ordered IDs in
`features` if selecting them at dispatch. Omit `features` to admit all genes.
Voom publication needs a counts layer with feature type `gene`. The two
matrices inherit the selected ordered axes. Provide distinct output IDs for the log2 CPM and precision weight matrices.
Their overwrite settings can be supplied separately. Retaining either voom matrix brings its
companion and, for quality voom, the quality table. Ordinary limma expression
is a numeric matrix input. Choose values on the intended log scale. Precision
weights must be finite, strictly positive, and stored as a gene-domain matrix
with measurement `limma_precision_weights`. Pass the `precision` output explicitly as `weights` when fitting the matching
voom expression and design. Core verifies the expression and precision output roles and requires one shared producer run. Unpaired external weights are unsupported.

Block labels come from a categorical cell vector. Supply at least two
independent blocks and at least one repeated block. For `voom`,
`voom_quality` and `lm_fit`, provide the block vector and either
`correlation_estimate` or a numeric `correlation`. Its range must make
compound-symmetric covariance positive definite for the largest selected
block. Reused correlation estimates must match the sample-keyed design and
block labels. The expression values can change between the preliminary
estimate and the final weighted fit. This supports the two-pass voom workflow.

For both inference operations, `trend` and `robust` default to false.
Omitting contrasts or supplying NULL evaluates the supplied fit coefficients. Active session aliases cannot substitute a contrast table.
Pass an explicit reference to the `contrast_matrix` output when applying contrasts. `top_n` defaults to
10 per contrast and zero requests all passing features.
`top_p` and `top_lfc` default to 1 and 0 and filter the ranked table only.
`top_lfc` filters an estimated effect, while treat's `lfc` changes the null
hypothesis. `sort_by` accepts `P`, `logFC`, `AveExpr`, `t` and `none`.
Ordinary eBayes also offers and defaults to `B`. Treat defaults to `P`.
The adjusted P values in the ranked table are calculated within a contrast
over all fitted features. Adjustment choices are `BH` (default), `BY`,
`holm`, `bonferroni` and `none`. Directional decisions cover all
features and contrasts using `call_p` (default 0.05). `decision_method`
accepts `separate` (default) or `global`, with `hierarchical` and
`nestedF` also available for eBayes. A call of zero means that the procedure
did not make a directional rejection. Reported `log_fc` is a log2 fold
change when both the expression scale and fitted contrast warrant that
interpretation.

## Reuse a fit through scwbClient

Here `fit` and `contrasts` are the output collections of lm_fit and make_contrasts. Give each saved branch its own model ID.

```r
op <- wb$ops$scwblimma
branch <- op$contrast_fit(fit = fit$model, contrasts = contrasts$contrast_matrix)
posterior <- op$moderate_ebayes(fit = branch$model)
saved <- wb$keep(posterior$model)
key <- saved$key
ranked <- op$report_ebayes(model = wb$get(key), top_n = 7L, call_p = 0.02)
```

Save the original fit too if you intend to change the contrasts later. The installed example demonstrates saving and reopening both fits across R processes.

## Retaining results

With the engine API, use the session returned by each run. Call
`wb_session_promote_current(bundle, session, outputs = ...)` with explicit
run-qualified selectors for the fit and design. Get their artifact IDs from
the promotion receipt. Use `wb_ref_artifact(fit_id, "model")` and
`wb_ref_artifact(design_id, "design")` in a new session. Activate scwbLimma
before execution. The retained model descriptor and linked fit summary can be
inspected without activating the pack. Fit consumers verify the payload's
format, exact limma version, design digest, and authenticated sample and
feature axes before use. Model files are stored by core. Use the public
artifact reader and operation references in place of manually deserializing
files. For a durable session use the terminal handle returned by promotion.
The worked example and numeric tests use in-memory sessions.

## Scope and limits

- Selected matrices can be backed by sparse storage. Chunked reads bound each
  request and all selected observations are realized in memory for limma.
  The contained fit payload budget is 256 MiB.
- Raw standalone DGEList, EList, SummarizedExperiment and MArrayLM objects are
  outside the operation interface. Import matrices and metadata upstream.
  Provide externally normalized library sizes where applicable. Fits and
  contrasts produced by the pack can be reused by its documented consumers.
- The pack does not expose prior voom weights, quality variance designs or
  quality strata, microarray duplicates, robust regression, missing-value or
  zero-weight fits, plotting, confidence intervals, arbitrary gene annotations,
  gene-set testing or secondary sorting. Limma defaults are used for
  arguments absent from the declared interface.
- Use `evaluate_ebayes` or `evaluate_treat` for one-off reports. Retain the intermediate models for repeated analysis. Each transformed model carries its original fitted axes and an immediate parent identity. A new contrast matrix requires the original fit.
- Limma's own `contrasts.fit` approximation applies to nonorthogonal designs
  with observation-level weights. The package uses the native limma result.
  Plan the design accordingly if an exact fit for a particular coefficient
  parameterization is needed.

## Author checks

Regenerate and check the declarations with `Rscript tools/contracts.R` and
`Rscript tools/contracts.R --check` from the package root. The contract test
runs the numerical comparison, negative inputs and fresh-process retention.
For the local trial run `./run bash verify.sh` from the workspace. Its reports
include the actual package qualification and R CMD check outputs.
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
# Effective library sizes

> Tip: Pass a normalization result directly with lib.size = norm to keep its ancestry.

Both voom variants accept a normalization collection or its library_sizes reference. The canonical input library_sizes takes the shared effective_library_sizes_v1 observation table. Counts and identifiers must match the normalization selection. Reordering is allowed. Recalculate normalization after changing the selected genes or samples.

Omitting library sizes uses the selected column totals. A named external numeric vector supplies literal values only. It cannot link a previous normalization run to this result. Avoid copying values from a retained table. Inspect expression$ancestry() on the saved expression reference to check the dependency.
