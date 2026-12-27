# Effective library sizes

> Tip: Pass a normalization result directly with lib.size = norm to keep its ancestry.

Both voom variants accept a normalization collection or its library_sizes reference. The canonical input library_sizes takes the shared effective_library_sizes_v1 observation table. Counts and identifiers must match the normalization selection. Reordering is allowed. Recalculate normalization after changing the selected genes or samples.

Omitting library sizes uses the selected column totals. A named external numeric vector supplies literal values only. It cannot link a previous normalization run to this result. Avoid copying values from a retained table. Inspect expression$ancestry() on the saved expression reference to check the dependency.
