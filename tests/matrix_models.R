library(scwbSDK)
failed <- function(x) inherits(try(x, silent=TRUE), "try-error")
rna <- matrix_input(NULL, "RNA", "Log expression.", features="genes")
stopifnot(identical(rna$spec$matrix_contract$layers,"any"),
          identical(rna$spec$feature_selection_parameter,"genes"),
          isTRUE(rna$params$genes$schema$uniqueItems))
w <- matrix_input("precision","Weights","Paired weights.",required=FALSE,
    paired=list(input="rna", output="weights", peer_output="log"))
stopifnot(identical(w$spec$required,FALSE),identical(w$spec$paired_matrix$peer_output,"log"))
stopifnot(failed(matrix_input(NULL,"RNA","RNA.",features="chunk_size")),
          failed(matrix_input(NULL,"RNA","RNA.",paired=list(input="x"))))
id <- matrix_output("rna","counts","counts","Counts.",required_id=TRUE)
stopifnot(identical(id$params$output_matrix_id$schema$type,"string"),
          id$params$output_matrix_id$schema$minLength == 1L)
fixture <- system.file("templates/scwbLimma", package="scwbSDK",mustWork=TRUE)
root <- tempfile()
dir.create(root)
stopifnot(file.copy(fixture,root,recursive=TRUE))
local({
    old <- setwd(file.path(root,"scwbLimma"))
    on.exit(setwd(old))
    source("tools/contracts.R",local=TRUE)
    generate_pack(spec,check=TRUE)
    m <- compile_pack(spec)$manifest$operations
    op <- function(name) m[[match(name,vapply(m,function(x)x$name,""))]]
    stopifnot(setequal(unlist(op("voom")$params_schema$required),c("expression_id","weights_id")))
    policy <- function(name) op(name)$outputs[[1]]$matrix_trained_contained_model_closure_policy
    stopifnot(identical(policy("lm_fit")$source_matrix_input,"expression"),
              identical(policy("moderate_treat")$source_model_input,"fit"))
    broken <- spec
    idx <- match("moderate_treat",vapply(broken$operations,function(x)x$name,""))
    broken$operations[[idx]]$outputs$model$spec$matrix_trained_contained_model_closure_policy$source_matrix_input <- "rna"
    stopifnot(failed(compile_pack(broken)))
})
