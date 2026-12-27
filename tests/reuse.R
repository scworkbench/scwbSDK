library(scwbSDK)
reject <- function(expr, expected) {
    err <- tryCatch({force(expr); NULL}, error = identity)
    stopifnot(inherits(err, "error"), grepl(expected, conditionMessage(err), fixed = TRUE))
}
id <- column("character", "Identifier.")
score <- column("double", "Raw score.", when = "Present for weighted inputs.")
cols <- column_set(id = id, score = score)
stopifnot(identical(cols("score", "id"), list(score = score, id = id)),
    identical(cols(c("id","score")), list(id = id, score = score)),
    identical(cols("id", score = id), list(id = id, score = id)),
    identical(cols("score")$score, score))
reject(cols("missing"), "Unknown shared column")
reject(cols("id", id = id), "Duplicate output column")
reject(column_set(id = id, id = score), "unique names")
reject(cols(score = "double"), "Use column")
reject(parameter("string", "Name", "", constraints=list(minLength=1L)), "minLength")
reject(parameter("string", "Name", "AA", constraints=list(maxLength=1L)), "maxLength")
reject(parameter("string", "Name", NULL, TRUE, list(enum="a")), "outside enum")
p <- parameter("string", "Name", NULL, TRUE, list(enum=list("a", NULL)))
stopifnot("default" %in% names(p$schema), is.null(p$schema$default))
reject(string_vector("Names", c("a","a"), unique=TRUE), "Duplicate")
v <- string_vector("IDs", NULL, nullable=TRUE, unique=TRUE, scientific=list(role="feature_selection"))
stopifnot(identical(v$schema$type, list("array","null")), v$schema$uniqueItems,
   "default" %in% names(v$schema), v$doc$scientific$role=="feature_selection")
ref <- cell_vector_input("continuous", "Time", "Pseudotime family.",
    c("pseudotime","path_scores"), family=TRUE, selection=TRUE, required=FALSE)
stopifnot(ref$spec$kind=="cell_vector_family", !ref$spec$required,
    identical(ref$spec$vector_selection$additional_roles,list("path_scores")))
reject(cell_vector_input(c("a","b"),"X","X",selection=TRUE), "one value kind")
stopifnot(identical(ancestry_reads("signal"), list(list(name="signal_ancestry",
    kind="artifact_ancestry", input="signal"))),
    identical(retained_fields("summary","n"),list(list(name="n",source="output_meta",
    output="summary",field="n"))))
root <- tempfile()
dir.create(root)
writeLines(c("Package: scwbExample","Version: 1.0.0"),file.path(root,"DESCRIPTION"))
tab <- obs_table("summary","generic","Summary.",cols("id","score"))
op <- operation("example","Measure","Measure scores.",intent="measure",
    inputs=list(x=cell_vector_input("continuous","Score","Scores.")),
    outputs=list(z=tab,a=tab),together=TRUE)
a <- compile_pack(pack(op),root)$manifest$operations[[1]]
b <- compile_pack(pack(op,retention_order="lexical"),root)$manifest$operations[[1]]
stopifnot(a$runner==".run_example",identical(a$promotion_closure$a,list("z","a")),
    identical(b$promotion_closure$a,list("a","z")),identical(a$outputs,b$outputs))
