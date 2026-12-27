library(scwbSDK)
reject <- function(expr, text) {
    err <- tryCatch({force(expr); NULL}, error = identity)
    stopifnot(inherits(err, "error"), grepl(text, conditionMessage(err), fixed = TRUE))
}
root <- tempfile()
dir.create(root)
writeLines(c("Package: scwbExample","Version: 1.0.0"),file.path(root,"DESCRIPTION"))
limits <- list(maximum_selected_cells=1000000L, maximum_combined_id_bytes=67108864L,
               maximum_id_bytes=1024L, maximum_family_keys=64L)
fit <- model_output("Fitted trajectory.", "slingshot", "slingshot", "model.rds",
    source="embedding", siblings="times", companions="summary", files=8L,
    bytes=1073741824L, axis_limits=limits)
space <- input("space", "Space", "Embedding.", list(participation="selected", required=TRUE))
times <- output("cell_vector_family", "Times.", list(value_kind="continuous", vector_role="pseudotime"))
tab <- obs_table("summary","generic","Summary.",list(n=column("integer","Count.")))
build <- function(inputs=list(embedding=space), outputs=list(fit=fit, times=times, summary=tab),
                  together=FALSE, parameters=list()) {
    op <- operation("example","Estimate","Estimate a trajectory.",".run",c("time","model"),
                    inputs, outputs, parameters, together=together)
    compile_pack(pack(op, plot_notes=list(example=list(title="Time"))), root)
}
x <- build()
m <- x$manifest$operations[[1]]
axis <- m$outputs[[1]]$derived_fitted_axis_policy
stopifnot(identical(axis$model_output,"fit"), length(axis$required_siblings)==1L,
          identical(axis$required_siblings[[1]]$name,"times"),
          identical(m$promotion_closure$times,list("fit","times","summary")),
          grepl("plot_notes",x$registration))
read <- model_input("Fit","Select the fit.",c(slingshot="slingshot"),"reader",8L,1073741824L)
p <- build(list(saved=read),list(a=tab,b=tab,c=tab),list(c("b","a"),"c"),
           list(features=schema_parameter(list(type="array",items=list(type="string")),
               "string_vec","Selected features.")))$manifest$operations[[1]]
stopifnot(identical(p$self_linked_contained_model_reads[[1]]$input,"saved"),
          identical(p$promotion_closure$a,list("b","a")),identical(p$promotion_closure$c,list("c")))
reject(build(list(other=space)), "source space")
reject(build(outputs=list(fit=fit,times=times)), "Unknown model sibling")
reject(build(outputs=list(fit=fit,times=tab,summary=tab)), "Expected fitted")
reject(build(together=NULL),"cannot be omitted")
reject(build(together=list("fit",c("summary","times"))),"Invalid output groups")
reject(build(outputs=list(a=tab,b=tab),together=list("a",c("a","b"))),"Invalid output groups")
reject(model_input("Fit","Model.",c("slingshot"),"reader",8L,1L),"unique names")
both <- model_input("Fit","Select a moderated fit.",c(limma="a",limma="b"),"reader",8L,1024L)
stopifnot(identical(vapply(both$read$allowed_models,function(x)x$model_type,""),c("a","b")))
reject(model_input("Fit","Duplicate.",c(limma="a",limma="a"),"reader",8L,1024L),"unique names")
