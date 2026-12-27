library(scwbSDK)
fails <- function(expr, pattern) {
    err <- tryCatch({force(expr); NULL}, error = identity)
    if (!inherits(err,"error") || !grepl(pattern,conditionMessage(err),fixed=TRUE))
        stop("Expected ",pattern, " got ", if(is.null(err)) "success" else conditionMessage(err))
}
root <- tempfile()
dir.create(root)
writeLines(c("Package: scwbExample","Version: 1.0.0"),file.path(root,"DESCRIPTION"))
reader <- matrix_input("counts", "RNA", "Nonnegative counts.", "gene")
summary_port <- obs_table("quality", "cell", "Quality per cell.",
    list(depth = column("double","Read count.")))
ports <- list(summary=summary_port,details=summary_port,diagnostics=summary_port)
op <- function(outputs=ports, requires=list(), parameters=list(), inputs=list(matrix=reader),
               run=".measure", fields=list()) {
    operation("example","Measure quality","Compute counts per cell.",run,
        c("qc","counts"),inputs,outputs,parameters,requires=requires,fields=fields)
}
spec <- pack(op(requires=list(summary="details",details="diagnostics")),
    dependencies=list(dependency("scworkbench",">=0.1.14","wb_partition_axis")))
p <- generate_pack(spec,root)
m <- p$manifest$operations[[1]]
stopifnot(identical(m$promotion_closure$summary,as.list(names(ports))),
          identical(m$promotion_closure$diagnostics,list("diagnostics")),
          identical(m$inputs[[1]]$matrix_contract$feature_types,list("gene")),
          identical(m$params_schema$properties$chunk_size$default,2000),
          identical(m$qualified_name,"scwbexample::example"),
          identical(generate_pack(spec,root,check=TRUE),p))
paired <- pack(op(requires=list(summary="details",details="summary")))
q <- compile_pack(paired,root)$manifest$operations[[1]]
stopifnot(identical(q$promotion_closure$details,list("summary","details")))
v <- cell_vector_input("categorical","Groups","Sample labels")
one <- pack(op(inputs=list(group=v),outputs=list(summary=summary_port)))
stopifnot(grepl('"properties": {}',compile_pack(one,root)$json,fixed=TRUE))
file <- file.path(root,"R","register-generated.R")
cat("# edit\n",file=file,append=TRUE)
fails(generate_pack(spec,root,check=TRUE),"register-generated.R")
stopifnot(utils::tail(readLines(file),1)=="# edit")
generate_pack(spec,root)
stopifnot(identical(generate_pack(spec,root,check=TRUE),p))
fails(pack(op(),op()),"Duplicate operation")
fails(op(run="bad()"),"Runner")
fails(parameter("integer","Count",1.3),"incompatible")
fails(parameter("number","Amount",0,constraints=list(exclusiveMinimum=0)), "violates")
fails(compile_pack(pack(op(parameters=list(chunk_size=parameter("integer","Count",1)))),root),"redefine")
fails(generate_pack(pack(op(requires=list(summary="typo"))),root),"Unknown required")
fails(compile_pack(pack(op(fields=list(public_interface=list()))),root),"redefine")
fails(compile_pack(pack(op(inputs=list(matrix=reader, other=matrix_input("counts","Genes",
    "RNA values",chunk=100)))),root),"Conflicting generated")
broken <- pack(op(outputs=list(bad=feature_table("genes","missing","Gene identity.",
    list(feature_id=column("character","Feature name."))))))
stopifnot(inherits(try(generate_pack(broken,root),silent=TRUE),"try-error"))
stopifnot(identical(generate_pack(spec,root,check=TRUE),p))
stopifnot(is.null(m$params_schema$properties$chunk_size$maximum))
choice <- parameter("string","A label",default="alpha",constraints=list(enum="alpha"))
stopifnot(identical(choice$schema$enum,list("alpha")))
fails(parameter("integer","Count",constraints=list(default="bad")), "Declare type")
fails(matrix_input("counts","Genes","Counts",chunk_max=1), "violates")
file <- file.path(root,"inst","scworkbench","operation-pack.json")
writeLines("{}",file)
fails(generate_pack(spec,root,check=TRUE),"operation-pack.json")
stopifnot(identical(readLines(file),"{}"))
generate_pack(spec,root)
stopifnot(identical(generate_pack(spec,root,check=TRUE),p))
unlink(root,recursive=TRUE)
