library(scwbSDK)
root <- tempfile()
dir.create(root)
writeLines(c("Package: scwbDemo", "Version: 1.0.0"),file.path(root,"DESCRIPTION"))
port <- space_output("rna","Corrected space.", "d","PC")
build <- function(d = parameter("integer","Dimensions.", 4L),
                  src = matrix_input("counts","RNA","Raw.",reader="blocks"),
                  id = parameter("string","Space identifier.","corrected"),
                  out = list(corrected = port), fields=list()) {
    spec <- pack(operation("embed","Compute space","Return coordinates.",
        intent="embedding",inputs=list(rna=src),outputs=out,
        parameters=list(d=d,space_id_out=id), fields=fields),
        dependencies=list(dependency("scworkbench",">=0.1.14","wb_partition_axis")))
    compile_pack(spec,root)$manifest$operations[[1]]
}
m <- build()
stopifnot(m$params_schema$properties$d$minimum == 2,
    m$parameter_axes[[1]]$maximum$typed_slice_read == "blocks",
    m$dimension_policies[[1]]$output == "corrected",
    grepl("cell_id",m$public_interface$outputs[[1]]$description))
bad <- function(expr, msg) {
    e <- tryCatch(expr, error=identity)
    stopifnot(inherits(e,"error"),grepl(msg,conditionMessage(e),fixed=TRUE))
}
bad(build(parameter("integer","Components.",1L)), "two components")
bad(build(parameter("number","Components.",3)), "integer dimension")
bad(build(src=cell_vector_input("categorical","Batch","Groups.")), "ordered_cells")
bad(build(id=parameter("integer","ID.",3L)), "string space ID")
bad(build(out=list(a=port,b=space_output("rna","Other.","d","Y"))), "Conflicting space")
bad(build(fields=list(parameter_axes=list())), "redefine")
bad(space_output("rna","Coordinates.","d","PC",cell_offset=1L),"offsets")
