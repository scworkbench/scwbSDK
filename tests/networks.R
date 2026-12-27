library(scwbSDK)
reject <- function(expr, expected) {
    err <- tryCatch({force(expr); NULL}, error = identity)
    stopifnot(inherits(err, "error"), grepl(expected, conditionMessage(err), fixed = TRUE))
}
root <- tempfile()
dir.create(root)
writeLines(c("Package: scwbExample", "Version: 1.0.0"), file.path(root, "DESCRIPTION"))
group <- graph_input("Network", "An undirected graph.", "ordinary_undirected_auto_v1")
g <- graph_output("Graph.", list(max_nodes = "1000"))
stopifnot(group$spec$binding_policy == "forbidden", g$spec$resource_budgets$max_nodes == "1000")
t <- table_input("Scores", "Scores per node.", "node_scores", c(id = "character"),
                 optional = TRUE)
stopifnot(!t$spec$required, identical(t$spec$table_contract$columns, list(id="character")))
reject(table_input("Scores", "Scores.", "node_scores", c(id="character"),
    column_parameters = "variables"), "Choose fixed columns")
t <- table_input("Scores", "Scores per node.", column_parameters = "variables")
summary <- obs_table("summary", "generic", "Summary per node.",
    list(stat = column("double", "Estimated statistic.", when = "Weighted only")))
params <- list(variables = string_vector("Variables.", min_items = 1L, min_length = 1L),
    extra = string_vector("Extra columns.", character()),
    mode = parameter("string", "Mode.", "all", constraints = list(enum = c("all", "some"))))
make <- function(required = "variables", pars = params)
    compile_pack(pack(operation("measure", "Measure", "Summarize node scores.",
        ".measure", c("summary","measure"), list(scores = t),
        list(scores = summary, details = summary), pars, required = required,
        together = TRUE)), root)$manifest$operations[[1]]
m <- make()
stopifnot(identical(m$promotion_closure$details, list("scores", "details")),
          identical(m$params_schema$required, list("variables")),
          identical(m$params_schema$properties$extra$default, list()),
          m$params_schema$properties$variables$items$minLength == 1L,
          m$public_interface$parameters[[3]]$type == "choice",
          identical(make(character())$params_schema$required, list()))
reject(make("absent"), "Invalid required")
reject(make(NULL, params[-1]), "Undeclared table")
reject(string_vector("Names.", "", min_length = 1), "Invalid string vector")
reject(string_vector("Names.", min_items = -1), "nonnegative integer")
