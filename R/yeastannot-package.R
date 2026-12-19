#' @keywords internal
"_PACKAGE"

## Required, not decorative. 18 of the files here use data.table's `:=` inside
## package functions, and without this flag data.table treats the call as coming
## from an unaware package and errors. devtools::load_all() hides the problem
## because of how it sources; an installed build does not.
.datatable.aware <- TRUE

## The magrittr pipe is used in 30-odd files across this package. It is imported
## here rather than per-file so the dependency is declared in one place.
#' @importFrom magrittr %>%
NULL
