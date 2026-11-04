#' @keywords internal
"_PACKAGE"

## REQUIRED, not decorative. 18 of the 43 files here use data.table's `:=` inside
## package functions, and without this flag data.table treats the call as coming
## from an unaware package and errors. devtools::load_all() hides the problem
## because of how it sources; an installed build does not. It was carried in
## 2025_jan/R/utils.R:2, a file that is otherwise screen-side and did not move.
.datatable.aware <- TRUE

## The magrittr pipe is used in 30-odd files across this package. It is imported
## here rather than per-file so the dependency is declared in one place.
#' @importFrom magrittr %>%
NULL
