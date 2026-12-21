# A saturated-correlates raw-data likelihood. Auxiliary variables are
# measured continuous variables outside the factor indicators.
.efa_aux_items <- function(data, items, aux, ordered, missing, estimator) {
  if (is.null(aux)) return(items)
  if (is.null(data) || !missing %in% c("fiml", "ml") ||
        !estimator %in% c("ML", "MLR") || !is.null(ordered)) {
    .dmar_refuse_argument(
      base::c(
        "Auxiliary variables require raw continuous items and ",
        "full-information ML or MLR."
      ),
      arg = "aux"
    )
  }
  columns <- colnames(data)
  if (!is.character(aux) || !length(aux) || anyNA(aux) || anyDuplicated(aux) ||
        !all(aux %in% columns) || any(aux %in% items)) {
    .dmar_refuse_argument(
      "'aux' must name distinct auxiliary columns outside the analysis items.",
      arg = "aux"
    )
  }
  if (is.null(items)) items <- setdiff(columns, aux)
  bad <- .fa_items_check(items, columns)
  if (!is.null(bad)) {
    .fa_items_refuse(
      base::paste0(
        "Name at least three distinct analysis items in addition to the ",
        "auxiliary variables."
      ),
      bad$reason, bad$items
    )
  }
  items
}

.efa_aux_syntax <- function(items, aux, nfactors) {
  if (!all(make.names(c(items, aux)) == c(items, aux)) ||
        any(paste0("f", seq_len(nfactors)) %in% c(items, aux))) {
    .dmar_refuse_argument(
      base::c(
        "Auxiliary-variable EFA requires syntactic variable names distinct ",
        "from its factor names."
      ),
      arg = c("items", "aux")
    )
  }
  measurement <- sprintf(
    'efa("efa")*f%d =~ %s', seq_len(nfactors),
    paste(items, collapse = " + ")
  )
  nuisance <- vapply(seq_along(aux), function(i) {
    targets <- c(aux[seq.int(i, length(aux))], items)
    paste(aux[i], "~~", paste(targets, collapse = " + "))
  }, character(1))
  list(
    measurement = measurement,
    full = c(measurement, nuisance, paste(aux, "~ 1"))
  )
}
