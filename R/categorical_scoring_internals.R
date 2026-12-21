# A category key maps the observed ordered codes to the values assigned
# by the score. The mapping is fixed across deletion, resampling and MI.
.omega_c_scoring <- function(data, keys, weights) {
  if (is.null(keys) && is.null(weights)) return(NULL)
  items <- names(data)
  if (!is.null(keys) && (!is.list(keys) || is.null(names(keys)) ||
                           anyNA(names(keys)) || anyDuplicated(names(keys)) ||
                           !all(names(keys) %in% items))) {
    .dmar_refuse_argument(
      "'keys' must be a list named by the corresponding items.",
      arg = "keys"
    )
  }
  if (is.null(weights)) weights <- stats::setNames(rep(1, length(items)), items)
  if (!is.numeric(weights) || !all(is.finite(weights)) ||
        length(weights) != length(items) || !any(weights != 0) ||
        (!is.null(names(weights)) && (anyDuplicated(names(weights)) ||
                                        !setequal(names(weights), items)))) {
    .dmar_refuse_argument(
      "Supply a finite weight for each item and at least one nonzero weight.",
      arg = "weights"
    )
  }
  if (!is.null(names(weights))) weights <- weights[items]
  names(weights) <- items
  scores <- lapply(items, function(item) {
    codes <- as.character(sort(unique(data[[item]][!is.na(data[[item]])])))
    key <- keys[[item]]
    if (is.null(key)) return(stats::setNames(seq_along(codes) - 1L, codes))
    if (!is.numeric(key) || is.null(names(key)) || anyNA(names(key)) ||
          anyDuplicated(names(key)) || !all(codes %in% names(key)) ||
          !all(is.finite(key))) {
      .dmar_refuse_argument(
        sprintf(
          base::paste0(
            "The key for %s must give a finite score named by each observed ",
            "category code."
          ), item
        ),
        arg = "keys"
      )
    }
    key[codes]
  })
  names(scores) <- items
  varying <- vapply(scores, function(k) length(unique(k)) > 1L, logical(1))
  active <- varying & weights != 0
  if (!any(active)) {
    .dmar_refuse_argument("The score is constant under these keys and weights.",
      arg = c("keys", "weights")
    )
  }
  list(keys = scores, weights = weights)
}

.omega_c_scored_parts <- function(parts, rho_den, data, scoring = NULL) {
  increments <- if (!is.null(scoring)) {
    lapply(names(scoring$keys), function(item) {
      values <- data[[item]]
      observed <- sort(unique(as.numeric(as.character(values[!is.na(values)]))))
      diff(unname(scoring$keys[[item]][as.character(observed)]))
    })
  }
  .gy_omega_from_components(parts$thresh, parts$rho_num, rho_den,
    weights = scoring$weights, increments = increments
  )
}
