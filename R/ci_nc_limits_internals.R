# Each row is a confidence limit. The observed test statistic is not a
# point estimate of the noncentrality parameter.
.nc_limits_result <- function(out, conf_level, alpha_lower, alpha_upper,
                              distribution, statistic, df) {
  attr(out, "noncentral_reference") <- list(
    distribution = distribution,
    statistic = statistic, df = df
  )
  notes <- character()
  if (distribution != "t" && alpha_lower > 0 && isTRUE(out[["value"]][[
    1L
  ]] == 0)) {
    notes <- "The lower noncentrality limit is at the parameter boundary, zero."
  }
  if (is.na(out[["value"]][[2L]])) {
    notes <- c(notes, "The upper noncentrality limit is undefined.")
  }
  tails <- c(lower = unname(alpha_lower), upper = unname(alpha_upper))
  if (is.null(conf_level)) {
    conf_level <- 1 - sum(tails)
    if (conf_level == 1 && any(tails > 0)) {
      conf_level <- NA_real_
      notes <- c(notes, sprintf(
        paste0(
          "Nominal confidence level is 1 minus the lower tail area %s ",
          "and upper tail area %s."
        ),
        format(tails[[1L]], digits = 17L, trim = TRUE),
        format(tails[[2L]], digits = 17L, trim = TRUE)
      ))
    }
  }
  if (length(notes)) attr(out, "analysis_notes") <- notes
  .as_dmar_tbl(out,
    conf_level = conf_level, tail_areas = tails,
    subclass = "dmar_nc_limits"
  )
}

#' @rdname dmar_tidiers
#' @importFrom generics tidy
#' @exportS3Method generics::tidy
tidy.dmar_nc_limits <- function(x, ...) {
  .dmar_unused_dots(...)
  x <- .dmar_verified_result(x)
  out <- as.data.frame(x)
  for (nm in c(
    "noncentral_reference", "analysis_notes", "conf_level",
    "tail_areas"
  )) {
    attr(out, nm) <- attr(x, nm, exact = TRUE)
  }
  .dmar_record_tidy(out, x)
}

#' @rdname dmar_tidiers
#' @importFrom generics glance
#' @exportS3Method generics::glance
glance.dmar_nc_limits <- function(x, ...) {
  .dmar_unused_dots(...)
  x <- .dmar_verified_result(x)
  out <- data.frame(
    ci_lower = x[["value"]][match("ci_lower", x[["term"]])],
    ci_upper = x[["value"]][match("ci_upper", x[["term"]])],
    conf_level = x[["conf_level"]][[1L]],
    alpha_lower = x[["alpha_lower"]][[1L]],
    alpha_upper = x[["alpha_upper"]][[1L]]
  )
  for (nm in c(
    "noncentral_reference", "analysis_notes", "conf_level",
    "tail_areas"
  )) {
    attr(out, nm) <- attr(x, nm, exact = TRUE)
  }
  .dmar_record_tidy(out, x)
}

#' @rdname dmar_tbl
#' @export
format.dmar_nc_limits <- function(x, digits = getOption("dmar.digits", 3L),
                                  digits_p = 4L, digits_fixed = 3L, ...) {
  out <- NextMethod()
  for (nm in intersect(c("prob_less", "prob_greater"), names(out))) {
    p <- x[[nm]]
    small <- is.finite(p) & p > 0 & round(p, digits) == 0
    near_one <- is.finite(p) & p < 1 & round(p, digits) == 1
    out[[nm]][small] <- format(p[small],
      digits = 4L, scientific = TRUE,
      trim = TRUE
    )
    out[[nm]][near_one] <- .format_conf_prop(p[near_one])
  }
  out
}
