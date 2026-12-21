#' Item-Level Equivalence and Minimal Effects for Bifactor Loadings
#'
#' Compares a domain loading or its ratio to the item's general loading
#' with a user-specified symmetric interval. Uses the two-sided confidence
#' interval convention of Wang et al. (2024).
#' The example requires the suggested package \pkg{lavaan}.
#'
#' @param fit A proper, identified, single-group continuous normal-theory ML
#'   orthogonal bifactor model. All factor variances must be fixed at one,
#'   all item loadings freely estimated, and each item must load on the
#'   general factor and exactly one domain factor.
#' @param general Name of the general factor.
#' @param bound A single positive minimum noteworthy magnitude on the scale
#'   specified by \code{mode}. No default is provided.
#' @param mode \code{"loading"} (Mode I) uses the domain loading in item
#'   units per factor SD. \code{"ratio"} (Mode II) uses the signed ratio
#'   of the domain loading to the general loading for the same item.
#' @param conf_level Confidence level for each two-sided Wald interval,
#'   default 0.95.
#' @details The method labels an item noteworthy if its entire interval
#'   lies outside the symmetric equivalence bounds, and equivalent if its
#'   entire interval lies inside them. Other items are undetermined. Using
#'   a 95% interval at both boundaries follows the paper's convention.
#'   Intervals are itemwise. No omnibus decision about the presence of
#'   an entire domain follows from this procedure. If all population domain
#'   loadings are zero, the specific factor is unidentified and these Wald
#'   approximations do not have the regular null distribution. In a
#'   15-item simulation at N = 300 and 1000 with an entirely absent
#'   domain, only 57--58 of 100 fits were usable and conditional 95%
#'   item coverage was .78--.82. Use this as a sensitivity analysis.
#'
#'   The Mode II SE uses both loading variances and their covariance. If
#'   the general loading's interval includes zero, that ratio receives no
#'   Wald conclusion. The signs follow the orientation of the supplied fit.
#' @return A table containing the domain, item, estimate, SE, confidence
#'   limits, bound, decision, and the paper's M-size and E-size.
#'   M-size is undefined when the interval includes zero.
#' @references Wang, S., Marcoulides, K. M., Tang, J., & Yuan, K.-H. (2024).
#'   Minimal-effect testing, equivalence testing, and the conventional null
#'   hypothesis testing for the analysis of bi-factor models.
#'   \emph{Structural Equation Modeling, 31}, 802--816.
#'   \doi{10.1080/10705511.2024.2347592}
#' @seealso \code{\link{fa_bifactor}}, \code{\link{bifactor_indices}}
#' @examples
#' data <- holzinger_swineford
#' items <- c(9L, 10L, 12L, 14L, 15L, 17L, 18L, 20L, 21L)
#' scores <- data[data$school == "Grant-White", items]
#' names(scores) <- paste0("v", 1:9)
#' model <- "g =~ v1+v2+v3+v4+v5+v6+v7+v8+v9
#'           d1 =~ v1+v2+v3
#'           d2 =~ v4+v5+v6
#'           d3 =~ v7+v8+v9"
#' fit <- lavaan::cfa(model, data = scores, orthogonal = TRUE, std.lv = TRUE)
#' equivalence_bifactor_domain(fit, "g", bound = 0.2)
#' @export
equivalence_bifactor_domain <- function(fit, general, bound,
                                        mode = c("loading", "ratio"),
                                        conf_level = 0.95) {
  opt <- .sem_fit_check(fit)
  .sem_scalar(bound, "bound", 0, strict = TRUE)
  .sem_probability(conf_level, "conf_level")
  if (!missing(mode)) .dmar_check_method(mode, "mode")
  mode <- match.arg(mode)
  lv <- lavaan::lavNames(fit, "lv")
  if (!is.character(general) || length(general) != 1L || is.na(general) ||
        !general %in% lv) {
    .dmar_refuse_argument("Specify the name of the general factor.",
                          arg = "general")
  }
  pt <- lavaan::parTable(fit)
  load <- pt[pt$op == "=~", ]
  unit <- pt[pt$op == "~~" & pt$lhs %in% lv & pt$rhs %in% lv, ]
  ortho <- unit$free == 0L & abs(unit$est - (unit$lhs == unit$rhs)) < 1e-8
  g <- load[load$lhs == general, ]
  d <- load[load$lhs != general, ]
  observed <- lavaan::lavNames(fit, "ov")
  residual <- pt$op == "~~" & pt$lhs != pt$rhs &
    pt$lhs %in% observed & pt$rhs %in% observed
  dependent <- residual & (pt$free > 0L | abs(pt$est) > 1e-8)
  if (lavaan::lavInspect(fit, "ngroups") != 1L || opt$estimator != "ML" ||
        opt$se != "standard" || !opt$missing %in% c("listwise", "default") ||
        isTRUE(opt[[".sampling.weights"]]) ||
        length(lavaan::lavNames(fit, "ov.ord")) || any(dependent) ||
        any(pt$op %in% c("~", "==", ">", "<")) ||
        any(load$free <= 0L) || length(lv) < 3L || !all(ortho) ||
        anyDuplicated(g$rhs) || anyDuplicated(d$rhs) ||
        !setequal(g$rhs, d$rhs) ||
        !setequal(g$rhs, lavaan::lavNames(fit, "ov"))) {
    .dmar_refuse(c(
      "Use a continuous orthogonal ML bifactor with unit factor variances, ",
      "independent residuals, free loadings and one domain per item."
    ), "unsupported_model")
  }
  df <- lavaan::lavInspect(fit, "delta")
  if (qr(df)$rank < ncol(df)) {
    .dmar_refuse("A locally unidentified bifactor cannot support Wald tests.",
                 "computation_failed")
  }
  g <- g[match(d$rhs, g$rhs), ]
  V <- lavaan::lavInspect(fit, "vcov")
  variance <- diag(V)
  z <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)
  estimate <- d$est
  se <- sqrt(variance[d$free])
  regular <- is.finite(se) & se > 0
  status <- rep("regular", nrow(d))
  if (mode == "ratio") {
    regular <- regular & abs(g$est) > z*sqrt(variance[g$free])
    estimate <- d$est/g$est
    cov_load <- V[cbind(d$free, g$free)]
    var_ratio <- (variance[d$free] + estimate^2*variance[g$free] -
                    2*estimate*cov_load)/g$est^2
    se <- sqrt(pmax(0, var_ratio))
    status[!regular] <- "general_loading_uncertain"
  }
  regular <- regular & is.finite(estimate) & is.finite(se) & se > 0
  status[!regular & status == "regular"] <- "unavailable_standard_error"
  estimate[!is.finite(estimate)] <- NA_real_
  se[!regular] <- NA_real_
  lo <- estimate - z*se
  hi <- estimate + z*se
  inside <- regular & lo > -bound & hi < bound
  outside <- regular & (hi < -bound | lo > bound)
  decision <- rep("undetermined", nrow(d))
  decision[inside] <- "equivalent"
  decision[outside] <- "noteworthy"
  m_size <- ifelse(lo*hi > 0, pmin(abs(lo), abs(hi)), NA_real_)
  out <- data.frame(domain = d$lhs, item = d$rhs, mode = mode,
                    estimate = unname(estimate), se = unname(se),
                    ci_lower = unname(lo), ci_upper = unname(hi), bound = bound,
                    decision = decision, m_size = unname(m_size),
                    e_size = unname(pmax(abs(lo), abs(hi))), status = status)
  .as_dmar_tbl(out, conf_level = conf_level)
}
