# Lin's concordance correlation coefficient.
#' Lin's Concordance Correlation Coefficient
#'
#' Computes Lin's (1989) concordance correlation coefficient (CCC) for
#' two measurements per independent individual, with an interval built on
#' Lin's \emph{z}-transformed standard error (Lin,
#' 1989; see also the note in Lin, 2000). The CCC measures agreement (not
#' merely correlation) between two methods of measurement: a CCC of 1
#' means perfect agreement (\eqn{y_i = x_i} for all \eqn{i}), while
#' Pearson's \eqn{r} would still be 1 for any straight-line relationship,
#' even one with non-unit slope.
#'
#' @param x,y Paired numeric vectors of equal length (e.g., the two
#'   measurement methods).
#' @param conf_level Nominal confidence level for the CI. Default \code{0.95}.
#'   A numeric level must be greater than 0 and less than 1.
#' @param method The confidence interval method. Currently the only
#'   option is \code{"lin"}, the Lin (1989) \emph{z}-transformed
#'   standard error.
#'
#' @return A \code{data.frame} with rows for the CCC point estimate,
#'   the lower and upper CI limits, and decomposition components
#'   (Pearson \eqn{r}, accuracy \eqn{C_b}, location-shift \eqn{u},
#'   scale-shift \eqn{v}).
#'
#' @template fitted_table_value
#' @details
#' \strong{Definition.} Lin (1989) defined the CCC as
#' \deqn{\rho_c \;=\;
#'   \frac{2 \rho\, \sigma_x \sigma_y}
#'        {\sigma_x^2 + \sigma_y^2 + (\mu_x - \mu_y)^2},}
#' where \eqn{\rho = \mathrm{Cor}(X, Y)} is the Pearson correlation and
#' the denominator is inflated by the squared mean difference and by any
#' inequality of the two variances, so disagreement in location or scale
#' pulls \eqn{\rho_c} below \eqn{\rho}. \eqn{\rho_c} factors as \eqn{\rho_c =
#' \rho \cdot C_b},
#' where \eqn{C_b \in [0, 1]} is the "bias correction factor" that
#' captures location and scale agreement, and \eqn{C_b = 1} iff
#' \eqn{\mu_x = \mu_y} and \eqn{\sigma_x = \sigma_y}.
#'
#' \strong{Confidence interval.} The Fisher-style \emph{z}-transform of
#' the CCC, \eqn{z = \frac{1}{2} \log\{(1 + \rho_c)/(1 - \rho_c)\}}, has
#' approximate variance (Lin, 1989, as corrected in Lin, 2000)
#' \deqn{\mathrm{Var}(z) \;\approx\;
#'   \frac{1}{n - 2}
#'   \left[ \frac{(1 - \rho^2) \rho_c^2}{(1 - \rho_c^2) \rho^2}
#'        + \frac{2 \rho_c^3 (1 - \rho_c) u^2}{\rho (1 - \rho_c^2)^2}
#'        - \frac{\rho_c^4 u^4}{2 \rho^2 (1 - \rho_c^2)^2}\right],}
#' where \eqn{u = (\mu_x - \mu_y) / \sqrt{\sigma_x \sigma_y}}. The CI is
#' built on the \emph{z}-scale and back-transformed via \eqn{\tanh}.
#'
#' The interval assumes independent, identically distributed bivariate-normal
#' pairs with positive variances and a nonsingular covariance matrix. It is an
#' asymptotic interval. Lin's finite-sample adjustment replaces the sample
#' size by \eqn{n - 2} in the variance. Coverage can depend on the two means,
#' both variances, the correlation and the sample size. The calculation uses
#' the sample moments with divisor \eqn{n}, including at zero covariance.
#' At perfect concordance or perfect reversed concordance the transformed
#' estimate is unbounded; the function warns and reports the full range.
#' The normal-theory variance uses Gaussian fourth moments. A population
#' with different fourth moments can have a different sampling variance
#' even when the population concordance is the same. For example, consider
#' \eqn{X=L+e_x}, \eqn{Y=0.2+0.8L+e_y} with independent Gaussian errors
#' of standard deviations 0.5 and 0.6, independent of \eqn{L}. When
#' \eqn{\log L} was normal with mean zero and standard deviation 0.75, the
#' nominal 95\% interval covered in about 73\% of samples of 100 pairs and
#' 69\% of samples of 400 pairs. With log standard deviation 0.35 the
#' corresponding values were 93\% and 95\% (3,000 samples per condition).
#'
#' @references
#' Carrasco, J. L., Jover, L., King, T. S., & Chinchilli, V. M. (2007).
#'   Comparison of concordance correlation coefficient estimating
#'   approaches with skewed data. \emph{Journal of Biopharmaceutical
#'   Statistics, 17}(4), 673--684. \doi{10.1080/10543400701329463}
#'
#' Lin, L. I.-K. (1989). A concordance correlation coefficient to
#'   evaluate reproducibility. \emph{Biometrics, 45}(1), 255--268.
#'
#' Lin, L. I.-K. (2000). A note on the concordance correlation
#'   coefficient. \emph{Biometrics, 56}(1), 324--325.
#'   \doi{10.1111/j.0006-341X.2000.00324.x}
#'
#' @seealso \code{\link{limits_of_agreement}}
#'
#' @examples
#' # 1. Two methods of measuring the same quantity:
#' set.seed(113)
#' method_a <- rnorm(40, mean = 100, sd = 15)
#' method_b <- method_a + rnorm(40, mean = 2, sd = 5)
#' lin_ccc(method_a, method_b)
#'
#' # 2. Compare CCC with Pearson r when there is a systematic offset:
#' lin_ccc(method_a, method_a + 5)$value[1:2] # CCC < r
#' cor(method_a, method_a + 5) # Pearson r = 1
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @keywords htest
#'
#' @family agreement and measurement
#'
#' @export

lin_ccc <- function(x, y, conf_level = 0.95, method = "lin") {
  if (!missing(method)) {
    .dmar_check_method(method, "method")
  }
  .dmar_check_conf_level(conf_level)
  method <- match.arg(method)
  if (!is.numeric(x) || !is.numeric(y)) {
    .dmar_refuse_argument(
      "'x' and 'y' must both be numeric vectors.",
      arg = c("x", "y")
    )
  }
  if (length(x) != length(y)) {
    .dmar_refuse_argument(
      "'x' and 'y' must be the same length (paired observations).",
      arg = c("x", "y")
    )
  }
  if (is.complex(x) || is.complex(y) || !is.null(dim(x)) || !is.null(dim(y)) ||
        any(!is.finite(x)) || any(!is.finite(y))) {
    .dmar_refuse_argument(
      "The two scores must be finite paired numeric vectors.",
      arg = c("x", "y")
    )
  }
  n <- length(x)
  if (n < 4L) {
    .dmar_refuse_argument(
      "Need at least 4 pairs to estimate the variance.",
      arg = NULL
    )
  }
  # A common change of units and origin preserves all seven reported terms.
  # Binary scaling avoids squaring scores in their original units.
  magnitude <- max(abs(x), abs(y))
  if (magnitude > 0) {
    unit <- 2^min(1023, floor(log2(magnitude)))
    origin <- x[1L]/unit
    x <- x/unit - origin
    y <- y/unit - origin
  }
  dx <- x - mean(x)
  dy <- y - mean(y)
  sd_x <- sqrt(mean(dx^2))
  sd_y <- sqrt(mean(dy^2))
  if (sd_x == 0 || sd_y == 0) {
    .dmar_refuse_argument(
      "Both methods must have estimable positive score variances.",
      arg = c("x", "y")
    )
  }
  location <- mean(x - y)
  denom <- sd_x^2 + sd_y^2 + location^2
  rho <- max(-1, min(1, mean((dx/sd_x)*(dy/sd_y))))
  C_b <- 2*sd_x*sd_y/denom
  rho_c <- max(-1, min(1, 2*mean(dx*dy)/denom))
  u <- location/(sqrt(sd_x)*sqrt(sd_y))
  v <- sd_x/sd_y

  # The two quantities below are the denominator times 1 + CCC and 1 - CCC.
  # Compute them directly to retain small discrepancies near perfect agreement.
  plus <- dx + dy
  minus <- dx - dy
  var_plus <- mean(plus^2)
  var_minus <- mean(minus^2)
  high <- var_plus + location^2
  low <- var_minus + location^2
  if (min(high, low) == 0) {
    .dmar_warn(
      "The transformed concordance is unbounded. The interval spans [-1, 1].",
      "result_qualified"
    )
    lo <- -1
    hi <- 1
  } else {
    # Gaussian sample means and covariances are independent. For two normal
    # variables, n times the covariance of their sample variances tends to
    # twice their squared covariance. Differentiate (log(high)-log(low))/2.
    a <- var_plus/high
    b <- var_minus/low
    cross <- mean(plus*minus)/sqrt(high)/sqrt(low)
    location_term <- (location/sqrt(high))*(sqrt(var_minus)/sqrt(high)) -
      (location/sqrt(low))*(sqrt(var_minus)/sqrt(low))
    var_z <- (0.5*(a - b)^2 + max(0, a*b - cross^2) +
                location_term^2)/(n - 2)
    z <- (log(high) - log(low))/2
    distance <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)*sqrt(var_z)
    lo <- tanh(z - distance)
    hi <- tanh(z + distance)
  }

  out <- data.frame(
    term = c(
      "ccc", "ci_lower", "ci_upper",
      "pearson_r", "C_b", "u", "v"
    ),
    value = c(rho_c, lo, hi, rho, C_b, u, v),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  .as_dmar_tbl(out, conf_level = conf_level)
}
