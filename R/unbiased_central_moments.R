#' Unbiased Third and Fourth Central Moments
#'
#' @description Estimate the third and fourth population central moments
#'   from independent observations using the finite-sample h-statistics.
#' @param data A numeric vector of at least four finite scores. The mean
#'   may be positive, zero, or negative.
#' @return A named numeric vector. Its elements \code{mu_3} and
#'   \code{mu_4} are in cubed and fourth-power score units respectively.
#'   An estimate outside the numeric range in those units raises
#'   \code{dmar_numeric_range}.
#' @details These are the unbiased moment estimates used by
#'   \code{\link{mr_cv}}. The fourth central moment estimator differs
#'   from the consistent cumulant construction \eqn{k_4 + 3k_2^2}.
#' @references Kelley, K., Darku, F. B., & Chattopadhyay, B. (2018).
#'   Accuracy in parameter estimation for a general class of effect sizes:
#'   A sequential approach. \emph{Psychological Methods, 23}(2), 226--243.
#'   \doi{10.1037/met0000127}
#' @examples
#' unbiased_central_moments(c(-3, -1, 0, 1, 3))
#' @export
unbiased_central_moments <- function(data) {
  .mr_moment_check_data(data)
  unit <- .score_scale(max(abs(data)))
  est <- .mr_centered_moments(data/unit)
  c(mu_3 = .score_restore(est[["mu3"]], unit, 3L, "third moment"),
    mu_4 = .score_restore(est[["mu4"]], unit, 4L, "fourth moment"))
}
