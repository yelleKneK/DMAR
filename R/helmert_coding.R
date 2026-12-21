#' Helmert-Coding Contrast Matrix for a Factor
#'
#' Builds the Helmert-coding contrast matrix for a factor with \eqn{a}
#' levels. The \eqn{k}-th column contrasts the \eqn{(k + 1)}-th level
#' against the average of all preceding levels, giving a fully
#' orthogonal set under equal sample sizes. The returned matrix has columns
#' named after the
#' contrasted level rather than the numeric column names produced by
#' \code{stats::contr.helmert()}.
#'
#' @param levels Either an integer giving the number of levels or a
#'   character / factor vector giving the level labels. If integer,
#'   the labels default to \code{"L1"}, \code{"L2"}, \ldots
#'
#' @return A numeric \eqn{a \times (a - 1)} matrix with row names =
#'   the factor levels and column names of the form
#'   \code{"L2_vs_prior"}, \code{"L3_vs_prior"}, \ldots
#'
#' @details
#' \strong{Why Helmert.} Helmert contrasts are the canonical
#' "sequential" orthogonal contrast set: under equal-\eqn{n}, every
#' column is orthogonal to every other column and to the intercept.
#' They are useful when the factor has a natural ordering and the
#' research questions are "does the \eqn{k}-th level differ from the
#' average of the preceding levels?"
#'
#' \strong{Equivalent to.} \code{stats::contr.helmert()} but with
#' interpretable column names.
#'
#' @references
#' Cohen, J., Cohen, P., West, S. G., & Aiken, L. S. (2003).
#'   \emph{Applied multiple regression/correlation analysis for the
#'   behavioral sciences} (3rd ed.). Lawrence Erlbaum.
#'
#' @seealso \code{\link[stats]{contr.helmert}},
#'   \code{\link{effects_coding}}, \code{\link{is_orthogonal_set}}
#'
#' @examples
#' # 1. Helmert coding for a 4-level factor:
#' helmert_coding(c("baseline", "week1", "week2", "week3"))
#'
#' # 2. Confirm orthogonality:
#' M <- helmert_coding(4)
#' is_orthogonal_set(M)
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @keywords design
#'
#' @family design utilities
#'
#' @export

helmert_coding <- function(levels) {
  labs <- .normalize_levels(levels)
  a <- length(labs)
  if (a < 2L) .dmar_refuse_argument("Need at least 2 levels.", arg = NULL)
  M <- stats::contr.helmert(a)
  rownames(M) <- labs
  colnames(M) <- paste0(labs[-1L], "_vs_prior")
  M
}
