# Exact method names distinguish the calculation from the interval or model.
.ss_aipe_method <- function(method, fn) {
  if (!is.character(method) || length(method) != 1L || !is.null(dim(method)) ||
        is.na(method) || !method %in% c("analytic", "simulation")) {
    .dmar_refuse_argument(
      c("In ", fn, "(), 'method' must be \"analytic\" or \"simulation\"; ",
        .dmar_given(method), "."),
      arg = "method", value = method
    )
  }
  method
}

# Preserve the chosen planning calculation with the scientific result.
.ss_aipe_plan_record <- function(out, method) {
  attr(out, "planning_method") <- method
  .dmar_seal_result(out)
}

#   out         : an assurance plan, a dmar_tbl whose rows include
#                 assurance and assurance_attained.
#   method      : "analytic" or "simulation", the planning method used.
#   probability : how assurance_attained was found: "exact"; "simulation",
#                 an estimate from G simulated samples (the row G), whose
#                 Monte Carlo standard error is the attribute
#                 assurance_mc_se; or "not computed", for the published
#                 approximation, whose row assurance_attained is NA.
# Sets the attributes assurance_method and assurance_probability, which the
# printed footer reads (.ss_aipe_assurance_line()), and returns `out`.
.ss_aipe_assurance_record <- function(out, method, probability) {
  attr(out, "assurance_method") <- method
  attr(out, "assurance_probability") <- probability
  .dmar_seal_result(out)
}

# .ss_aipe_assurance_line(x): the footer line of an assurance plan
# (.dmar_tbl_footer.default() in R/dmar_output_helpers.R), or NULL when x
# records no assurance method.
.ss_aipe_assurance_line <- function(x) {
  method <- attr(x, "assurance_method", exact = TRUE)
  probability <- attr(x, "assurance_probability", exact = TRUE)
  if (!is.character(method) || length(method) != 1L ||
        !is.character(probability) || length(probability) != 1L) {
    return(NULL)
  }
  switch(probability,
    exact = paste0(
      "Assurance method: analytic; assurance_attained is the exact ",
      "probability that the interval is no wider than the width"
    ),
    simulation = {
      G <- x[["value"]][x[["term"]] == "G"]
      se <- attr(x, "assurance_mc_se", exact = TRUE)
      paste0(
        "Assurance method: simulation; assurance_attained is estimated from ",
        if (length(G) == 1L) {
          paste0("G = ", format(G, scientific = FALSE), " ")
        },
        "simulated samples",
        if (is.numeric(se) && length(se) == 1L) {
          paste0(
            " (Monte Carlo SE ",
            formatC(se,
              format = "f",
              digits = getOption("dmar.digits", 3L)
            ), ")"
          )
        }
      )
    },
    `not computed` = paste0(
      "Assurance method: analytic; the plan is the published approximation, ",
      "which does not compute the probability that the interval is no wider ",
      "than the width (assurance_attained is NA) and can attain less than ",
      "the assurance. method = \"simulation\" computes it and ",
      "returns the smallest plan that attains it"
    ),
    NULL
  )
}
