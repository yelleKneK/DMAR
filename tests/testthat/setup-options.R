# Fail-loudly options for the whole test run.
#
# Partial matching of argument names, list elements ($), and attributes is a
# silent correctness hazard: code that works today breaks when a function later
# gains an argument sharing the abbreviated prefix. Enabling the warnings here
# means any internal reliance on partial matching surfaces as a test warning
# the day it is introduced rather than as a user-facing bug years later. The
# options are process-local to the testthat run and do not affect users.
options(
  warnPartialMatchArgs   = TRUE,
  warnPartialMatchDollar = TRUE,
  warnPartialMatchAttr   = TRUE
)

# lavaan 0.7-4 matches a list element partially in one function of its own
# (lav_pt_add_bounds()). Its warnings say nothing about this package, so the
# option is off while that function runs.
local({
  lavaan_has <- requireNamespace("lavaan", quietly = TRUE) &&
    exists("lav_pt_add_bounds", asNamespace("lavaan"), inherits = FALSE)
  if (lavaan_has) {
    add_bounds <- get("lav_pt_add_bounds", asNamespace("lavaan"))
    testthat::local_mocked_bindings(
      lav_pt_add_bounds = function(...) {
        withr::local_options(warnPartialMatchDollar = FALSE)
        add_bounds(...)
      },
      .package = "lavaan", .env = testthat::teardown_env()
    )
  }
})

# testthat sources this file independently in each process. An abbreviated
# call must signal a warning here, while the same full name must succeed.
local({
  probe <- function(complete_name) complete_name
  abbreviated <- tryCatch(do.call(probe, list(complete = 1L)),
    warning = identity
  )
  stopifnot(inherits(abbreviated, "warning"), identical(probe(
    complete_name =
      1L
  ), 1L))
})
