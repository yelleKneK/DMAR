test_that("an analytic plan refuses explicitly supplied simulation counts", {
  cases <- list(
    list(ss_aipe_R2, true_R2 = 0.4, width = 0.2, p = 3, method = "analytic"),
    list(ss_aipe_reliability,
      model = "Parallel", type = "Normal Theory",
      width = 0.15, n_items = 5, true_item_covariance = 0.6,
      true_residual_var = 0.4
    ),
    list(ss_aipe_semipartial_r, true_r_sp = 0.25, p = 4, width = 0.15),
    list(ss_aipe_sc_ancova,
      true_std_contrast = 0.5, c_weights = c(1, -1),
      width = 0.5
    ),
    list(ss_aipe_reg_coef,
      true_R2_Y_X = 0.4, true_R2_j_X_without_j = 0.2,
      p = 3, true_reg_coef_j = 0.2, width = 0.3
    ),
    list(ss_aipe_src,
      true_R2_Y_X = 0.4, true_R2_j_X_without_j = 0.2,
      p = 3, true_std_reg_coef_j = 0.2, width = 0.3
    )
  )
  for (case in cases) {
    fn <- case[[1L]]
    for (count in intersect(names(formals(fn)), c("G", "G_initial"))) {
      args <- case[-1L]
      args[[count]] <- 1000
      err <- tryCatch(do.call(fn, args), error = identity)
      expect_s3_class(err, "dmar_argument_invalid")
      expect_identical(err[["arg"]], count)
      expect_match(conditionMessage(err), "assurance|method|simulation")
    }
  }
})
