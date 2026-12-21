library(testthat)
library(DMAR)

# The CRAN subset exercises published numerical references, closed-form
# planning anchors and documentation checks. The full suite also runs
# simulation, fitting and additional boundary tests. Use the same logical
# interpretation of NOT_CRAN as testthat::skip_on_cran().
cran_files <- c(
  "ci_dunnett", "ci_games_howell", "ci_nc_t", "cv_smm", "ecvi",
  "equivalence_rmsea", "factorial_anova", "icc", "meta_es",
  "numerical-correctness", "rd_hygiene", "reliability_H",
  "ss_aipe_crossed", "ss_aipe_cv", "ss_aipe_equivalence_r",
  "ss_aipe_equivalence_smd", "ss_aipe_icc", "ss_aipe_indirect_effect",
  "ss_aipe_mean", "ss_aipe_mixed_effects", "ss_aipe_partial_r",
  "ss_aipe_pcm", "ss_aipe_r", "ss_aipe_rc", "ss_aipe_sc",
  "ss_aipe_sc_ancova", "ss_aipe_semipartial_r", "ss_aipe_two_phase",
  "ss_aipe_two_phase_cost", "ss_power_R2_change", "ss_power_c",
  "ss_power_composite_ancova_2group", "ss_power_contrast",
  "ss_power_factorial_ancova", "ss_power_indirect_effect", "ss_power_pcm",
  "ss_power_reg_coef", "ss_power_smd", "ss_power_split_plot_anova",
  "ss_sensitivity_filename"
)

if (isTRUE(as.logical(Sys.getenv("NOT_CRAN")))) {
  test_check("DMAR")
} else {
  Sys.setenv(TESTTHAT_PARALLEL = "false")
  test_check("DMAR",
    filter = paste0("^(", paste(cran_files, collapse = "|"), ")$")
  )
}
