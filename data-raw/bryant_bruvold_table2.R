## Reconstructs Table 2 of Bryant and Bruvold (1980): the significant ranges
## for Duncan multiple-range tests in the analysis of covariance, shipped as
## the data set `bryant_bruvold_table2`. The critical values are hardcoded
## below exactly as printed in the article -- one wide matrix per covariate
## count p and error rate alpha, with rows = error degrees of freedom (nu)
## and columns = number of groups (k). No PDF or digitization step is needed;
## this file IS the data.
##
## To rebuild:  source("data-raw/bryant_bruvold_table2.R")

k_values <- c(2, 3, 4, 5, 6, 7, 8, 10, 12, 16, 20)
nu_values <- c(
  2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 18, 20, 24, 30, 40, 60,
  120
)

## ---- p = 1 covariate, alpha = 0.05 ----------------------------------
p1_a05 <- matrix(
  c(
    # 2 error degrees of freedom.
    7.96,  7.96,    NA,    NA,    NA,    NA,    NA,    NA,    NA,    NA,    NA,
    # 3 error degrees of freedom.
    5.42,  5.42,  5.42,    NA,    NA,    NA,    NA,    NA,    NA,    NA,    NA,
    # 4 error degrees of freedom.
    4.51,  4.59,  4.60,  4.60,    NA,    NA,    NA,    NA,    NA,    NA,    NA,
    # 5 error degrees of freedom.
    4.06,  4.18,  4.22,  4.23,  4.23,    NA,    NA,    NA,    NA,    NA,    NA,
    # 6 error degrees of freedom.
    3.79,  3.92,  3.98,  4.01,  4.02,  4.02,    NA,    NA,    NA,    NA,    NA,
    # 7 error degrees of freedom.
    3.62,  3.75,  3.82,  3.86,  3.88,  3.89,  3.89,    NA,    NA,    NA,    NA,
    # 8 error degrees of freedom.
    3.49,  3.63,  3.71,  3.76,  3.78,  3.80,  3.80,  3.80,    NA,    NA,    NA,
    # 9 error degrees of freedom.
    3.40,  3.54,  3.62,  3.67,  3.71,  3.72,  3.74,  3.74,    NA,    NA,    NA,
    # 10 error degrees of freedom.
    3.32,  3.47,  3.56,  3.61,  3.65,  3.67,  3.68,  3.70,  3.70,    NA,    NA,
    # 12 error degrees of freedom.
    3.22,  3.37,  3.46,  3.52,  3.56,  3.59,  3.61,  3.63,  3.64,    NA,    NA,
    # 14 error degrees of freedom.
    3.15,  3.30,  3.39,  3.45,  3.50,  3.53,  3.55,  3.58,  3.60,  3.60,    NA,
    # 16 error degrees of freedom.
    3.10,  3.25,  3.34,  3.40,  3.45,  3.48,  3.51,  3.54,  3.56,  3.58,    NA,
    # 18 error degrees of freedom.
    3.06,  3.21,  3.30,  3.37,  3.42,  3.45,  3.48,  3.52,  3.54,  3.56,  3.57,
    # 20 error degrees of freedom.
    3.03,  3.18,  3.27,  3.34,  3.39,  3.42,  3.45,  3.49,  3.52,  3.55,  3.56,
    # 24 error degrees of freedom.
    2.98,  3.13,  3.23,  3.30,  3.35,  3.38,  3.42,  3.46,  3.49,  3.53,  3.54,
    # 30 error degrees of freedom.
    2.94,  3.09,  3.18,  3.25,  3.31,  3.35,  3.38,  3.43,  3.46,  3.50,  3.53,
    # 40 error degrees of freedom.
    2.89,  3.04,  3.14,  3.21,  3.26,  3.31,  3.34,  3.39,  3.43,  3.48,  3.51,
    # 60 error degrees of freedom.
    2.85,  3.00,  3.10,  3.17,  3.22,  3.27,  3.30,  3.36,  3.40,  3.46,  3.50,
    # 120 error degrees of freedom.
    2.81,  2.96,  3.06,  3.13,  3.19,  3.23,  3.27,  3.33,  3.37,  3.44,  3.48
  ),
  nrow = length(nu_values), ncol = length(k_values), byrow = TRUE,
  dimnames = list(nu = nu_values, k = k_values)
)

## ---- p = 1 covariate, alpha = 0.01 ----------------------------------
p1_a01 <- matrix(
  c(
    # 2 error degrees of freedom.
    19.09, 19.09, NA, NA, NA, NA, NA, NA, NA, NA, NA,
    # 3 error degrees of freedom.
    10.28, 10.31, 10.31, NA, NA, NA, NA, NA, NA, NA, NA,
    # 4 error degrees of freedom.
    7.68, 7.85, 7.90, 7.90, NA, NA, NA, NA, NA, NA, NA,
    # 5 error degrees of freedom.
    6.49, 6.70, 6.79, 6.84, 6.86, NA, NA, NA, NA, NA, NA,
    # 6 error degrees of freedom.
    5.83, 6.04, 6.15, 6.22, 6.26, 6.28, NA, NA, NA, NA, NA,
    # 7 error degrees of freedom.
    5.41, 5.62, 5.74, 5.82, 5.87, 5.90, 5.92, NA, NA, NA, NA,
    # 8 error degrees of freedom.
    5.12, 5.33, 5.45, 5.53, 5.59, 5.63, 5.65, 5.69, NA, NA, NA,
    # 9 error degrees of freedom.
    4.92, 5.12, 5.24, 5.33, 5.38, 5.43, 5.46, 5.50, NA, NA, NA,
    # 10 error degrees of freedom.
    4.76, 4.96, 5.08, 5.17, 5.23, 5.27, 5.31, 5.35, 5.38, NA, NA,
    # 12 error degrees of freedom.
    4.54, 4.73, 4.85, 4.94, 5.00, 5.05, 5.09, 5.14, 5.18, NA, NA,
    # 14 error degrees of freedom.
    4.39, 4.57, 4.70, 4.78, 4.85, 4.90, 4.94, 5.00, 5.04, 5.09, NA,
    # 16 error degrees of freedom.
    4.28, 4.46, 4.58, 4.67, 4.73, 4.79, 4.83, 4.89, 4.93, 4.99, NA,
    # 18 error degrees of freedom.
    4.20, 4.38, 4.50, 4.58, 4.65, 4.70, 4.74, 4.81, 4.85, 4.92, 4.95,
    # 20 error degrees of freedom.
    4.14, 4.32, 4.43, 4.52, 4.58, 4.64, 4.68, 4.74, 4.79, 4.86, 4.90,
    # 24 error degrees of freedom.
    4.05, 4.22, 4.34, 4.42, 4.49, 4.54, 4.58, 4.65, 4.70, 4.77, 4.81,
    # 30 error degrees of freedom.
    3.96, 4.13, 4.24, 4.33, 4.39, 4.44, 4.49, 4.56, 4.61, 4.68, 4.73,
    # 40 error degrees of freedom.
    3.88, 4.04, 4.15, 4.24, 4.30, 4.35, 4.40, 4.47, 4.52, 4.60, 4.65,
    # 60 error degrees of freedom.
    3.79, 3.96, 4.07, 4.15, 4.21, 4.26, 4.31, 4.38, 4.43, 4.51, 4.57,
    # 120 error degrees of freedom.
    3.72, 3.87, 3.98, 4.06, 4.12, 4.18, 4.22, 4.29, 4.35, 4.43, 4.49
  ),
  nrow = length(nu_values), ncol = length(k_values), byrow = TRUE,
  dimnames = list(nu = nu_values, k = k_values)
)

## ---- p = 2 covariates, alpha = 0.05 ----------------------------------
p2_a05 <- matrix(
  c(
    # 2 error degrees of freedom.
    9.50,  9.50,    NA,    NA,    NA,    NA,    NA,    NA,    NA,    NA,    NA,
    # 3 error degrees of freedom.
    6.21,  6.21,  6.21,    NA,    NA,    NA,    NA,    NA,    NA,    NA,    NA,
    # 4 error degrees of freedom.
    5.04,  5.11,  5.11,  5.11,    NA,    NA,    NA,    NA,    NA,    NA,    NA,
    # 5 error degrees of freedom.
    4.45,  4.56,  4.60,  4.60,  4.60,    NA,    NA,    NA,    NA,    NA,    NA,
    # 6 error degrees of freedom.
    4.10,  4.23,  4.29,  4.32,  4.32,  4.32,    NA,    NA,    NA,    NA,    NA,
    # 7 error degrees of freedom.
    3.87,  4.01,  4.08,  4.12,  4.14,  4.14,  4.14,    NA,    NA,    NA,    NA,
    # 8 error degrees of freedom.
    3.70,  3.85,  3.93,  3.98,  4.00,  4.01,  4.02,  4.02,    NA,    NA,    NA,
    # 9 error degrees of freedom.
    3.58,  3.73,  3.82,  3.87,  3.90,  3.92,  3.93,  3.93,    NA,    NA,    NA,
    # 10 error degrees of freedom.
    3.49,  3.64,  3.73,  3.78,  3.82,  3.84,  3.85,  3.86,  3.86,    NA,    NA,
    # 12 error degrees of freedom.
    3.35,  3.51,  3.60,  3.66,  3.70,  3.73,  3.75,  3.77,  3.78,    NA,    NA,
    # 14 error degrees of freedom.
    3.26,  3.42,  3.51,  3.57,  3.62,  3.65,  3.67,  3.70,  3.71,  3.72,    NA,
    # 16 error degrees of freedom.
    3.19,  3.35,  3.44,  3.51,  3.55,  3.59,  3.61,  3.65,  3.67,  3.68,    NA,
    # 18 error degrees of freedom.
    3.14,  3.30,  3.39,  3.46,  3.51,  3.54,  3.57,  3.61,  3.63,  3.65,  3.65,
    # 20 error degrees of freedom.
    3.10,  3.26,  3.35,  3.42,  3.47,  3.51,  3.54,  3.58,  3.60,  3.63,  3.64,
    # 24 error degrees of freedom.
    3.04,  3.20,  3.29,  3.36,  3.41,  3.45,  3.48,  3.53,  3.56,  3.59,  3.61,
    # 30 error degrees of freedom.
    2.99,  3.14,  3.24,  3.31,  3.36,  3.40,  3.43,  3.48,  3.52,  3.56,  3.58,
    # 40 error degrees of freedom.
    2.93,  3.08,  3.18,  3.25,  3.31,  3.35,  3.38,  3.44,  3.47,  3.52,  3.55,
    # 60 error degrees of freedom.
    2.88,  3.03,  3.12,  3.20,  3.25,  3.30,  3.33,  3.39,  3.43,  3.49,  3.52,
    # 120 error degrees of freedom.
    2.82,  2.97,  3.07,  3.14,  3.20,  3.24,  3.28,  3.34,  3.39,  3.45,  3.50
  ),
  nrow = length(nu_values), ncol = length(k_values), byrow = TRUE,
  dimnames = list(nu = nu_values, k = k_values)
)

## ---- p = 2 covariates, alpha = 0.01 ----------------------------------
p2_a01 <- matrix(
  c(
    # 2 error degrees of freedom.
    23.11, 23.11, NA, NA, NA, NA, NA, NA, NA, NA, NA,
    # 3 error degrees of freedom.
    11.97, 11.98, 11.98, NA, NA, NA, NA, NA, NA, NA, NA,
    # 4 error degrees of freedom.
    8.69, 8.87, 8.91, 8.91, NA, NA, NA, NA, NA, NA, NA,
    # 5 error degrees of freedom.
    7.20, 7.41, 7.51, 7.55, 7.57, NA, NA, NA, NA, NA, NA,
    # 6 error degrees of freedom.
    6.36, 6.59, 6.71, 6.77, 6.81, 6.83, NA, NA, NA, NA, NA,
    # 7 error degrees of freedom.
    5.84, 6.06, 6.19, 6.26, 6.31, 6.34, 6.36, NA, NA, NA, NA,
    # 8 error degrees of freedom.
    5.48, 5.69, 5.82, 5.91, 5.96, 6.00, 6.03, 6.06, NA, NA, NA,
    # 9 error degrees of freedom.
    5.22, 5.43, 5.56, 5.65, 5.71, 5.75, 5.78, 5.82, NA, NA, NA,
    # 10 error degrees of freedom.
    5.02, 5.23, 5.36, 5.44, 5.51, 5.55, 5.59, 5.63, 5.66, NA, NA,
    # 12 error degrees of freedom.
    4.74, 4.94, 5.07, 5.16, 5.22, 5.27, 5.31, 5.37, 5.40, NA, NA,
    # 14 error degrees of freedom.
    4.56, 4.75, 4.88, 4.96, 5.03, 5.08, 5.12, 5.18, 5.23, 5.27, NA,
    # 16 error degrees of freedom.
    4.42, 4.61, 4.74, 4.83, 4.89, 4.94, 4.99, 5.05, 5.09, 5.15, NA,
    # 18 error degrees of freedom.
    4.32, 4.51, 4.63, 4.72, 4.79, 4.84, 4.88, 4.95, 5.00, 5.06, 5.09,
    # 20 error degrees of freedom.
    4.25, 4.43, 4.55, 4.64, 4.70, 4.76, 4.80, 4.87, 4.92, 4.98, 5.02,
    # 24 error degrees of freedom.
    4.14, 4.31, 4.43, 4.52, 4.58, 4.64, 4.68, 4.75, 4.80, 4.87, 4.92,
    # 30 error degrees of freedom.
    4.03, 4.20, 4.32, 4.40, 4.47, 4.52, 4.57, 4.64, 4.69, 4.76, 4.81,
    # 40 error degrees of freedom.
    3.93, 4.09, 4.21, 4.29, 4.36, 4.41, 4.45, 4.52, 4.58, 4.66, 4.71,
    # 60 error degrees of freedom.
    3.83, 3.99, 4.10, 4.18, 4.25, 4.30, 4.34, 4.41, 4.47, 4.55, 4.61,
    # 120 error degrees of freedom.
    3.73, 3.89, 4.00, 4.08, 4.14, 4.19, 4.24, 4.31, 4.36, 4.45, 4.51
  ),
  nrow = length(nu_values), ncol = length(k_values), byrow = TRUE,
  dimnames = list(nu = nu_values, k = k_values)
)

## ---- p = 3 covariates, alpha = 0.05 ----------------------------------
p3_a05 <- matrix(
  c(
    # 2 error degrees of freedom.
    10.83, 10.83, NA, NA, NA, NA, NA, NA, NA, NA, NA,
    # 3 error degrees of freedom.
    6.92, 6.92, 6.92, NA, NA, NA, NA, NA, NA, NA, NA,
    # 4 error degrees of freedom.
    5.51, 5.58, 5.58, 5.58, NA, NA, NA, NA, NA, NA, NA,
    # 5 error degrees of freedom.
    4.81, 4.92, 4.96, 4.96, 4.96, NA, NA, NA, NA, NA, NA,
    # 6 error degrees of freedom.
    4.38, 4.52, 4.58, 4.60, 4.60, 4.60, NA, NA, NA, NA, NA,
    # 7 error degrees of freedom.
    4.11, 4.25, 4.33, 4.36, 4.38, 4.38, 4.38, NA, NA, NA, NA,
    # 8 error degrees of freedom.
    3.91, 4.06, 4.14, 4.19, 4.21, 4.22, 4.22, 4.22, NA, NA, NA,
    # 9 error degrees of freedom.
    3.76, 3.92, 4.00, 4.05, 4.08, 4.10, 4.11, 4.11, NA, NA, NA,
    # 10 error degrees of freedom.
    3.65, 3.80, 3.89, 3.95, 3.98, 4.00, 4.02, 4.03, 4.03, NA, NA,
    # 12 error degrees of freedom.
    3.48, 3.64, 3.74, 3.80, 3.84, 3.86, 3.88, 3.90, 3.91, NA, NA,
    # 14 error degrees of freedom.
    3.37, 3.53, 3.62, 3.69, 3.73, 3.76, 3.79, 3.82, 3.83, 3.83, NA,
    # 16 error degrees of freedom.
    3.29, 3.45, 3.54, 3.61, 3.66, 3.69, 3.72, 3.75, 3.77, 3.78, NA,
    # 18 error degrees of freedom.
    3.23, 3.38, 3.48, 3.55, 3.60, 3.63, 3.66, 3.70, 3.72, 3.74, 3.74,
    # 20 error degrees of freedom.
    3.18, 3.33, 3.43, 3.50, 3.55, 3.59, 3.62, 3.66, 3.68, 3.71, 3.71,
    # 24 error degrees of freedom.
    3.11, 3.26, 3.36, 3.43, 3.48, 3.52, 3.55, 3.60, 3.63, 3.66, 3.68,
    # 30 error degrees of freedom.
    3.04, 3.19, 3.29, 3.36, 3.41, 3.45, 3.49, 3.54, 3.57, 3.61, 3.63,
    # 40 error degrees of freedom.
    2.97, 3.12, 3.22, 3.29, 3.35, 3.39, 3.42, 3.48, 3.51, 3.56, 3.59,
    # 60 error degrees of freedom.
    2.90, 3.05, 3.15, 3.22, 3.28, 3.32, 3.36, 3.42, 3.46, 3.52, 3.55,
    # 120 error degrees of freedom.
    2.84, 2.98, 3.08, 3.16, 3.21, 3.26, 3.30, 3.35, 3.40, 3.46, 3.51
  ),
  nrow = length(nu_values), ncol = length(k_values), byrow = TRUE,
  dimnames = list(nu = nu_values, k = k_values)
)

## ---- p = 3 covariates, alpha = 0.01 ----------------------------------
p3_a01 <- matrix(
  c(
    # 2 error degrees of freedom.
    26.54, 26.54, NA, NA, NA, NA, NA, NA, NA, NA, NA,
    # 3 error degrees of freedom.
    13.45, 13.45, 13.45, NA, NA, NA, NA, NA, NA, NA, NA,
    # 4 error degrees of freedom.
    9.59, 9.78, 9.82, 9.82, NA, NA, NA, NA, NA, NA, NA,
    # 5 error degrees of freedom.
    7.83, 8.07, 8.17, 8.21, 8.21, NA, NA, NA, NA, NA, NA,
    # 6 error degrees of freedom.
    6.85, 7.09, 7.21, 7.28, 7.32, 7.33, NA, NA, NA, NA, NA,
    # 7 error degrees of freedom.
    6.23, 6.47, 6.60, 6.68, 6.73, 6.76, 6.77, NA, NA, NA, NA,
    # 8 error degrees of freedom.
    5.81, 6.04, 6.17, 6.26, 6.31, 6.35, 6.38, 6.40, NA, NA, NA,
    # 9 error degrees of freedom.
    5.50, 5.72, 5.86, 5.95, 6.01, 6.05, 6.08, 6.12, NA, NA, NA,
    # 10 error degrees of freedom.
    5.27, 5.48, 5.62, 5.71, 5.77, 5.82, 5.86, 5.90, 5.93, NA, NA,
    # 12 error degrees of freedom.
    4.94, 5.15, 5.28, 5.37, 5.44, 5.49, 5.53, 5.58, 5.62, NA, NA,
    # 14 error degrees of freedom.
    4.72, 4.92, 5.05, 5.14, 5.21, 5.26, 5.30, 5.36, 5.41, 5.45, NA,
    # 16 error degrees of freedom.
    4.56, 4.76, 4.89, 4.98, 5.04, 5.10, 5.14, 5.21, 5.25, 5.31, NA,
    # 18 error degrees of freedom.
    4.44, 4.64, 4.76, 4.85, 4.92, 4.97, 5.02, 5.08, 5.13, 5.19, 5.23,
    # 20 error degrees of freedom.
    4.35, 4.54, 4.66, 4.75, 4.82, 4.88, 4.92, 4.99, 5.04, 5.10, 5.14,
    # 24 error degrees of freedom.
    4.22, 4.40, 4.52, 4.61, 4.68, 4.73, 4.78, 4.85, 4.90, 4.97, 5.02,
    # 30 error degrees of freedom.
    4.10, 4.27, 4.39, 4.48, 4.54, 4.60, 4.64, 4.71, 4.77, 4.84, 4.89,
    # 40 error degrees of freedom.
    3.98, 4.15, 4.26, 4.34, 4.41, 4.46, 4.51, 4.58, 4.63, 4.71, 4.77,
    # 60 error degrees of freedom.
    3.86, 4.02, 4.13, 4.22, 4.28, 4.34, 4.38, 4.45, 4.51, 4.59, 4.65,
    # 120 error degrees of freedom.
    3.75, 3.91, 4.01, 4.10, 4.16, 4.21, 4.26, 4.33, 4.38, 4.47, 4.53
  ),
  nrow = length(nu_values), ncol = length(k_values), byrow = TRUE,
  dimnames = list(nu = nu_values, k = k_values)
)

## ---- Assemble the long, tidy data set ---------------------------------
blocks <- list(
  list(p = 1, alpha = 0.05, m = p1_a05),
  list(p = 1, alpha = 0.01, m = p1_a01),
  list(p = 2, alpha = 0.05, m = p2_a05),
  list(p = 2, alpha = 0.01, m = p2_a01),
  list(p = 3, alpha = 0.05, m = p3_a05),
  list(p = 3, alpha = 0.01, m = p3_a01)
)
rows <- lapply(blocks, function(b) {
  idx <- which(!is.na(b[["m"]]), arr.ind = TRUE)
  data.frame(
    p = b[["p"]], alpha = b[["alpha"]],
    nu = nu_values[idx[, "nu"]], k = k_values[idx[, "k"]],
    critical_value = b[["m"]][idx]
  )
})
bryant_bruvold_table2 <- do.call(rbind, rows)
bryant_bruvold_table2 <- bryant_bruvold_table2[order(
  bryant_bruvold_table2[["p"]], bryant_bruvold_table2[["alpha"]],
  bryant_bruvold_table2[["nu"]], bryant_bruvold_table2[["k"]]
), ]
rownames(bryant_bruvold_table2) <- NULL

## ---- Structural checks against the published table --------------------
stopifnot(
  nrow(bryant_bruvold_table2) == 948L,
  ncol(bryant_bruvold_table2) == 5L,
  all(bryant_bruvold_table2[["critical_value"]] >= 2.5),
  with(bryant_bruvold_table2, critical_value[p == 1 & alpha == 0.05 & nu ==
                                               20 & k == 2]) == 3.03,
  with(bryant_bruvold_table2, critical_value[p == 3 & alpha == 0.01 & nu ==
                                               2 & k == 2]) == 26.54
)

# Reference reconstruction only: the object is deliberately not shipped
# in data/ (see tests/testthat/test-cv_bryant_paulson.R for the printed
# anchors). Sourcing this script leaves bryant_bruvold_table2 in the
# session for inspection without touching data/.
message(
  "bryant_bruvold_table2: built (session object only, not saved to data/)."
)
