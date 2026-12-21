test_that(
  "subset and symmetric-square-root allocations add to regression R squared",
  {
    x <- mtcars
    pred <- c("wt", "hp", "disp")
    fit <- lm(mpg ~ wt + hp + disp, x)
    orders <- rbind(
      c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2),
      c(3, 2, 1)
    )
    gain <- matrix(0, 6, 3)
    for (j in 1:6) {
      prev <- 0
      for (i in 1:3) {
        r <- summary(lm(
          reformulate(pred[orders[j, seq_len(i)]], "mpg"),
          x
        ))$r.squared
        gain[j, orders[j, i]] <- r - prev
        prev <- r
      }
    }
    expect_equal(relative_importance(x, "mpg", pred)$estimate, colMeans(gain))
    for (method in c("dominance", "johnson")) {
      z <- relative_importance(x, "mpg", pred, method)
      expect_equal(sum(z$estimate), summary(fit)$r.squared)
      expect_true(all(z$estimate >= 0))
      expect_equal(
        relative_importance(x, "mpg", rev(pred), method)$estimate,
        rev(z$estimate)
      )
    }
    x$constant <- 4
    expect_error(relative_importance(x, "mpg", c("wt", "constant")),
      class = "dmar_refusal"
    )
  }
)

test_that(
  "stratified alpha equals the hand-composed error variance on common cases",
  {
    x <- as.data.frame(lavaan::HolzingerSwineford1939)
    x$x1[1] <- NA_real_
    sets <- list(visual = paste0("x", 1:3), text = paste0("x", 4:6))
    d <- na.omit(x[unlist(sets)])
    alpha <- function(x) {
      ncol(x)/(ncol(x) - 1)*(1 - sum(diag(cov(x)))/var(
        rowSums(x)
      ))
    }
    a <- vapply(sets, function(n) alpha(d[n]), numeric(1))
    v <- vapply(sets, function(n) var(rowSums(d[n])), numeric(1))
    ref <- 1 - sum(v*(1 - a))/var(rowSums(d))
    out <- reliability_alpha_stratified(x, sets, B = 400L, seed = 1)
    expect_equal(out$value[1], ref)
    expect_equal(out$value[4], nrow(d))
    expect_true(out$value[2] < ref && ref < out$value[3])
    expect_equal(attr(out, "bootstrap")$attempted, 400)
    expect_equal(attr(out, "subscales")$alpha, unname(a))
  }
)
