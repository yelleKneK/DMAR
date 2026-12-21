.rm_power_design <- function(means, covariance, test, effect = "within",
                             method = NULL, desired_power = 0.85,
                             alpha_level = 0.05, specified_n_per_group = NULL,
                             G = 10000L, seed = NULL,
                             max_n_per_group = 100000L) {
  .dmar_check_alpha_level(alpha_level)
  .dmar_check_desired_power(desired_power)
  .dmar_check_seed(seed)
  G <- .dmar_check_count(G, "G", min = 2L)
  max_n <- .dmar_check_count(max_n_per_group, "max_n_per_group", min = 2L)
  if (missing(test)) {
    .dmar_refuse_argument("Specify the repeated-measures analysis test.",
      arg = "test"
    )
  }
  test <- match.arg(test, c("uncorrected", "lower_bound", "greenhouse_geisser"))
  effect <- match.arg(effect, c("within", "between", "interaction"))
  if (test == "greenhouse_geisser") {
    if (is.null(method)) {
      .dmar_refuse_argument("Choose unirep or simulation for the GG test.",
        arg = "method"
      )
    }
    method <- match.arg(method, c("unirep", "simulation"))
  } else if (!is.null(method)) {
    .dmar_refuse_argument("A method is selected only for the GG test.",
      arg = "method"
    )
  } else {
    method <- "weighted_chisq"
  }
  design <- .rm_power_basis(means, covariance, effect)
  sim <- identical(method, "simulation") && length(design$phi) > 1
  if (sim) .dmar_local_seed(seed)
  calculate <- function(n) {
    .rm_design_power(
      design, n, test, method,
      alpha_level, G
    )
  }
  searching <- is.null(specified_n_per_group)
  if (searching) {
    if (all(design$signal == 0)) {
      .dmar_refuse_argument("The selected population effect is zero.",
        arg = "means"
      )
    }
    n <- .design_power_size(function(n) calculate(n)$power, desired_power,
      max_n,
      sequential = sim
    )
  } else {
    n <- .dmar_check_count(specified_n_per_group, "specified_n_per_group",
      min = 2L
    )
  }
  # A simulated selection must report the same replicates that met its target.
  if (searching && sim) {
    result <- attr(n, "selected_power")
    n <- as.double(n)
    at <- list(power = result, epsilon_mb = NULL)
  } else {
    at <- calculate(n)
  }
  values <- c(
    n, n*as.double(design$groups), at$power, design$epsilon,
    alpha_level, at$epsilon_mb, if (sim) c(G, sqrt(at$power*(
                                                             1 - at$power)/G))
  )
  size <- if (design$groups == 1L) {
    if (searching) "necessary_N" else "specified_N"
  } else if (searching) {
    "necessary_n_per_group"
  } else {
    "specified_n_per_group"
  }
  terms <- c(
    size,
    "total_N", "actual_power", "epsilon_population", "alpha_level",
    if (!is.null(at$epsilon_mb)) "epsilon_muller_barton",
    if (sim) c("G", "power_mc_se")
  )
  out <- data.frame(term = terms, value = unname(values))
  if (design$groups == 1L) out <- out[out$term != "total_N", , drop = FALSE]
  attr(out, "planning_method") <- method
  attr(out, "test") <- test
  .as_dmar_tbl(out, subclass = "dmar_ss_power")
}

.rm_power_basis <- function(means, covariance, effect) {
  if (is.numeric(means) && is.null(dim(means))) means <- matrix(means,
    nrow = 1L
  )
  if (!is.matrix(means) || !is.numeric(means) || !nrow(means) ||
        ncol(means) < 2L || any(!is.finite(means))) {
    .dmar_refuse_argument("Supply finite means for at least two occasions.",
      arg = "means"
    )
  }
  a <- nrow(means)
  b <- ncol(means)
  if (effect != "within" && a < 2L) {
    .dmar_refuse_argument("The selected effect requires two or more groups.",
      arg = "effect"
    )
  }
  if (!is.numeric(covariance) || !is.matrix(covariance) ||
        !identical(dim(covariance), c(b, b)) || any(!is.finite(covariance)) ||
        !isSymmetric(unname(covariance)) ||
        inherits(try(chol(covariance), silent = TRUE), "try-error")) {
    .dmar_refuse_argument(
      "Supply a symmetric positive-definite occasion covariance.",
      arg = "covariance"
    )
  }
  helmert <- function(k) {
    H <- stats::contr.helmert(k)
    sweep(H, 2L, sqrt(colSums(H^2)), "/")
  }
  U <- if (effect == "between") matrix(1/sqrt(b), b, 1L) else helmert(b)
  C <- if (effect == "within") matrix(1/sqrt(a), 1L, a) else t(helmert(a))
  eig <- eigen(crossprod(U, covariance %*% U), symmetric = TRUE)
  # Orthogonal contrast bases permit centering before multiplication so
  # that an exactly constant margin gives an exactly zero signal.
  if (effect != "between") means <- means - rowMeans(means)
  if (effect != "within") means <- sweep(means, 2L, colMeans(means), "-")
  theta <- C %*% means %*% U %*% eig$vectors
  phi <- eig$values
  list(
    phi = phi/max(phi), signal = colSums(theta^2)/phi,
    groups = a, q = nrow(C), epsilon = sum(phi/max(phi))^2/
      (length(phi)*sum((phi/max(phi))^2))
  )
}

.rm_design_power <- function(d, n, test, method, alpha, G) {
  phi <- d$phi
  p <- length(phi)
  q <- d$q
  nu <- d$groups*(as.double(n) - 1)
  omega <- n*d$signal
  if (p == 1L) {
    crit <- .qf_exact(alpha, q, nu, lower_tail = FALSE)
    return(list(power = stats::pf(crit, q, nu, sum(omega), lower.tail = FALSE)))
  }
  if (method == "simulation") {
    return(list(power = .rm_simulated_gg(phi, omega, q, nu, alpha, G)))
  }
  first <- sum(phi)
  second <- sum(phi^2)
  if (method == "unirep") {
    eps <- (2*second + nu*first^2)/(p*((nu + 1)*second + first^2))
    crit <- .qf_exact(alpha, q*p*eps, nu*p*eps, lower_tail = FALSE)
    theta <- sum(phi*omega)
    ratio <- (q*second + 2*sum(phi^2*omega))/(q*first + 2*theta)
    power <- stats::pf(crit, q*first/ratio, nu*first^2/second, theta/ratio,
      lower.tail = FALSE
    )
    return(list(power = power, epsilon_mb = eps))
  }
  eps <- if (test == "lower_bound") 1/p else 1
  crit <- .qf_exact(alpha, q*p*eps, nu*p*eps, lower_tail = FALSE)
  if (diff(range(phi)) <= 1e-12) {
    power <- stats::pf(crit, q*p, nu*p, ncp = sum(omega), lower.tail = FALSE)
  } else {
    # Imhof inversion of the characteristic function at zero.
    lambda <- c(phi, -q*crit/nu*phi)
    df <- rep(c(q, nu), each = p)
    ncp <- c(omega, numeric(p))
    lambda <- lambda/sqrt(sum(2*lambda^2*(df + 2*ncp)))
    integrand <- function(t) {
      lt <- outer(t, lambda)
      den <- 1 + 4*lt^2
      phase <- drop(atan(2*lt) %*% (df/2) + (lt/den) %*% ncp)
      damp <- drop(log(den) %*% (df/4) + (2*lt^2/den) %*% ncp)
      sin(phase)*exp(-damp)/t
    }
    s <- stats::integrate(integrand, 0, Inf,
      rel.tol = 1e-8, subdivisions = 500L
    )
    power <- max(0, min(1, 0.5 + s$value/pi))
  }
  list(power = power)
}

.rm_simulated_gg <- function(phi, omega, q, nu, alpha, G) {
  p <- length(phi)
  if (p > sqrt(.Machine$integer.max)) {
    .dmar_refuse_argument(
      "The covariance dimension exceeds the simulation range.",
      arg = "covariance"
    )
  }
  batch <- max(1L, floor(1e6/p^2))
  rejects <- 0
  for (first in seq(1L, G, by = batch)) {
    m <- min(batch, G - first + 1L)
    h <- numeric(m)
    for (j in seq_len(p)) h <- h + phi[j]*stats::rchisq(m, q, omega[j])
    # A singular Wishart is still well defined when residual df < p.
    E <- if (nu >= p) {
      stats::rWishart(m, nu, diag(phi, p))
    } else {
      array(replicate(m, {
        z <- matrix(stats::rnorm(nu*p), nrow = nu)
        crossprod(sweep(z, 2L, sqrt(phi), "*"))
      }), c(p, p, m))
    }
    dim(E) <- c(p*p, m)
    tr <- colSums(E[seq.int(1L, p*p, by = p + 1L), , drop = FALSE])
    eps <- tr^2/(p*colSums(E^2))
    stat <- (h/q)/(tr/nu)
    critical <- .qf_exact(alpha, q*p*eps, nu*p*eps, lower_tail = FALSE)
    rejects <- rejects + sum(stat > critical)
  }
  rejects/G
}

.design_power_size <- function(power, target, max_n, sequential = FALSE) {
  if (sequential) {
    for (n in seq.int(2L, max_n)) {
      attained <- power(n)
      if (attained >= target) return(structure(n, selected_power = attained))
    }
  } else {
    upper <- 2
    while (upper < max_n && power(upper) < target) upper <- min(2*upper, max_n)
    if (power(upper) >= target) {
      lower <- 2
      while (lower < upper) {
        mid <- floor((lower + upper)/2)
        if (power(mid) >= target) upper <- mid else lower <- mid + 1
      }
      return(lower)
    }
  }
  .dmar_refuse("The requested power was not attained through max_n_per_group.",
    "planning_target_unattained",
    max_n_per_group = max_n
  )
}

.rm_planning_covariance <- function(covariance, correlation, sd, occasions) {
  if (!is.null(covariance)) {
    if (!is.null(correlation) || !is.null(sd)) {
      .dmar_refuse_argument("Give covariance alone, or correlations with SDs.",
        arg = c(
          "true_covariance", "true_cor_matrix",
          "true_sd"
        )
      )
    }
    return(covariance)
  }
  if (!is.matrix(correlation) || !is.numeric(correlation) ||
        !identical(dim(correlation), c(occasions, occasions)) ||
        any(!is.finite(correlation)) || any(abs(diag(correlation) - 1) >
                                              1e-10) ||
        any(abs(correlation) > 1 + 1e-10) ||
        !is.numeric(sd) || !length(sd) %in% c(1L, occasions) ||
        any(!is.finite(sd)) || any(sd <= 0)) {
    .dmar_refuse_argument(
      "Supply a full correlation matrix and positive occasion SDs.",
      arg = c("true_cor_matrix", "true_sd")
    )
  }
  scales <- rep_len(sd, occasions)
  correlation*outer(scales, scales)
}
