# Tutorial 6. Experimental one-weight fit for a rank-deficient reference.
# Uses the SuSiE-IW updates in stephenslab/susieRobust at aede33f.

# Analytical nonlinear shrinkage, in descending reference eigenvalue order.
# The reference genotypes were centered, leaving n = N0 - 1 observations.
lw_eigenvalues <- function(d, N0) {
  n <- N0 - 1L
  p <- length(d)
  stopifnot(length(n) == 1L, is.finite(n), n == floor(n), n > 12,
            all(is.finite(d)), all(d >= 0), all(diff(d) <= 0))
  m <- min(n, p)
  ratio <- m / n
  x <- pmax(d[seq_len(m)], 1e-5)
  h <- n^(-1/3)
  a <- sqrt(5)
  lw <- vapply(x, function(z) {
    t <- (z - x) / (h * x)
    q <- 1 - t^2 / 5
    f <- mean(0.75 / a * pmax(q, 0) / (h * x))
    # Kernel Hilbert transform, using its limiting value at the two
    # endpoints and a series for distant eigenvalues to avoid cancellation.
    b <- -0.3 * t
    near <- abs(t) <= 50 & abs(t) != a
    b[near] <- b[near] + 0.75 / a * q[near] *
      log(abs((a - t[near]) / (a + t[near])))
    far <- abs(t) > 50
    y <- 1 / t[far]
    b[far] <- -y * (1 + y^2 * (1 + y^2 * (15/7 + y^2 * 125/21)))
    H <- mean(b / (h * x))
    z / ((1 - ratio * (1 + z * H))^2 + (pi * ratio * z * f)^2)
  }, numeric(1))
  if (p > n) {
    H0 <- (0.3 / h^2 + 0.75 / (a * h) * (1 - 1 / (5 * h^2)) *
           log((1 + a * h) / (1 - a * h))) * mean(1 / x)
    lw <- c(lw, rep(n / ((p - n) * H0), p - n))
  }
  if (any(d == 0)) lw[d == 0] <- mean(lw[d == 0])
  stopifnot(all(is.finite(lw)), all(lw > 0))
  lw
}

fit_iw_double <- function(v, R0, N, N0, R0_eigen, L = 10L,
                          eta0_init = c(100, 1000, 5000, 10000),
                          max_iter = 200L, tol = 1e-4) {
  iw <- asNamespace("susieRobust")
  if (!"eigen_bins" %in% names(formals(iw$susie_iw)))
    stop("Tutorial 6 uses stephenslab/susieRobust at aede33f.")
  p <- length(v)
  stopifnot(N > 0, L >= 1, L < p, max_iter > 1, tol > 0,
            length(eta0_init) > 0, all(eta0_init >= 1 & eta0_init <= 1e8))
  R0 <- iw$iw_piw_validate_reference_matrix(R0, p)
  ref <- iw$iw_prepare_reference_spectrum(v, R0, R0_eigen, check_R0_eigen = TRUE)
  d <- ref$eigenvalues
  d[d < 1e-9] <- 0
  if (!any(d == 0)) stop("This example expects a reference null space.")
  lw <- lw_eigenvalues(d, N0)
  L0 <- lw[which(d == 0)[1]]
  if (L0 >= 0.2) stop("The LW null estimate must be below 0.2 for this example.")

  # The package's one-weight objective uses r = x + w*(1-x). Supply
  # x = LW for this objective only. Purity is always evaluated with R0.
  target_spectrum <- list(eigenvalues = lw,
                          projected_v_squared = ref$projected_v_squared,
                          bins = list(bin = rep.int(1L, p)))
  pos <- d > 0
  U <- R0_eigen$vectors[, pos, drop = FALSE]
  U2 <- U^2
  diag_lw <- L0 + drop(U2 %*% (lw[pos] - L0))
  prior <- rep(1 / p, p)
  prior <- prior / sum(prior)

  # Optimize log(eta0) and log(g0). The lower endpoint gives pure LW.
  update_parameters <- function(effects, projected, eta, w) {
    second <- Reduce("+", lapply(effects, function(e) e$alpha * e$second_moment))
    cross <- rowSums(projected)^2 - rowSums(projected^2)
    norm2 <- iw$iw_second_moment_identity(effects)
    # E[b' R_LW b] from within-effect and between-effect terms.
    base <- sum(diag_lw * second) + sum((lw[pos] - L0) * cross) +
      L0 * (norm2 - sum(second))
    moments <- list(intercept = base, slope = norm2 - base,
                    along_v = iw$iw_second_moment_along_v(effects, v))
    target <- iw$iw_bin_target(target_spectrum, N, moments)
    evaluate <- function(par) {
      g0 <- min(0.2, max(L0, exp(par[2])))
      out <- target(exp(par[1]), (g0 - L0) / (1 - L0))
      out$gradient[2] <- out$gradient[2] * g0 / (1 - L0)
      out
    }
    opt <- optim(log(c(eta, min(0.2, L0 + w * (1 - L0)))),
                 function(x) -evaluate(x)$objective,
                 function(x) -evaluate(x)$gradient, method = "L-BFGS-B",
                 lower = log(c(1, L0)), upper = log(c(1e8, 0.2)),
                 control = list(parscale = c(1, 0.2), maxit = 140L,
                                lmm = 10L, factr = 1e4))
    out <- evaluate(opt$par)
    out$ok <- opt$convergence == 0L
    out
  }

  fit_start <- function(eta) {
    V <- rep(0.2, L)
    means <- matrix(0, p, L)
    projected <- matrix(0, ncol(U), L)
    effects <- vector("list", L)
    omega <- 1 / (eta + 1)
    # The same initial scalar IW sweep as in the simulation study.
    w <- sqrt(1e-5 * 0.2)
    g <- d + w * (1 - d)
    elbo <- numeric(max_iter)
    done <- FALSE
    for (iter in seq_len(max_iter)) {
      g0 <- g[p]
      delta <- g[pos] - g0
      diagonal <- eta * (g0 + drop(U2 %*% delta)) + N * v^2
      total <- rowSums(means)
      total_u <- rowSums(projected)
      for (l in seq_len(L)) {
        other <- total - means[, l]
        other_u <- total_u - projected[, l]
        # Multiply by U diag(g) U' using only the positive directions.
        product <- g0 * other + drop(U %*% (delta * other_u))
        e <- iw$iw_update_effect(
          mean_without_effect = other, v = v, working_diagonal = diagonal,
          N = N, prior_variance = V[l], inverse_omega_mean = omega,
          prior_weights = prior,
          contribution_from_other_effects = eta * product + N * v * sum(v * other))
        effects[[l]] <- e
        means[, l] <- e$mean
        projected[, l] <- crossprod(U, e$mean)
        total <- other + e$mean
        total_u <- other_u + projected[, l]
        V[l] <- max(sum(e$alpha * e$second_moment), 1e-12)
      }
      update <- update_parameters(effects, projected, eta, w)
      eta <- update$eta0
      w <- update$lambda
      g <- w + (1 - w) * lw
      omega <- update$inverse_omega_mean
      elbo[iter] <- update$objective + N * sum(v * rowSums(means)) +
        iw$iw_negative_effect_kl(effects, V, prior)
      if (iter > 1 && abs(elbo[iter] - elbo[iter-1]) < tol * (1 + abs(elbo[iter-1]))) {
        done <- TRUE
        break
      }
    }
    list(alpha = do.call(rbind, lapply(effects, "[[", "alpha")), V = V,
         w = w, eta0 = eta, g = g, lw = lw, elbo = elbo[seq_len(iter)],
         converged = done && update$ok)
  }

  candidates <- lapply(eta0_init, fit_start)
  ok <- which(vapply(candidates, "[[", logical(1), "converged"))
  if (!length(ok)) stop("No double-shrinkage start converged.")
  score <- vapply(candidates, function(x) tail(x$elbo, 1), numeric(1))
  fit <- candidates[[ok[which.max(score[ok])]]]
  fit$sets <- iw$iw_piw_get_cs(fit, Xcorr = R0, coverage = 0.95, min_abs_corr = 0.5)
  fit$fallback <- length(fit$sets$cs) <= 1L
  if (fit$fallback) {
    ser <- iw$iw_ser_ss(v, N, 0.2, max_iter, tol)
    fit$alpha <- ser$alpha
    fit$V <- ser$V
    fit$converged <- fit$converged && ser$converged
    fit$sets <- iw$iw_piw_get_cs(fit, Xcorr = R0, coverage = 0.95, min_abs_corr = 0.5)
  }
  fit$pip <- iw$iw_piw_get_pip(fit)
  fit
}
