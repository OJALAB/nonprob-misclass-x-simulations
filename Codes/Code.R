# ---------- 1) Utilities ----------

expit <- function(z) 1/(1+exp(-z))

logit <- function(z) log(z/(1-z))

mu_fun <- function(eta, family) {
  if (family == "logistic") return(expit(eta))
  if (family == "poisson")  return(exp(eta))
  stop("family must be 'logistic' or 'poisson'")
}

dmu_fun <- function(eta, family) {
  if (family == "logistic") {
    m <- expit(eta)
    return(m * (1 - m))
  }
  if (family == "poisson") return(exp(eta))
  stop("family must be 'logistic' or 'poisson'")
}

summarize_scalar_mc_with_ci <- function(est, se, truth) {
  cover <- (est - 1.96 * se <= truth) & (truth <= est + 1.96 * se)
  c(
    truth = mean(truth, na.rm = TRUE),
    bias = mean(est - truth, na.rm = TRUE),
    sd = sd(est, na.rm = TRUE),
    mean_se = mean(se, na.rm = TRUE),
    coverage = mean(cover, na.rm = TRUE),
    mse = mean((est - truth)^2, na.rm = TRUE),
    div = mean(is.na(est))
  )
}

as_family_object <- function(family) {
  if (family == "logistic") return(binomial())
  if (family == "poisson") return(poisson())
  stop("family must be 'logistic' or 'poisson'")
}

binary_Pi <- function(p01, p10) {
  matrix(c(1 - p01, p01,
           p10, 1 - p10), nrow = 2, ncol = 2)
}

validate_mismeasured <- function() {
  if (!requireNamespace("mismeasured", quietly = TRUE)) {
    stop("Package 'mismeasured' is required. Install it with remotes::install_github('OJALAB/mismeasured').")
  }
}

safe_vcov <- function(object, method = NULL) {
  out <- tryCatch(vcov(object, method = method), error = function(e) NULL)
  if (is.null(out)) return(NULL)
  out
}

reorder_simex_binary <- function(beta, V) {
  beta_out <- c(gamma = unname(beta["1"]),
                alpha0 = unname(beta["(Intercept)"]),
                alpha1 = unname(beta["x1"]))
  V_out <- matrix(NA_real_, 3, 3, dimnames = list(names(beta_out), names(beta_out)))
  if (!is.null(V)) {
    old <- c("1", "(Intercept)", "x1")
    V_out[,] <- V[old, old, drop = FALSE]
  }
  list(coef = beta_out, vcov = V_out)
}

reorder_simex_K <- function(beta, V, K) {
  old <- c(as.character(1:(K - 1)), "(Intercept)", "x1")
  new <- c(paste0("gamma", 1:(K - 1)), "alpha0", "alpha1")
  beta_out <- setNames(as.numeric(beta[old]), new)
  V_out <- matrix(NA_real_, length(new), length(new), dimnames = list(new, new))
  if (!is.null(V)) V_out[,] <- V[old, old, drop = FALSE]
  list(coef = beta_out, vcov = V_out)
}

first_existing_name <- function(candidates, available) {
  hit <- candidates[candidates %in% available]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

standardize_mcglm_binary <- function(beta, V = NULL) {
  old <- c(
    gamma = first_existing_name(c("gamma", "1"), names(beta)),
    alpha0 = first_existing_name(c("alpha0", "(Intercept)", "Intercept"), names(beta)),
    alpha1 = first_existing_name(c("alpha1", "x1"), names(beta))
  )
  new <- names(old)
  
  beta_out <- setNames(rep(NA_real_, length(new)), new)
  ok <- !is.na(old)
  beta_out[ok] <- as.numeric(beta[old[ok]])
  
  V_out <- matrix(NA_real_, length(new), length(new), dimnames = list(new, new))
  if (!is.null(V)) {
    ok_v <- ok & old %in% rownames(V) & old %in% colnames(V)
    V_out[ok_v, ok_v] <- V[old[ok_v], old[ok_v], drop = FALSE]
  }
  
  list(coef = beta_out, vcov = V_out)
}

standardize_mcglm_K <- function(beta, V = NULL, K) {
  gamma_old <- vapply(1:(K - 1), function(k) {
    first_existing_name(c(paste0("gamma", k), paste0("gamma_", k), as.character(k)), names(beta))
  }, character(1))
  old <- c(
    setNames(gamma_old, paste0("gamma", 1:(K - 1))),
    alpha0 = first_existing_name(c("alpha0", "(Intercept)", "Intercept"), names(beta)),
    alpha1 = first_existing_name(c("alpha1", "x1"), names(beta))
  )
  new <- names(old)
  
  beta_out <- setNames(rep(NA_real_, length(new)), new)
  ok <- !is.na(old)
  beta_out[ok] <- as.numeric(beta[old[ok]])
  
  V_out <- matrix(NA_real_, length(new), length(new), dimnames = list(new, new))
  if (!is.null(V)) {
    ok_v <- ok & old %in% rownames(V) & old %in% colnames(V)
    V_out[ok_v, ok_v] <- V[old[ok_v], old[ok_v], drop = FALSE]
  }
  
  list(coef = beta_out, vcov = V_out)
}

fit_methods_binary_pkg <- function(Y, W, X, family, eta, pi_z, p01, p10,
                                   include_simex = TRUE, simex_B = 25,
                                   simex_method = "improved", simex_seed = 1, validation = NULL) {
  validate_mismeasured()
  mc <- mismeasured::mc
  
  dat <- data.frame(Y = Y, W = factor(W, levels = 0:1), x1 = X[, 2])
  methods <- c("naive", "bca", "bcm", "cs", "cs_akn", "sub")
  pnames <- c("gamma", "alpha0", "alpha1")
  
  coefs <- matrix(NA_real_, nrow = length(methods), ncol = length(pnames),
                  dimnames = list(methods, pnames))
  vcovs <- setNames(vector("list", length(methods)), methods)
  if(is.null(validation)){
    fit <- tryCatch(
      mismeasured::mcglm(Y, z_hat = W, x = X, family = as_family_object(family),
                         method = methods, eta = eta, vcov_corrected = TRUE),
      error = function(e) NULL
    )
  } else{
    fit <- mismeasured::mcglm(Y, z_hat = W, x = X, family = as_family_object(family), 
                              method = methods, vcov_corrected = TRUE, validation = validation)
  }
  if (!is.null(fit)) {
    for (m in methods) {
      std <- standardize_mcglm_binary(fit$coefficients[[m]], safe_vcov(fit, method = m))
      coefs[m, ] <- std$coef[pnames]
      vcovs[[m]] <- std$vcov[pnames, pnames, drop = FALSE]
    }
  }
  
  if (include_simex) {
    methods <- c(methods, "simex")
    coefs <- rbind(coefs, simex = setNames(rep(NA_real_, length(pnames)), pnames))
    vcovs[["simex"]] <- matrix(NA_real_, length(pnames), length(pnames), dimnames = list(pnames, pnames))
    
    fit_simex <- tryCatch(
      mismeasured::simex(Y ~ mc(W, Pi) + x1, family = as_family_object(family),
                         data = dat, method = simex_method, B = simex_B,
                         jackknife = TRUE, seed = simex_seed),
      error = function(e) NULL
    )
    if (!is.null(fit_simex)) {
      sim <- reorder_simex_binary(coef(fit_simex), safe_vcov(fit_simex))
      coefs["simex", ] <- sim$coef
      vcovs[["simex"]] <- sim$vcov
    }
  }
  
  list(coef = coefs, vcov = vcovs)
}

fit_methods_K_pkg <- function(Y, W, X, K, family, Pi, pi_vec,
                              include_simex = TRUE, simex_B = 25,
                              simex_method = "improved", simex_seed = 1) {
  validate_mismeasured()
  mc <- mismeasured::mc
  
  dat <- data.frame(Y = Y, W = factor(W, levels = 0:(K - 1)), x1 = X[, 2])
  methods <- c("naive", "bca", "ns", "cs", "cs_akn", "sub")
  pnames <- c(paste0("gamma", 1:(K - 1)), "alpha0", "alpha1")
  
  coefs <- matrix(NA_real_, nrow = length(methods), ncol = length(pnames),
                  dimnames = list(methods, pnames))
  vcovs <- setNames(vector("list", length(methods)), methods)
  
  fit <- tryCatch(
    mismeasured::mcglm(Y ~ mc(W, Pi) + x1, data = dat, family = as_family_object(family),
                       method = methods, pi_z = pi_vec, vcov_corrected = TRUE),
    error = function(e) NULL
  )
  
  if (!is.null(fit)) {
    for (m in methods) {
      std <- standardize_mcglm_K(fit$coefficients[[m]], safe_vcov(fit, method = m), K)
      coefs[m, ] <- std$coef[pnames]
      vcovs[[m]] <- std$vcov[pnames, pnames, drop = FALSE]
    }
  }
  
  if (include_simex) {
    methods <- c(methods, "simex")
    coefs <- rbind(coefs, simex = setNames(rep(NA_real_, length(pnames)), pnames))
    vcovs[["simex"]] <- matrix(NA_real_, length(pnames), length(pnames), dimnames = list(pnames, pnames))
    
    fit_simex <- tryCatch(
      mismeasured::simex(Y ~ mc(W, Pi) + x1, family = as_family_object(family),
                         data = dat, method = simex_method, B = simex_B,
                         jackknife = TRUE, seed = simex_seed),
      error = function(e) NULL
    )
    if (!is.null(fit_simex)) {
      sim <- reorder_simex_K(coef(fit_simex), safe_vcov(fit_simex), K)
      coefs["simex", ] <- sim$coef
      vcovs[["simex"]] <- sim$vcov
    }
  }
  
  list(coef = coefs, vcov = vcovs)
}

# ---------- 2) Data generators ----------

simulate_binary <- function(n, family, alpha, gamma, pi_z, impact_x_z, p01, p10, impact_x_p01, impact_x_p10) {
  # X: intercept + one covariate
  x1 <- rnorm(n)
  X  <- cbind(1, x1)
  
  rho_z <- expit(logit(pi_z) + impact_x_z * x1)
  Z  <- rbinom(n, 1, rho_z)
  
  # outcome
  eta <- drop(X %*% alpha + gamma * Z)
  mu  <- mu_fun(eta, family)
  Y   <- if (family == "logistic") rbinom(n, 1, mu) else rpois(n, mu)
  
  # misclassify Z -> W
  W <- Z
  idx0 <- which(Z == 0)
  idx1 <- which(Z == 1)
  if (length(idx0) > 0) W[idx0] <- rbinom(length(idx0), 1, expit(logit(p01) + impact_x_p01 * x1[idx0]))
  if (length(idx1) > 0) W[idx1] <- rbinom(length(idx1), 1, 1 - expit(logit(p10) + impact_x_p10 * x1[idx1]))
  
  list(Y = Y, X = X, Z = Z, W = W)
}

estimate_binary_misclass <- function(Z, W, X) {
  fit_rho <- glm(Z ~ X, family = binomial(link = "logit"))
  eta_rho_hat <- coef(fit_rho)
  
  fit_01 <- glm(W ~ X, data = data.frame(W, X)[Z == 0, ], family = binomial(link = "logit"))
  eta_01_hat <- coef(fit_01)
  
  W_inv <- 1 - W
  fit_10 <- glm(W_inv ~ X, data = data.frame(W_inv, X)[Z == 1, ], 
                family = binomial(link = "logit"))
  eta_10_hat <- coef(fit_10)
  
  p01_hat <- if (sum(Z == 0) > 0) mean(W[Z == 0] == 1) else NA_real_
  p10_hat <- if (sum(Z == 1) > 0) mean(W[Z == 1] == 0) else NA_real_
  pi_hat  <- mean(Z == 1)
  list(p01 = p01_hat, p10 = p10_hat, pi_z = pi_hat,
       eta_rho = eta_rho_hat, eta_01 = eta_01_hat, eta_10 = eta_10_hat)
}

simulate_K <- function(n, K, family, alpha, gamma_vec, pi_vec, Pi) {
  # Z takes values 0,...,K-1. Baseline category is 0.
  stopifnot(length(pi_vec) == K)
  stopifnot(length(gamma_vec) == K - 1)
  stopifnot(all(dim(Pi) == c(K, K)))
  
  # X: intercept + one covariate
  x1 <- rnorm(n)
  X  <- cbind(1, x1)
  
  # latent Z independent of X
  Z <- sample(0:(K - 1), size = n, replace = TRUE, prob = pi_vec)
  
  # outcome
  gamma_full <- c(0, gamma_vec)  # gamma_0 = 0
  eta <- drop(X %*% alpha + gamma_full[Z + 1])
  mu  <- mu_fun(eta, family)
  Y   <- if (family == "logistic") rbinom(n, 1, mu) else rpois(n, mu)
  
  # misclassify: W|Z=l ~ Multinomial(Pi[,l])
  W <- vapply(Z, function(z) sample(0:(K - 1), size = 1, prob = Pi[, z + 1]), numeric(1))
  
  list(Y = Y, X = X, Z = Z, W = W)
}

estimate_K_misclass <- function(Z, W, K) {
  # Estimates Pi_{j,l} = P(W=j|Z=l) and class prevalences pi_l = P(Z=l)
  Pi_hat <- matrix(0, nrow = K, ncol = K)
  for (l in 0:(K - 1)) {
    idx <- which(Z == l)
    if (length(idx) == 0) {
      Pi_hat[, l + 1] <- NA_real_
    } else {
      tab <- table(factor(W[idx], levels = 0:(K - 1)))
      Pi_hat[, l + 1] <- as.numeric(tab) / length(idx)
    }
  }
  pi_hat <- as.numeric(table(factor(Z, levels = 0:(K - 1)))) / length(Z)
  list(Pi = Pi_hat, pi_z = pi_hat)
}

# ---------- 3) Combining probability and nonprobability samples ----------

draw_nonprob_indices_by_x_z <- function(x, z, n_nonprob, nonprob_ratio) {
  n1 <- round(n_nonprob * nonprob_ratio^2)
  n2 <- round(n_nonprob * nonprob_ratio * (1-nonprob_ratio))
  n3 <- n_nonprob - n1 - 2*n2
  
  idx_x_large_z_large <- which(x > 0 & z == 1)
  idx_x_large_z_small <- which(x > 0 & z == 0)
  idx_x_small_z_large <- which(x <= 0 & z == 1)
  idx_x_small_z_small <- which(x <= 0 & z == 0)

  if (n1 > length(idx_x_large_z_large) || n2 > length(idx_x_large_z_small)
      || n2 > length(idx_x_small_z_large) || n3 > length(idx_x_small_z_small)) {
    stop("Requested nonprobability sample is larger than the available X strata.")
  }
  
  c(sample(idx_x_large_z_large, n1), sample(idx_x_large_z_small, n2),
    sample(idx_x_small_z_large, n2), sample(idx_x_small_z_small, n3))
}

predict_binary_true_Z_mean <- function(Z, X, params, family = "logistic") {
  gamma <- unname(params["gamma"])
  alpha <- unname(params[c("alpha0", "alpha1")])
  
  eta <- gamma * Z + drop(X %*% alpha)
  mu_fun(eta, family)
}

predict_K_true_Z_mean <- function(Z, X, params, K, family = "logistic") {
  r <- ncol(X)
  gamma_full <- c(0, unname(params[1:(K - 1)]))
  alpha <- unname(params[K:(K - 1 + r)])
  
  eta <- drop(X %*% alpha) + gamma_full[Z + 1]
  mu_fun(eta, family)
}

mass_variance_binary <- function(Z, X, params, V, family, n_population) {
  pred <- predict_binary_true_Z_mean(Z, X, params, family)
  n_prob <- length(pred)
  fpc <- 1 - n_prob / n_population
  Vp <- if (n_prob > 1) fpc * stats::var(pred) / n_prob else 0
  
  if (is.null(V) || any(!is.finite(V))) return(Vp)
  xi <- cbind(Z, X)
  colnames(xi) <- c("gamma", "alpha0", "alpha1")
  eta <- drop(xi %*% params[colnames(xi)])
  G <- colMeans(xi * dmu_fun(eta, family))
  Vnp <- as.numeric(t(G) %*% V[colnames(xi), colnames(xi), drop = FALSE] %*% G)
  max(Vp + Vnp, 0)
}

mass_variance_K <- function(Z, X, params, V, K, family, n_population) {
  pred <- predict_K_true_Z_mean(Z, X, params, K, family)
  n_prob <- length(pred)
  fpc <- 1 - n_prob / n_population
  Vp <- if (n_prob > 1) fpc * stats::var(pred) / n_prob else 0
  
  if (is.null(V) || any(!is.finite(V))) return(Vp)
  D <- sapply(1:(K - 1), function(k) as.numeric(Z == k))
  if (K - 1 == 1) D <- matrix(D, ncol = 1)
  xi <- cbind(D, X)
  colnames(xi) <- c(paste0("gamma", 1:(K - 1)), "alpha0", "alpha1")
  eta <- drop(xi %*% params[colnames(xi)])
  G <- colMeans(xi * dmu_fun(eta, family))
  Vnp <- as.numeric(t(G) %*% V[colnames(xi), colnames(xi), drop = FALSE] %*% G)
  max(Vp + Vnp, 0)
}

gold_mean_variance <- function(Y_sample, n_population) {
  n_prob <- length(Y_sample)
  fpc <- 1 - n_prob / n_population
  if (n_prob > 1) fpc * stats::var(Y_sample) / n_prob else 0
}

naive_nonprob_mean_variance <- function(Y_sample) {
  n_sample <- length(Y_sample)
  if (n_sample > 1) stats::var(Y_sample) / n_sample else 0
}

run_comb_binary <- function(reps = 100, n = 100000, n_nonprob = 10000, n_prob = 2000, nonprob_ratio = 0.7,
                            family = 'logistic', alpha = c(-0.5, 0.7), gamma = 0.8,
                            pi_z = 0.4, impact_x = 0, p01 = 0.1, p10 = 0.15, impact_x_p01 = 0, impact_x_p10 = 0,
                            known_probs = FALSE, val_frac = 0.1,
                            include_simex = TRUE, simex_B = 25,
                            simex_method = "improved", seed = 1){
  set.seed(seed)
  
  # store estimates: array reps x methods x p
  methods <- c("gold", "naive", "naive MI", "bca", "ns", "cs", "cs_akn", "sub")
  if (include_simex) methods <- c(methods, "simex")
  mean_est <- matrix(NA_real_, nrow = reps, ncol = length(methods),
                     dimnames = list(NULL, methods))
  mean_se <- mean_est
  
  population <- simulate_binary(n, family, alpha, gamma, pi_z, impact_x, p01, p10, impact_x_p01, impact_x_p10)
  truth <- mean(population$Y)
  
  for (b in 1:reps) {
    prob_idx <- sample.int(n, n_prob)
    nonprob_idx <- draw_nonprob_indices_by_x_z(population$X[, 2], population$Z, n_nonprob, nonprob_ratio)
    # Choose correction parameters.
    if (known_probs) {
      validation <- NULL
    } else {
      val_size <- min(length(nonprob_idx), max(50, floor(val_frac * length(nonprob_idx))))
      idx_val <- sample(n_nonprob, size = val_size)
      # est <- estimate_binary_misclass(population$Z[nonprob_idx][idx_val],
      #                                 population$W[nonprob_idx][idx_val], population$X[nonprob_idx][idx_val])
      # p01_use <- est$p01; p10_use <- est$p10; pi_use <- est$pi_z
      validation <- list(z = population$Z[nonprob_idx][idx_val], index = idx_val)
      # idx_val <- sample(n, size = val_size)
      # est <- estimate_binary_misclass(population$Z[idx_val], population$W[idx_val])
      # p01_use <- est$p01; p10_use <- est$p10; pi_use <- est$pi_z
      # validation <- list(z = population$Z[idx_val], z_hat = population$W[idx_val])
    }
    
    fit <- fit_methods_binary_pkg(population$Y[nonprob_idx],
                                  population$W[nonprob_idx],
                                  population$X[nonprob_idx, , drop = FALSE],
                                  family, pi_z = pi_z, p01= p01, p10 = p10,
                                  include_simex = include_simex, simex_B = simex_B,
                                  simex_method = simex_method, simex_seed = seed + b, validation = validation)
    
    for (i in methods) {
      if (i == "gold") {
        mean_est[b, i] <- mean(population$Y[prob_idx])
        mean_se[b, i] <- sqrt(gold_mean_variance(population$Y[prob_idx], n))
      } else if (i == "naive") {
        mean_est[b, i] <- mean(population$Y[nonprob_idx])
        mean_se[b, i] <- sqrt(naive_nonprob_mean_variance(population$Y[nonprob_idx]))
      } else {
        fit_method <- if (i == "naive MI") "naive" else if (i == 'ns') "bcm" else i
        params <- fit$coef[fit_method, ]
        mean_est[b, i] <- mean(predict_binary_true_Z_mean(population$Z[prob_idx],
                                                          population$X[prob_idx, , drop = FALSE],
                                                          params, family))
        mean_se[b, i] <- sqrt(mass_variance_binary(population$Z[prob_idx],
                                                   population$X[prob_idx, , drop = FALSE],
                                                   params, fit$vcov[[fit_method]], family, n))
      }
    }
  }
  
  cover <- (mean_est - 1.96 * mean_se <= truth) & (truth <= mean_est + 1.96 * mean_se)
  errors <- array(mean_est - truth, dim = c(reps, length(methods), 1),
                  dimnames = list(NULL, methods, "error"))
  
  # Return raw and summaries
  list(
    settings = list(reps = reps, n = n, n_prob = n_prob, n_nonprob = n_nonprob, family = family,
                    alpha = alpha, gamma = gamma, pi_z = pi_z, p01 = p01, p10 = p10,
                    nonprob_ratio = nonprob_ratio, known_probs = known_probs, val_frac = val_frac,
                    include_simex = include_simex, simex_B = simex_B,
                    simex_method = simex_method),
    true_mean = truth,
    mean_est = mean_est,
    mean_se = mean_se,
    cover = cover,
    errors  = errors
  )
}

run_comb_K <- function(reps = 100, n = 100000, n_nonprob = 10000, n_prob = 2000, nonprob_ratio = 0.7,
                       K = 3, family = "logistic",
                       alpha = c(-0.3, 0.5), gamma_vec = c(0.7, -0.4),
                       pi_vec = NULL, Pi = NULL,
                       known_probs = FALSE, val_frac = 0.1,
                       include_simex = TRUE, simex_B = 25,
                       simex_method = "improved", seed = 1) {
  set.seed(seed)
  
  if (is.null(pi_vec)) pi_vec <- rep(1 / K, K)
  
  if (is.null(Pi)) {
    p <- 0.20
    Pi <- matrix(p / (K - 1), nrow = K, ncol = K)
    diag(Pi) <- 1 - p
  }
  
  stopifnot(length(gamma_vec) == K - 1)
  stopifnot(length(pi_vec) == K)
  stopifnot(all(dim(Pi) == c(K, K)))
  
  methods <- c("gold", "naive", "naive MI", "bca", "ns", "cs", "cs_akn")
  if (include_simex) methods <- c(methods, "simex")
  mean_est <- matrix(NA_real_, nrow = reps, ncol = length(methods),
                     dimnames = list(NULL, methods))
  mean_se <- mean_est
  
  population <- simulate_K(n, K, family, alpha, gamma_vec, pi_vec, Pi)
  truth <- mean(population$Y)
  
  for (b in 1:reps) {
    prob_idx <- sample.int(n, n_prob)
    nonprob_idx <- draw_nonprob_indices_by_x_z(population$X[, 2], population$Z, n_nonprob, nonprob_ratio)
    
    if (known_probs) {
      Pi_use <- Pi
      pi_use <- pi_vec
    } else {
      val_size <- min(length(nonprob_idx), max(80, floor(val_frac * length(nonprob_idx))))
      idx_val <- sample(nonprob_idx, size = val_size)
      est <- estimate_K_misclass(population$Z[idx_val], population$W[idx_val], K)
      Pi_use <- est$Pi
      pi_use <- est$pi_z
    }
    
    if (any(!is.finite(Pi_use)) || any(!is.finite(pi_use))) next
    
    fit <- fit_methods_K_pkg(population$Y[nonprob_idx],
                             population$W[nonprob_idx],
                             population$X[nonprob_idx, , drop = FALSE],
                             K, family, Pi_use, pi_use,
                             include_simex = include_simex, simex_B = simex_B,
                             simex_method = simex_method, simex_seed = seed + b)
    
    for (i in methods) {
      if (i == "gold") {
        mean_est[b, i] <- mean(population$Y[prob_idx])
        mean_se[b, i] <- sqrt(gold_mean_variance(population$Y[prob_idx], n))
      } else if (i == "naive") {
        mean_est[b, i] <- mean(population$Y[nonprob_idx])
        mean_se[b, i] <- sqrt(naive_nonprob_mean_variance(population$Y[nonprob_idx]))
      } else {
        fit_method <- if (i == "naive MI") "naive" else if (i == "ns") "bcm" else i
        params <- fit$coef[fit_method, ]
        mean_est[b, i] <- mean(predict_K_true_Z_mean(population$Z[prob_idx],
                                                     population$X[prob_idx, , drop = FALSE],
                                                     params, K, family))
        mean_se[b, i] <- sqrt(mass_variance_K(population$Z[prob_idx],
                                              population$X[prob_idx, , drop = FALSE],
                                              params, fit$vcov[[fit_method]], K, family, n))
      }
    }
  }
  
  cover <- (mean_est - 1.96 * mean_se <= truth) & (truth <= mean_est + 1.96 * mean_se)
  errors <- array(mean_est - truth, dim = c(reps, length(methods), 1),
                  dimnames = list(NULL, methods, "error"))
  
  list(
    settings = list(reps = reps, n = n, n_prob = n_prob, n_nonprob = n_nonprob, K = K,
                    family = family, alpha = alpha, gamma_vec = gamma_vec, pi_vec = pi_vec,
                    Pi = Pi, nonprob_ratio = nonprob_ratio, known_probs = known_probs,
                    val_frac = val_frac, include_simex = include_simex,
                    simex_B = simex_B, simex_method = simex_method),
    true_mean = truth,
    mean_est = mean_est,
    mean_se = mean_se,
    cover = cover,
    errors = errors
  )
}

print_comb_method_summaries <- function(mc_obj) {
  methods <- if (!is.null(mc_obj$mean_est)) colnames(mc_obj$mean_est) else dimnames(mc_obj$errors)[[2]]
  
  cat("\n=== Monte Carlo summary ===\n")
  #print(mc_obj$settings)
  
  if (!is.null(mc_obj$mean_est) && !is.null(mc_obj$mean_se)) {
    out <- t(vapply(methods, function(m) {
      summarize_scalar_mc_with_ci(mc_obj$mean_est[, m], mc_obj$mean_se[, m], mc_obj$true_mean)
    }, numeric(7)))
    out <- data.frame(method = rownames(out), out, row.names = NULL)
    print(out, row.names = FALSE)
    return(invisible(NULL))
  }
  
  errors <- matrix(mc_obj$errors, ncol = length(methods))
  bias <- colMeans(errors, na.rm = TRUE)
  sd   <- apply(errors, 2, sd, na.rm = TRUE)
  mse  <- colMeans(errors^2, na.rm = TRUE)
  div <- colSums(is.na(errors))
  
  print(data.frame(method = methods, bias = bias, sd = sd, mse = mse, div = div), row.names = F)
  invisible(NULL)
}

# ---------- 4) Convenience: LaTeX tables ----------

latex_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("\\\\", "\\\\textbackslash{}", x)
  x <- gsub("([#$%&_{}])", "\\\\\\1", x, perl = TRUE)
  x
}

format_latex_number <- function(x, digits = 3) {
  ifelse(is.na(x), "", formatC(x, format = "f", digits = digits))
}

format_latex_signif <- function(x, digits = 3) {
  vapply(x, function(z) {
    if (is.na(z)) return("")
    if (z == 0) return(formatC(0, format = "f", digits = digits))
    decimal_places <- if (abs(z) < 1) digits else max(0, digits - floor(log10(abs(z))))
    formatC(z, format = "f", digits = decimal_places)
  }, character(1))
}

latex_param_label <- function(x) {
  x <- as.character(x)
  out <- x
  
  out[x == "gamma"] <- "$\\gamma$"
  out[x == "alpha"] <- "$\\alpha$"
  
  gamma_idx <- grepl("^gamma[0-9]+$", x)
  out[gamma_idx] <- paste0("$\\gamma_{", sub("^gamma", "", x[gamma_idx]), "}$")
  
  alpha_idx <- grepl("^alpha[0-9]+$", x)
  out[alpha_idx] <- paste0("$\\alpha_{", sub("^alpha", "", x[alpha_idx]), "}$")
  
  out
}

format_latex_cell <- function(x, digits = 3, colname = NULL) {
  if (!is.null(colname) && colname == "param") return(latex_param_label(x))
  if (!is.null(colname) && colname == "mse") return(format_latex_signif(1000 * x, digits))
  if (!is.null(colname) && colname %in% c("truth", "bias")) {
    return(ifelse(is.na(x), "", paste0("$", format_latex_number(x, digits), "$")))
  }
  if (is.numeric(x)) return(format_latex_number(x, digits))
  latex_escape(x)
}

latex_header_label <- function(x) {
  if (x == "mse") return("MSE $\\times 10^3$")
  latex_escape(x)
}

latex_mass_method_label <- function(x, method_labels = NULL) {
  default_labels <- c(
    gold = "$\\hat{\\bar{Y}}_{\\mathrm{gold}}$",
    naive = "$\\hat{\\bar{Y}}_{\\text{na\\\"ive}}$",
    `naive MI` = "$\\hat{\\bar{Y}}_{\\text{MI,na\\\"ive}}$",
    bca = "$\\hat{\\bar{Y}}_{\\mathrm{MI,bca}}$",
    ns = "$\\hat{\\bar{Y}}_{\\mathrm{MI,bcm}}$",
    bcm = "$\\hat{\\bar{Y}}_{\\mathrm{MI,bcm}}$",
    cs_akn = "$\\hat{\\bar{Y}}_{\\mathrm{MI,akn}}$",
    cs = "$\\hat{\\bar{Y}}_{\\mathrm{MI,cs}}$ (proposed)",
    sub = "$\\hat{\\bar{Y}}_{\\mathrm{MI,sub}}$",
    simex = "$\\hat{\\bar{Y}}_{\\mathrm{MI,simex}}$"
  )
  if (!is.null(method_labels)) {
    default_labels[names(method_labels)] <- method_labels
  }
  
  vapply(as.character(x), function(m) {
    if (m %in% names(default_labels)) return(unname(default_labels[m]))
    paste0("$\\hat{\\bar{Y}}_{\\mathrm{MI,", latex_escape(m), "}}$")
  }, character(1), USE.NAMES = FALSE)
}

format_latex_mass_cell <- function(x, digits = 3, colname = NULL, method_labels = NULL) {
  if (!is.null(colname) && colname == "method") {
    return(latex_mass_method_label(x, method_labels = method_labels))
  }
  if (!is.null(colname) && colname == "bias") {
    return(ifelse(is.na(x), "", paste0("$", format_latex_number(1000 * x, digits), "$")))
  }
  if (!is.null(colname) && colname %in% c("sd", "mean_se")) return(format_latex_number(100 * x, digits))
  if (!is.null(colname) && colname == "mse") return(format_latex_signif(10000 * x, digits))
  format_latex_cell(x, digits = digits, colname = colname)
}

latex_mass_header_label <- function(x) {
  if (x == "method") return("Estimator")
  if (x == "bias") return("Bias $\\times 10^3$")
  if (x == "sd") return("SD $\\times 10^2$")
  if (x == "mean_se") return("SE $\\times 10^2$")
  if (x == "mse") return("MSE $\\times 10^4$")
  if (x == "coverage") return("Coverage")
  if (x == "div") return("Divergence")
  latex_header_label(x)
}

infer_scenario_label <- function(scenario, expr_text = "") {
  if (isFALSE(scenario) || (length(scenario) == 1L && is.na(scenario))) return(NULL)
  if (is.null(scenario)) {
    txt <- trimws(expr_text)
    m <- regexec("^[A-Za-z._-]*([0-9]+)$", txt)
    hit <- regmatches(txt, m)[[1]]
    if (length(hit) >= 2L) return(paste("Scenario", hit[2]))
    return("Scenario 1")
  }
  if (is.numeric(scenario)) return(paste("Scenario", scenario[1]))
  s <- as.character(scenario)[1]
  if (!nzchar(s)) return(NULL)
  s
}

format_latex_rows <- function(formatted) {
  if (nrow(formatted) == 0L) return(character())
  padded <- lapply(formatted, function(col) {
    col <- as.character(col)
    col[is.na(col)] <- ""
    w <- max(nchar(col), 0L)
    paste0(col, strrep(" ", pmax(0L, w - nchar(col))))
  })
  vapply(seq_len(nrow(formatted)), function(i) {
    paste0(paste(vapply(padded, `[[`, character(1), i), collapse = " & "), " \\\\")
  }, character(1))
}

mass_summary_df <- function(mc_obj) {
  methods <- if (!is.null(mc_obj$mean_est)) colnames(mc_obj$mean_est) else dimnames(mc_obj$errors)[[2]]
  
  if (!is.null(mc_obj$mean_est) && !is.null(mc_obj$mean_se)) {
    out <- t(vapply(methods, function(m) {
      summarize_scalar_mc_with_ci(mc_obj$mean_est[, m], mc_obj$mean_se[, m], mc_obj$true_mean)
    }, numeric(7)))
    return(data.frame(method = rownames(out), out, row.names = NULL))
  }
  
  errors <- matrix(mc_obj$errors, ncol = length(methods))
  data.frame(
    method = methods,
    bias = colMeans(errors, na.rm = TRUE),
    sd = apply(errors, 2, sd, na.rm = TRUE),
    mse = colMeans(errors^2, na.rm = TRUE),
    row.names = NULL
  )
}

latex_table_from_df <- function(tab, caption = NULL, label = NULL, digits = 3,
                                align = NULL, table_env = TRUE,
                                cell_formatter = format_latex_cell,
                                header_formatter = latex_header_label) {
  if (is.null(align)) {
    align <- paste0("l", paste(rep("r", ncol(tab) - 1), collapse = ""))
  }
  
  formatted <- as.data.frame(setNames(lapply(names(tab), function(nm) {
    cell_formatter(tab[[nm]], digits = digits, colname = nm)
  }), names(tab)), stringsAsFactors = FALSE)
  names(formatted) <- vapply(names(tab), header_formatter, character(1))
  
  lines <- character()
  if (table_env) {
    lines <- c(lines, "\\begin{table}[!ht]", "\\centering")
    if (!is.null(caption)) lines <- c(lines, paste0("\\caption{", latex_escape(caption), "}"))
    if (!is.null(label)) lines <- c(lines, paste0("\\label{", latex_escape(label), "}"))
  }
  
  lines <- c(lines, paste0("\\begin{tabular}{", align, "}"))
  lines <- c(lines, "\\hline")
  lines <- c(lines, paste(names(formatted), collapse = " & "))
  lines <- c(lines, "\\\\")
  lines <- c(lines, "\\hline")
  
  for (i in seq_len(nrow(formatted))) {
    lines <- c(lines, paste(as.character(formatted[i, ]), collapse = " & "))
    lines <- c(lines, "\\\\")
  }
  
  lines <- c(lines, "\\hline", "\\end{tabular}")
  if (table_env) lines <- c(lines, "\\end{table}")
  
  paste(lines, collapse = "\n")
}

print_latex_summaries <- function(mc_obj,
                                  scenario = NULL,
                                  digits = 3,
                                  methods = NULL,
                                  method_order = c("gold", "naive", "naive MI", "bca", "ns", "bcm", "cs_akn", "cs", "sub", "simex"),
                                  method_labels = NULL,
                                  caption = "Simulation results by scenario. Monte Carlo Bias, SE and MSE are rescaled as indicated in the column headers; coverage is the empirical coverage of nominal 95\\% confidence intervals.",
                                  label = "tab:sim-results",
                                  file = NULL,
                                  table_env = FALSE) {
  obj_expr <- paste(deparse(substitute(mc_obj)), collapse = "")
  scenario_label <- infer_scenario_label(scenario, obj_expr)
  
  tab <- mass_summary_df(mc_obj)
  truth_val <- if (!is.null(mc_obj$true_mean)) {
    mc_obj$true_mean
  } else if ("truth" %in% names(tab)) {
    tab$truth[1]
  } else {
    NULL
  }
  
  if (!is.null(methods)) {
    keep <- methods[methods %in% tab$method]
    tab <- tab[match(keep, tab$method), , drop = FALSE]
  } else if (!is.null(method_order)) {
    ordered <- c(method_order[method_order %in% tab$method],
                 setdiff(tab$method, method_order))
    tab <- tab[match(ordered, tab$method), , drop = FALSE]
  }
  
  cols <- if ("mean_se" %in% names(tab)) {
    c("method", "bias", "mean_se", "mse", "coverage", "div")
  } else {
    c("method", "bias", "sd", "mse")
  }
  cols <- cols[cols %in% names(tab)]
  tab <- tab[, cols, drop = FALSE]
  
  formatted <- as.data.frame(setNames(lapply(names(tab), function(nm) {
    format_latex_mass_cell(tab[[nm]], digits = digits, colname = nm,
                           method_labels = method_labels)
  }), names(tab)), stringsAsFactors = FALSE)
  
  ncol_tab <- ncol(formatted)
  scenario_lines <- character()
  if (!is.null(scenario_label)) {
    header_text <- paste0("\\textbf{", scenario_label, "}")
    if (!is.null(truth_val) && length(truth_val) > 0L && is.finite(truth_val[1])) {
      header_text <- paste0(header_text, " \\quad (true value $\\bar{Y} = ",
                            format_latex_number(truth_val[1], digits), "$)")
    }
    scenario_lines <- c(
      paste0("\\multicolumn{", ncol_tab, "}{c}{", header_text, "} \\\\"),
      paste0("\\cmidrule(r){1-", ncol_tab, "}")
    )
  }
  scenario_lines <- c(scenario_lines, format_latex_rows(formatted))
  
  if (table_env) {
    align <- paste0("l", paste(rep("r", ncol_tab - 1L), collapse = ""))
    headers <- vapply(names(tab), latex_mass_header_label, character(1))
    lines <- c("\\begin{table}[ht!]", "\\centering", "\\small")
    if (!is.null(caption)) lines <- c(lines, paste0("\\caption{", caption, "}"))
    if (!is.null(label)) lines <- c(lines, paste0("\\label{", label, "}"))
    lines <- c(
      lines,
      paste0("\\begin{tabular}{", align, "}"),
      "\\toprule",
      paste0(paste(headers, collapse = " & "), " \\\\"),
      "\\midrule",
      scenario_lines,
      "\\bottomrule",
      "\\end{tabular}",
      "\\end{table}"
    )
  } else {
    lines <- scenario_lines
  }
  
  tex <- paste(lines, collapse = "\n")
  if (is.null(file)) {
    cat(tex, "\n", sep = "")
  } else {
    writeLines(lines, con = file)
  }
  invisible(tex)
}



# ============================================================
# Simulations:
# mc1 <- run_comb_binary(reps = 1000, n = 1000000, n_nonprob = 10000, n_prob = 2000, impact_x = 0.2, include_simex = F,
#                        p01 = 0.15, p10 = 0.1, known_probs = F, val_frac = 0.1)
# mc2 <- run_comb_binary(reps = 1000, n = 1000000, n_nonprob = 10000, n_prob = 2000, impact_x = 0.2, include_simex = F,
#                        p01 = 0.2, p10 = 0.15, impact_x_p10 = 0.1, known_probs = FALSE, val_frac = 0.02)
# mc3 <- run_comb_binary(reps = 1000, n = 1000000, n_nonprob = 10000, n_prob = 2000, impact_x = 0.2, include_simex = F,
#                        gamma = 1.3, alpha = c(-1, 1.5),
#                        p01 = 0.4, p10 = 0.3, impact_x_p10 = 0.3, known_probs = F, val_frac = 0.1)
# print_comb_method_summaries(mc1)
# print_comb_method_summaries(mc2)
# print_comb_method_summaries(mc3)
# print_latex_summaries(mc1)
# print_latex_summaries(mc2)
# print_latex_summaries(mc3)
