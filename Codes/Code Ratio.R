# ---------- 1) Utilities ----------

expit <- function(z) 1 / (1 + exp(-z))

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

as_family_object <- function(family) {
  if (family == "logistic") return(binomial())
  if (family == "poisson")  return(poisson())
  stop("family must be 'logistic' or 'poisson'")
}

validate_mismeasured <- function() {
  if (!requireNamespace("mismeasured", quietly = TRUE)) {
    stop("Package 'mismeasured' is required. Install it with remotes::install_github('OJALAB/mismeasured').")
  }
}

safe_vcov <- function(object, method = NULL) {
  tryCatch(vcov(object, method = method), error = function(e) NULL)
}

first_existing_name <- function(candidates, available) {
  hit <- candidates[candidates %in% available]
  if (length(hit) == 0L) return(NA_character_)
  hit[1L]
}

validate_Pi <- function(Pi) {
  if (!is.matrix(Pi) || !is.numeric(Pi) || nrow(Pi) != ncol(Pi) || nrow(Pi) < 2L) {
    stop("Pi must be a numeric K x K matrix with K >= 2.")
  }
  if (any(!is.finite(Pi)) || any(Pi < 0) || any(abs(colSums(Pi) - 1) > 1e-8)) {
    stop("Pi must have non-negative finite entries with columns summing to 1 (col l+1 = P(W = . | Z = l)).")
  }
  invisible(Pi)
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

# ---------- 2) Multicategory regression estimators (via 'mismeasured') ----------

standardize_mcglm_K <- function(beta, V = NULL, K) {
  gamma_old <- vapply(seq_len(K - 1L), function(k) {
    cands <- c(paste0("gamma", k), paste0("gamma_", k), as.character(k),
               paste0("W", k), paste0("z_hat", k))
    if (K == 2L) cands <- c("gamma", cands)
    first_existing_name(cands, names(beta))
  }, character(1))
  old <- c(
    setNames(gamma_old, paste0("gamma", seq_len(K - 1L))),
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

estimate_K_misclass <- function(Z, W, K) {
  nv <- length(Z)
  B <- matrix(tabulate(W + 1L + K * Z, nbins = K * K) / nv, nrow = K, ncol = K)
  pi_z <- colSums(B)
  if (any(pi_z == 0)) {
    return(list(Pi = matrix(NA_real_, K, K), pi_z = rep(NA_real_, K)))
  }
  list(Pi = sweep(B, 2L, pi_z, "/"), pi_z = pi_z)
}

fit_ratio_glm_K <- function(Y, W, X, K, family, Pi, pi_vec, validation = NULL,
                            methods = c("naive", "sub", "cs_akn", "cs")) {
  validate_mismeasured()
  pnames <- c(paste0("gamma", seq_len(K - 1L)), "alpha0", "alpha1")
  
  coefs <- matrix(NA_real_, nrow = length(methods), ncol = length(pnames),
                  dimnames = list(methods, pnames))
  vcovs <- setNames(vector("list", length(methods)), methods)
  
  pi_z_arg <- if (K == 2L) pi_vec[2L] else pi_vec
  fit_call <- function(ms) {
    val_arg <- if (any(ms %in% c("cs", "cs_akn", "sub"))) validation else NULL
    mismeasured::mcglm(
      Y, z_hat = as.integer(W), x = X, family = as_family_object(family),
      method = ms, Pi = Pi, pi_z = pi_z_arg, K = K,
      vcov_corrected = TRUE, validation = val_arg
    )
  }
  store_fit <- function(fit, ms) {
    for (m in ms) {
      beta_m <- if (is.list(fit$coefficients)) fit$coefficients[[m]] else fit$coefficients
      std <- standardize_mcglm_K(beta_m, safe_vcov(fit, method = m), K)
      coefs[m, ] <<- std$coef[pnames]
      vcovs[[m]] <<- std$vcov[pnames, pnames, drop = FALSE]
    }
  }
  
  fit <- tryCatch(fit_call(methods), error = function(e) NULL)
  if (!is.null(fit)) {
    store_fit(fit, methods)
  } else {
    # Isolate failures per method so an error in one estimator does not drop the others
    for (m in methods) {
      fit_m <- tryCatch(fit_call(m), error = function(e) { warning(m, ": ", conditionMessage(e)); NULL })
      if (!is.null(fit_m)) store_fit(fit_m, m)
    }
  }
  
  list(coef = coefs, vcov = vcovs)
}

# ---------- 3) Enterprise-and-vacancy population & sampling ----------

simulate_ratio_K <- function(n_ent, family, alpha, gamma_vec, pi_vec, Pi,
                             vac_active_prob = 0.5, vac_alpha = c(1.3, 0.4)) {
  validate_Pi(Pi)
  K <- nrow(Pi)
  stopifnot(length(gamma_vec) == K - 1L, length(pi_vec) == K, abs(sum(pi_vec) - 1) < 1e-8)
  
  # Enterprise covariate x_k and zero-inflated Poisson vacancy counts M_k
  x_ent <- rnorm(n_ent)
  X_ent <- cbind(1, x_ent)
  active <- if (vac_active_prob < 1) rbinom(n_ent, 1L, vac_active_prob) else rep.int(1L, n_ent)
  M_ent <- integer(n_ent)
  act_idx <- which(active == 1L)
  if (length(act_idx) > 0L) {
    M_ent[act_idx] <- rpois(length(act_idx), exp(vac_alpha[1L] + vac_alpha[2L] * x_ent[act_idx]))
  }
  n_vac <- sum(M_ent)
  if (n_vac == 0L) stop("Generated population has zero vacancies.")
  
  # Expand to vacancy level V (size M = sum_k M_k)
  ent_id <- rep.int(seq_len(n_ent), M_ent)
  x1 <- x_ent[ent_id]
  X_vac <- cbind(1, x1)
  Z_vac <- findInterval(runif(n_vac), cumsum(pi_vec)[-K])
  
  # Enterprise-by-occupation vacancy counts V_ent[k, l + 1] = v_{k,l}
  V_ent <- matrix(0L, nrow = n_ent, ncol = K)
  for (l in 0:(K - 1L)) V_ent[, l + 1L] <- tabulate(ent_id[Z_vac == l], nbins = n_ent)
  
  # Vacancy outcomes Y_vac (non-informative counts) and misclassified proxy W_vac
  eta_vac <- drop(X_vac %*% alpha) + c(0, gamma_vec)[Z_vac + 1L]
  mu_vac <- mu_fun(eta_vac, family)
  Y_vac <- if (family == "logistic") rbinom(n_vac, 1L, mu_vac) else rpois(n_vac, mu_vac)
  
  W_vac <- integer(n_vac)
  for (l in 0:(K - 1L)) {
    idx_l <- which(Z_vac == l)
    if (length(idx_l) > 0L) W_vac[idx_l] <- findInterval(runif(length(idx_l)), cumsum(Pi[, l + 1L])[-K])
  }
  
  # Enterprise outcome totals Y_k = sum_{j in V_k} y_j
  Y_ent <- numeric(n_ent)
  ent_sums <- rowsum(Y_vac, ent_id, reorder = FALSE)
  Y_ent[as.integer(rownames(ent_sums))] <- as.numeric(ent_sums)
  
  list(
    enterprises = list(X = X_ent, V = V_ent, M = M_ent, Y_total = Y_ent),
    vacancies = list(Y = Y_vac, X = X_vac, Z = Z_vac, W = W_vac),
    K = K, n_ent = n_ent, n_vac = n_vac, true_mean = mean(Y_vac)
  )
}

draw_nonprob_indices_by_x <- function(x, n_nonprob, nonprob_x_ratio) {
  stopifnot(nonprob_x_ratio >= 0, nonprob_x_ratio <= 1)
  n_large <- round(n_nonprob * nonprob_x_ratio)
  n_small <- n_nonprob - n_large
  
  idx_large <- which(x > 0)
  idx_small <- which(x <= 0)
  
  if (n_large > length(idx_large) || n_small > length(idx_small)) {
    stop("Requested nonprobability sample is larger than the available X strata.")
  }
  
  c(
    idx_large[sample.int(length(idx_large), n_large)],
    idx_small[sample.int(length(idx_small), n_small)]
  )
}

# ---------- 4) Ratio point & analytical variance estimators ----------

predict_ratio_K_mean <- function(V_prob, X_prob, params, K, family = "logistic") {
  # Under SRS of enterprises, constant design weights d_k = N_E / n_P cancel out
  M_sum <- sum(V_prob)
  if (any(!is.finite(params)) || M_sum <= 0) return(NA_real_)
  
  gamma_full <- c(0, unname(params[seq_len(K - 1L)]))
  alpha <- unname(params[K:(K - 1L + ncol(X_prob))])
  Mu <- mu_fun(outer(drop(X_prob %*% alpha), gamma_full, "+"), family)
  sum(V_prob * Mu) / M_sum
}

ratio_mass_variance_K <- function(V_prob, X_prob, params, V, K, family, n_ent) {
  # Analytical variance V_{P,R} + V_{NP,R} (+ V_{V,R} via V) under SRS
  M_k <- rowSums(V_prob)
  M_sum <- sum(M_k)
  if (any(!is.finite(params)) || M_sum <= 0) return(NA_real_)
  
  n_prob <- nrow(V_prob)
  Km1 <- K - 1L
  r <- ncol(X_prob)
  gamma_full <- c(0, unname(params[seq_len(Km1)]))
  alpha <- unname(params[K:(Km1 + r)])
  Eta <- outer(drop(X_prob %*% alpha), gamma_full, "+")
  Mu <- mu_fun(Eta, family)
  Dmu <- dmu_fun(Eta, family)
  
  # Design component V_{P,R} (u_k = 0 for enterprises with M_k = 0)
  T_k <- rowSums(V_prob * Mu)
  u_hat <- T_k - (sum(T_k) / M_sum) * M_k
  Vp <- if (n_prob > 1L) (1 - n_prob / n_ent) * stats::var(u_hat) / (n_prob * mean(M_k)^2) else 0
  if (is.null(V) || any(!is.finite(V))) return(Vp)
  
  # Non-probability + validation component via vacancy-weighted gradient G_V
  W_mat <- V_prob * Dmu
  G <- c(colSums(W_mat[, -1L, drop = FALSE]), drop(crossprod(X_prob, rowSums(W_mat)))) / M_sum
  pnames <- c(paste0("gamma", seq_len(Km1)), paste0("alpha", seq_len(r) - 1L))
  Vnp <- as.numeric(t(G) %*% V[pnames, pnames, drop = FALSE] %*% G)
  max(Vp + Vnp, 0)
}

gold_ratio_variance <- function(Y_ent, M_ent, n_ent) {
  n_prob <- length(Y_ent)
  M_sum <- sum(M_ent)
  if (M_sum <= 0 || n_prob <= 1L) return(NA_real_)
  u_hat <- Y_ent - (sum(Y_ent) / M_sum) * M_ent
  (1 - n_prob / n_ent) * stats::var(u_hat) / (n_prob * mean(M_ent)^2)
}

# ---------- 5) Monte Carlo runner ----------

run_comb_ratio_K <- function(reps = 100, n_ent = 500000, n_nonprob = 10000, n_prob = 2000,
                             family = "logistic", alpha = c(-0.5, 0.7),
                             gamma_vec = c(0.6, -0.5, 1.1),
                             pi_vec = NULL, Pi,
                             vac_active_prob = 0.5, vac_alpha = c(1.3, 0.4),
                             nonprob_x_ratio = 0.7,
                             known_probs = FALSE, validation_type = c("internal", "external"),
                             val_frac = 0.1, include_gold = FALSE,
                             include_sub = TRUE, include_cs_akn = TRUE, seed = 1L) {
  validate_Pi(Pi)
  validation_type <- match.arg(validation_type)
  set.seed(seed)
  
  K <- nrow(Pi)
  if (is.null(pi_vec)) pi_vec <- rep(1 / K, K)
  
  mi_methods <- c("naive MI", if (include_sub) "sub", if (include_cs_akn) "cs_akn", "cs")
  glm_methods <- ifelse(mi_methods == "naive MI", "naive", mi_methods)
  methods <- c(if (include_gold) "gold", "naive", mi_methods)
  mean_est <- matrix(NA_real_, nrow = reps, ncol = length(methods), dimnames = list(NULL, methods))
  mean_se <- mean_est
  
  population <- simulate_ratio_K(
    n_ent = n_ent, family = family, alpha = alpha, gamma_vec = gamma_vec,
    pi_vec = pi_vec, Pi = Pi, vac_active_prob = vac_active_prob, vac_alpha = vac_alpha
  )
  ent <- population$enterprises
  vac <- population$vacancies
  truth <- population$true_mean
  
  # Per-iteration seeds keep naive/gold identical across scenarios differing only in val_frac
  iter_seeds <- sample.int(.Machine$integer.max, reps)
  
  for (b in seq_len(reps)) {
    set.seed(iter_seeds[b])
    
    prob_idx <- sample.int(n_ent, n_prob)
    nonprob_idx <- draw_nonprob_indices_by_x(vac$X[, 2], n_nonprob, nonprob_x_ratio)
    
    Y_np <- vac$Y[nonprob_idx]
    W_np <- vac$W[nonprob_idx]
    Z_np <- vac$Z[nonprob_idx]
    X_np <- vac$X[nonprob_idx, , drop = FALSE]
    
    validation <- NULL
    if (known_probs) {
      Pi_use <- Pi
      pi_use <- pi_vec
    } else {
      val_size <- min(n_nonprob, max(20L * K, floor(val_frac * n_nonprob)))
      if (validation_type == "internal") {
        idx_val <- sample.int(n_nonprob, size = val_size)
        est <- estimate_K_misclass(Z_np[idx_val], W_np[idx_val], K)
        validation <- list(z = as.integer(Z_np[idx_val]), index = idx_val)
      } else {
        ext_idx <- draw_nonprob_indices_by_x(vac$X[, 2], val_size, nonprob_x_ratio)
        est <- estimate_K_misclass(vac$Z[ext_idx], vac$W[ext_idx], K)
        validation <- list(z = as.integer(vac$Z[ext_idx]), z_hat = as.integer(vac$W[ext_idx]))
      }
      Pi_use <- est$Pi
      pi_use <- est$pi_z
    }
    
    if (include_gold) {
      M_p <- ent$M[prob_idx]
      mean_est[b, "gold"] <- if (sum(M_p) > 0) sum(ent$Y_total[prob_idx]) / sum(M_p) else NA_real_
      mean_se[b, "gold"] <- sqrt(gold_ratio_variance(ent$Y_total[prob_idx], M_p, n_ent))
    }
    mean_est[b, "naive"] <- mean(Y_np)
    mean_se[b, "naive"] <- sqrt(stats::var(Y_np) / length(Y_np))
    
    if (all(is.finite(Pi_use)) && all(is.finite(pi_use))) {
      fit <- fit_ratio_glm_K(
        Y_np, W_np, X_np, K, family,
        Pi = Pi_use, pi_vec = pi_use, validation = validation,
        methods = glm_methods
      )
      V_p <- ent$V[prob_idx, , drop = FALSE]
      X_p <- ent$X[prob_idx, , drop = FALSE]
      for (i in seq_along(mi_methods)) {
        m <- mi_methods[i]
        fm <- glm_methods[i]
        mean_est[b, m] <- predict_ratio_K_mean(V_p, X_p, fit$coef[fm, ], K, family)
        mean_se[b, m] <- sqrt(ratio_mass_variance_K(V_p, X_p, fit$coef[fm, ], fit$vcov[[fm]], K, family, n_ent))
      }
    }
  }
  
  cover <- (mean_est - 1.96 * mean_se <= truth) & (truth <= mean_est + 1.96 * mean_se)
  errors <- array(mean_est - truth, dim = c(reps, length(methods), 1L),
                  dimnames = list(NULL, methods, "error"))
  
  list(
    settings = list(
      estimator = "ratio", K = K, reps = reps, n_ent = n_ent, n_vac = population$n_vac,
      n_prob = n_prob, n_nonprob = n_nonprob, family = family,
      alpha = alpha, gamma_vec = gamma_vec, pi_vec = pi_vec, Pi = Pi,
      vac_active_prob = vac_active_prob, vac_alpha = vac_alpha,
      nonprob_x_ratio = nonprob_x_ratio,
      known_probs = known_probs, validation_type = validation_type,
      val_frac = val_frac, include_gold = include_gold,
      include_sub = include_sub, include_cs_akn = include_cs_akn, seed = seed
    ),
    true_mean = truth, mean_est = mean_est, mean_se = mean_se, cover = cover, errors = errors
  )
}

# ---------- 6) Console & LaTeX summaries ----------

ratio_summary_df <- function(mc_obj) {
  methods <- colnames(mc_obj$mean_est)
  out <- t(vapply(methods, function(m) {
    summarize_scalar_mc_with_ci(mc_obj$mean_est[, m], mc_obj$mean_se[, m], mc_obj$true_mean)
  }, numeric(7)))
  data.frame(method = rownames(out), out, row.names = NULL)
}

print_ratio_summaries <- function(mc_obj) {
  cat("\n=== Monte Carlo summary (multicategory ratio estimator) ===\n")
  print(ratio_summary_df(mc_obj), row.names = FALSE)
  invisible(NULL)
}

print_latex_ratio_summaries <- function(mc_obj, scenario = NULL, digits = 3,
                                        caption = "Multicategory ratio simulation results by scenario. Monte Carlo Bias, SE and MSE are rescaled as indicated in the column headers; coverage is the empirical coverage of nominal 95\\% confidence intervals.",
                                        label = "tab:sim-ratio-results",
                                        file = NULL, table_env = FALSE) {
  obj_name <- trimws(paste(deparse(substitute(mc_obj)), collapse = ""))
  if (is.null(scenario)) {
    hit <- regmatches(obj_name, regexec("^[A-Za-z._-]*([0-9]+)$", obj_name))[[1]]
    scenario <- if (length(hit) >= 2L) paste("Scenario", hit[2]) else "Scenario 1"
  } else if (is.numeric(scenario)) {
    scenario <- paste("Scenario", scenario[1])
  } else if (isFALSE(scenario) || is.na(scenario) || !nzchar(scenario)) {
    scenario <- NULL
  }
  
  fmt_num <- function(x) ifelse(is.na(x), "", formatC(x, format = "f", digits = digits))
  fmt_sig <- function(x) vapply(x, function(z) {
    if (is.na(z)) return("")
    dp <- if (z == 0 || abs(z) < 1) digits else max(0L, digits - floor(log10(abs(z))))
    formatC(z, format = "f", digits = dp)
  }, character(1))
  
  labels <- c(
    gold       = "$\\hat{\\bar{Y}}_{\\mathrm{R,gold}}$",
    naive      = "$\\hat{\\bar{Y}}_{\\text{na\\\"ive}}$",
    `naive MI` = "$\\hat{\\bar{Y}}_{\\text{R,na\\\"ive}}$",
    sub        = "$\\hat{\\bar{Y}}_{\\mathrm{R,sub}}$",
    cs_akn     = "$\\hat{\\bar{Y}}_{\\mathrm{R,akn}}$",
    cs         = "$\\hat{\\bar{Y}}_{\\mathrm{R,cs}}$ (proposed)"
  )
  
  tab <- ratio_summary_df(mc_obj)
  cols <- list(
    unname(labels[tab$method]),
    ifelse(is.na(tab$bias), "", paste0("$", fmt_num(1000 * tab$bias), "$")),
    fmt_num(100 * tab$mean_se),
    fmt_sig(10000 * tab$mse),
    fmt_num(tab$coverage),
    fmt_num(tab$div)
  )
  padded <- lapply(cols, function(col) paste0(col, strrep(" ", max(nchar(col)) - nchar(col))))
  rows <- vapply(seq_len(nrow(tab)), function(i) {
    paste0(paste(vapply(padded, `[[`, character(1), i), collapse = " & "), " \\\\")
  }, character(1))
  
  scenario_lines <- rows
  if (!is.null(scenario)) {
    header <- paste0("\\textbf{", scenario, "} \\quad (true value $\\bar{Y}_{\\mathcal{V}} = ",
                     fmt_num(mc_obj$true_mean), "$)")
    scenario_lines <- c(paste0("\\multicolumn{6}{c}{", header, "} \\\\"), "\\cmidrule(r){1-6}", rows)
  }
  
  lines <- if (table_env) {
    c(
      "\\begin{table}[ht!]", "\\centering", "\\small",
      if (!is.null(caption)) paste0("\\caption{", caption, "}"),
      if (!is.null(label))   paste0("\\label{", label, "}"),
      "\\begin{tabular}{lrrrrr}", "\\toprule",
      "Estimator & Bias $\\times 10^3$ & SE $\\times 10^2$ & MSE $\\times 10^4$ & Coverage & Divergence \\\\",
      "\\midrule", scenario_lines, "\\bottomrule", "\\end{tabular}", "\\end{table}"
    )
  } else {
    scenario_lines
  }
  
  tex <- paste(lines, collapse = "\n")
  if (is.null(file)) cat(tex, "\n", sep = "") else writeLines(lines, con = file)
  invisible(tex)
}

# ============================================================
Pi1 <- matrix(
  c(
    0.64, 0.10, 0.03, 0.10, 0.00,
    0.08, 0.75, 0.04, 0.10, 0.07,
    0.12, 0.10, 0.86, 0.15, 0.08,
    0.10, 0.05, 0.04, 0.60, 0.13,
    0.06, 0.00, 0.03, 0.05, 0.72
  ),
  nrow = 5, ncol = 5, byrow = T
)

mc_ratio1 <- run_comb_ratio_K(
  reps = 1000, n_ent = 500000, n_nonprob = 20000, n_prob = 5000,
  alpha = c(-1, 2.2), gamma_vec = c(0.4, -0.7, -0.8, 1.3),
  pi_vec = c(0.25, 0.15, 0.15, 0.20, 0.25), Pi = Pi1,
  known_probs = FALSE, val_frac = 0.15, validation_type = 'internal',
  include_gold = T, include_sub = T, include_cs_akn = T)


Pi2 <- matrix(
  c(
    0.84, 0.10, 0.03, 0.05, 0.03,
    0.04, 0.75, 0.04, 0.10, 0.03,
    0.06, 0.10, 0.86, 0.00, 0.04,
    0.06, 0.05, 0.04, 0.80, 0.05,
    0.00, 0.00, 0.03, 0.05, 0.85
  ),
  nrow = 5, ncol = 5, byrow = T
)

mc_ratio2 <- run_comb_ratio_K(
  reps = 1000, n_ent = 500000, n_nonprob = 20000, n_prob = 5000,
  alpha = c(-1, 2.2), gamma_vec = c(0.4, -0.7, -0.8, 1.3),
  pi_vec = c(0.25, 0.10, 0.10, 0.20, 0.35), Pi = Pi2,
  known_probs = FALSE, val_frac = 0.02, validation_type = 'internal',
  include_gold = T, include_sub = T, include_cs_akn = T)


Pi3 <- matrix(
  c(
    82.8, 3.5,  2.0,  1.1,  1.5,  0.0,  0.6,  0.0,  0.5,
    11.2, 88.2, 13.9, 10.2, 4.3,  14.3, 1.4,  0.0,  0.0,
    1.7,  4.8,  68.7, 6.0,  6.3,  0.0,  1.7,  1.9,  2.7,
    1.7,  1.6,  2.6,  71.4, 1.0,  0.0,  0.2,  1.2,  5.0,
    2.2,  1.6,  4.4,  3.0,  84.8, 0.0,  0.4,  0.4,  2.7,
    0.0,  0.0,  0.0,  0.0,  0.0,  71.4, 0.0,  0.0,  2.3,
    0.4,  0.3,  6.0,  0.0,  0.8,  0.0,  90.7, 18.2, 9.1,
    0.0,  0.0,  1.2,  1.1,  0.0,  0.0,  2.7,  77.9, 0.9,
    0.0,  0.0,  1.2,  7.2,  1.3,  14.3, 2.3,  0.4,  76.8
  ),
  nrow = 9, ncol = 9, byrow = TRUE
) / 100

mc_ratio3 <- run_comb_ratio_K(
  reps = 1000, n_ent = 500000, n_nonprob = 20000, n_prob = 5000,
  alpha = c(-0.5, 0.7), gamma_vec = c(-0.6, -0.5, 1.1, 1.5, 0.4, -0.8, 1, -0.7),
  pi_vec = c(0.08, 0.33, 0.12, 0.09, 0.10, 0.01, 0.12, 0.08, 0.07), Pi = Pi3,
  known_probs = FALSE, val_frac = 0.15, validation_type = 'internal',
  include_gold = T, include_sub = T, include_cs_akn = T)


print_ratio_summaries(mc_ratio1)
print_ratio_summaries(mc_ratio2)
print_ratio_summaries(mc_ratio3)

# print_latex_ratio_summaries(mc_ratio1, table_env = T)
# print_latex_ratio_summaries(mc_ratio2)
# print_latex_ratio_summaries(mc_ratio3)
#save(mc_ratio, mc_ratio2, mc_ratio3, file = file.path("Results", "Results_ratio.RData"))

