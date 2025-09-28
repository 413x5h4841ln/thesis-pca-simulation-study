# ============================================================
# HDLSS PCA Monte Carlo — CDM vs Naive
# Extensions: (1) spectra variants, (2) random rotations, (3) proportional growth
# All CDM calls use the official function from Aoshima-Lab (HDLSS-Tools).
# ============================================================

suppressPackageStartupMessages({
  if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
  library(ggplot2)
})

# ---------- Load official CDM() ----------
if (!exists("CDM")) {
  cdm_url <- "https://raw.githubusercontent.com/Aoshima-Lab/HDLSS-Tools/main/CDM/CDM.r"
  tryCatch(source(cdm_url),
           error = function(e) stop("Failed to source CDM.r from GitHub: ", conditionMessage(e)))
}

# ---------- Utilities ----------
normalize_trace <- function(lam, target_sum) lam * (target_sum / sum(lam))

rand_orth <- function(d) {
  M <- matrix(rnorm(d * d), d, d)
  qrM <- qr(M)
  Q <- qr.Q(qrM)
  # ensure det(Q)=+1 (proper rotation)
  R <- qr.R(qrM)
  s <- sign(diag(R)); s[s == 0] <- 1
  Q %*% diag(s, d, d)
}

# ---------- Spectra generators ----------
lam_weak_spikes <- function(d, normalize = FALSE) {
  lam <- rep(1, d); lam[1] <- d^(2/3); lam[2] <- d^(1/3)
  if (normalize) normalize_trace(lam, target_sum = d) else lam
}

lam_strong_spikes <- function(d, normalize = FALSE) {
  lam <- rep(1, d); lam[1] <- d; lam[2] <- sqrt(d)
  if (normalize) normalize_trace(lam, target_sum = d) else lam
}

lam_many_spikes <- function(d, r = 10, spike = sqrt(d), normalize = FALSE) {
  lam <- rep(1, d); lam[seq_len(min(r, d))] <- spike
  if (normalize) normalize_trace(lam, target_sum = d) else lam
}

lam_power_decay <- function(d, alpha = 1.0, normalize = FALSE) {
  j <- seq_len(d); lam <- j^(-alpha)
  if (normalize) normalize_trace(lam, target_sum = d) else lam
}

lam_exp_decay <- function(d, rho = 0.97, normalize = FALSE) {
  j <- 0:(d - 1); lam <- rho^j
  if (normalize) normalize_trace(lam, target_sum = d) else lam
}

# ---------- Data generators (Gaussian / Student-t) ----------
gen_gaussian <- function(d, n, lam, H = NULL) {
  Z <- matrix(rnorm(d * n), d, n)
  if (is.null(H)) {
    X <- sweep(Z, 1, sqrt(lam), "*")     # diag(sqrt(lam)) %*% Z
  } else {
    A <- H %*% diag(sqrt(lam), d, d)
    X <- A %*% Z
  }
  X
}

gen_t <- function(d, n, lam, nu = 15, H = NULL) {
  Z <- matrix(rnorm(d * n), d, n)
  if (is.null(H)) {
    Z <- sweep(Z, 1, sqrt(lam), "*")
  } else {
    A <- H %*% diag(sqrt(lam), d, d)
    Z <- A %*% Z
  }
  s <- rchisq(n, df = nu)
  scales <- sqrt((nu - 2) / s)           # keeps Cov = Σ for nu>2
  Z %*% diag(scales, n, n)
}

# ---------- Estimators ----------
eig_naive <- function(X) {
  n <- ncol(X)
  sort(eigen(crossprod(X) / n, symmetric = TRUE, only.values = TRUE)$values,
       decreasing = TRUE)
}

eig_cdm_official <- function(X, k = 2, random_split = FALSE) {
  # Uses CDM() from HDLSS-Tools; returns the top-k 'values' (singular values)
  rr <- CDM(X, r = k, random = if (random_split) 'True' else 'False')
  as.numeric(rr$values[seq_len(min(k, length(rr$values)))])
}

# ---------- One replication ----------
one_rep_general <- function(d, n, lam, dist = c("gaussian", "t"),
                            nu = 15, H = NULL, k = 2, random_split = FALSE) {
  dist <- match.arg(dist)
  X <- switch(dist,
              gaussian = gen_gaussian(d, n, lam, H),
              t        = gen_t(d, n, lam, nu, H))
  # Safety: if CDM cannot return k components due to small n2-1, reduce k
  n1 <- ceiling(n / 2); n2 <- n - n1
  k_eff <- min(k, n2 - 1, d)
  naive <- eig_naive(X)[seq_len(k_eff)] / lam[seq_len(k_eff)]
  cdm   <- eig_cdm_official(X, k = k_eff, random_split = random_split) / lam[seq_len(k_eff)]
  list(naive = naive, cdm = cdm, k_eff = k_eff)
}

agg_ratios <- function(ratios_mat) {
  list(mean = colMeans(ratios_mat),
       var  = apply(ratios_mat, 2, var))
}

# ---------- Original studies (now calling official CDM) ----------
run_sim_gaussian <- function(d = 1600,
                             ns = seq(20, 100, by = 20),
                             R = 1000, seed = 1, k = 2,
                             normalize = FALSE,
                             lam_fun = lam_weak_spikes,
                             rotate = c("none", "random_fixed"),
                             random_split = FALSE) {
  set.seed(seed)
  rotate <- match.arg(rotate)
  out <- lapply(ns, function(n) {
    lam <- lam_fun(d, normalize = normalize)
    H <- if (rotate == "random_fixed") rand_orth(d) else NULL
    rr_naive <- matrix(NA_real_, nrow = R, ncol = k)
    rr_cdm   <- matrix(NA_real_, nrow = R, ncol = k)
    for (r in seq_len(R)) {
      # If you want new orientation per replication, swap H <- rand_orth(d) here.
      rep_res <- one_rep_general(d, n, lam, dist = "gaussian", H = H,
                                 k = k, random_split = random_split)
      ke <- rep_res$k_eff
      rr_naive[r, seq_len(ke)] <- rep_res$naive
      rr_cdm[r,   seq_len(ke)] <- rep_res$cdm
    }
    A <- agg_ratios(rr_naive[, seq_len(min(k, n/2 - 1, d)), drop = FALSE])
    B <- agg_ratios(rr_cdm[,   seq_len(min(k, n/2 - 1, d)), drop = FALSE])
    data.frame(
      design = "Gaussian",
      rotate = rotate,
      spectrum = deparse(substitute(lam_fun)),
      normalize = normalize,
      n = n, d = d, j = factor(seq_len(ncol(rr_cdm))),
      mean_naive = A$mean, mean_cdm = B$mean,
      var_naive = A$var,   var_cdm  = B$var
    )
  })
  do.call(rbind, out)
}

run_sim_t <- function(ds = seq(1000, 2000, by = 200),
                      n = 60, nu = 15, R = 1000, seed = 2, k = 2,
                      normalize = FALSE,
                      lam_fun = lam_weak_spikes,
                      rotate = c("none", "random_fixed"),
                      random_split = FALSE) {
  set.seed(seed)
  rotate <- match.arg(rotate)
  out <- lapply(ds, function(d) {
    lam <- lam_fun(d, normalize = normalize)
    H <- if (rotate == "random_fixed") rand_orth(d) else NULL
    rr_naive <- matrix(NA_real_, nrow = R, ncol = k)
    rr_cdm   <- matrix(NA_real_, nrow = R, ncol = k)
    for (r in seq_len(R)) {
      rep_res <- one_rep_general(d, n, lam, dist = "t", nu = nu, H = H,
                                 k = k, random_split = random_split)
      ke <- rep_res$k_eff
      rr_naive[r, seq_len(ke)] <- rep_res$naive
      rr_cdm[r,   seq_len(ke)] <- rep_res$cdm
    }
    A <- agg_ratios(rr_naive[, seq_len(min(k, n/2 - 1, d)), drop = FALSE])
    B <- agg_ratios(rr_cdm[,   seq_len(min(k, n/2 - 1, d)), drop = FALSE])
    data.frame(
      design = "t15",
      rotate = rotate,
      spectrum = deparse(substitute(lam_fun)),
      normalize = normalize,
      n = n, d = d, j = factor(seq_len(ncol(rr_cdm))),
      mean_naive = A$mean, mean_cdm = B$mean
    )
  })
  do.call(rbind, out)
}

# ---------- NEW: Spectrum variants (Extension 1) ----------
# Example wrapper to compare multiple spectra under one (d, n)
run_sim_spectrum_variants <- function(d = 1600, ns = c(20, 40, 60, 80, 100),
                                      R = 500, k = 2, normalize = TRUE,
                                      spectra = list(
                                        weak   = lam_weak_spikes,
                                        strong = lam_strong_spikes,
                                        many5  = function(d, normalize) lam_many_spikes(d, r = 5,  spike = sqrt(d), normalize = normalize),
                                        many10 = function(d, normalize) lam_many_spikes(d, r = 10, spike = sqrt(d), normalize = normalize),
                                        pdec   = function(d, normalize) lam_power_decay(d, alpha = 1.0, normalize = normalize),
                                        edec   = function(d, normalize) lam_exp_decay(d,  rho = 0.97, normalize = normalize)
                                      ),
                                      rotate = "none",
                                      random_split = FALSE,
                                      seed = 123) {
  set.seed(seed)
  do.call(rbind, lapply(names(spectra), function(name) {
    f <- spectra[[name]]
    res <- run_sim_gaussian(d = d, ns = ns, R = R, k = k,
                            normalize = normalize, lam_fun = f,
                            rotate = rotate, random_split = random_split, seed = seed)
    res$spec_name <- name
    res
  }))
}

# ---------- NEW: Rotation study (Extension 2) ----------
# Compare identity vs random eigenvectors, holding eigenvalues fixed
run_sim_rotation_effect <- function(d = 1600, ns = c(20,40,60,80,100),
                                    R = 500, k = 2, normalize = TRUE,
                                    lam_fun = lam_weak_spikes,
                                    seed = 777) {
  set.seed(seed)
  base_none <- run_sim_gaussian(d = d, ns = ns, R = R, k = k,
                                normalize = normalize, lam_fun = lam_fun,
                                rotate = "none", random_split = FALSE, seed = seed)
  base_rand <- run_sim_gaussian(d = d, ns = ns, R = R, k = k,
                                normalize = normalize, lam_fun = lam_fun,
                                rotate = "random_fixed", random_split = FALSE, seed = seed)
  rbind(transform(base_none, rotation = "identity H"),
        transform(base_rand, rotation = "random H (fixed)"))
}

# ---------- NEW: Proportional-growth regime (Extension 3) ----------
# Progress utility
make_pb <- function(total) {
  if (interactive()) txt <- "Running reps:" else txt <- NULL
  utils::txtProgressBar(min = 0, max = total, style = 3)
}
# Sweep gamma = n/d for multiple d; compute mean ratios
run_sim_proportional_growth <- function(d_grid = c(400, 800, 1600, 3200),
                                        gammas = c(0.1, 0.25, 0.5, 1.0),
                                        R = 300, k = 2, spectrum = lam_weak_spikes,
                                        normalize = TRUE,
                                        dist = c("gaussian", "t"),
                                        nu = 15,
                                        rotate = "none",
                                        random_split = FALSE,
                                        seed = 2025) {
  set.seed(seed)
  dist <- match.arg(dist)
  res_list <- list()
  for (d in d_grid) {
    lam <- spectrum(d, normalize = normalize)
    H <- if (rotate == "random_fixed") rand_orth(d) else NULL
    for (gamma in gammas) {
      n <- max(4, as.integer(round(gamma * d)))   # ensure n >= 4 for CDM
      rr_naive <- matrix(NA_real_, nrow = R, ncol = k)
      rr_cdm   <- matrix(NA_real_, nrow = R, ncol = k)
      pb <- make_pb(R)
      for (r in seq_len(R)) {
        rep_res <- one_rep_general(d, n, lam, dist = dist, nu = nu, H = H,
                                   k = k, random_split = random_split)
        ke <- rep_res$k_eff
        rr_naive[r, seq_len(ke)] <- rep_res$naive
        rr_cdm[r,   seq_len(ke)] <- rep_res$cdm
        if (r %% 10 == 0) utils::setTxtProgressBar(pb, r)
      }
      close(pb)
      A <- agg_ratios(rr_naive[, seq_len(min(k, ceiling(n/2)-1, d)), drop = FALSE])
      B <- agg_ratios(rr_cdm[,   seq_len(min(k, ceiling(n/2)-1, d)), drop = FALSE])
      res_list[[length(res_list)+1]] <- data.frame(
        design = paste0(dist, if (dist == "t") nu else ""),
        rotate = rotate,
        spectrum = deparse(substitute(spectrum)),
        normalize = normalize,
        d = d, n = n, gamma = n / d, j = factor(seq_len(ncol(rr_cdm))),
        mean_naive = A$mean, mean_cdm = B$mean,
        var_naive = A$var,   var_cdm  = B$var
      )
    }
  }
  do.call(rbind, res_list)
}

# ---------- Quick plotting helpers ----------
plot_means_by_n <- function(df) {
  ggplot(df, aes(x = n)) +
    geom_line(aes(y = mean_naive, linetype = "Naive")) +
    geom_point(aes(y = mean_naive)) +
    geom_line(aes(y = mean_cdm,   linetype = "CDM")) +
    geom_point(aes(y = mean_cdm)) +
    facet_grid(spec_name ~ j) +
    labs(x = "n", y = expression("mean ratio   " ~ hat(lambda)[j]/lambda[j] ~ "," ~ tilde(lambda)[j]/lambda[j]),
         linetype = NULL, title = "Spectra variants: mean ratios vs n") +
    theme_bw()
}

plot_means_by_gamma <- function(df) {
  ggplot(df, aes(x = gamma)) +
    geom_line(aes(y = mean_naive, linetype = "Naive")) +
    geom_point(aes(y = mean_naive)) +
    geom_line(aes(y = mean_cdm,   linetype = "CDM")) +
    geom_point(aes(y = mean_cdm)) +
    facet_grid(d ~ j, labeller = label_bquote(d == .(d))) +
    labs(x = expression(gamma == n/d),
         y = expression("mean ratio   " ~ hat(lambda)[j]/lambda[j] ~ "," ~ tilde(lambda)[j]/lambda[j]),
         linetype = NULL, title = "Proportional growth: mean ratios vs gamma") +
    theme_bw()
}

# ============================================================
# EXAMPLES (lightweight demos — increase R for the real runs)
# ============================================================

#1) Spectrum variants (Extension 1)
res_spec <- run_sim_spectrum_variants(d = 1600, ns = c(20,40,60, 80, 100), R = 100, k = 2,
                                      normalize = TRUE, rotate = "none")
print(plot_means_by_n(res_spec))

# 2) Rotation effects (Extension 2)
res_rot <- run_sim_rotation_effect(d = 1600, ns = c(20,40,60), R = 100, k = 2,
                                   normalize = TRUE, lam_fun = lam_weak_spikes)
ggplot(res_rot, aes(x = n)) +
geom_line(aes(y = mean_naive, color = rotation, linetype = "Naive")) +
geom_line(aes(y = mean_cdm,   color = rotation, linetype = "CDM")) +
facet_wrap(~ j, ) +
labs(x = "n", y = "mean ratio", color = "Orientation", linetype = NULL,
       title = "Identity vs random eigenvectors") + theme_bw()

# 3) Proportional growth (Extension 3)
res_prop <- run_sim_proportional_growth(d_grid = c(400,800,1600),
                                        gammas = c(1,2,3,4),
                                        R = 100, k = 2, spectrum = lam_weak_spikes,
                                        normalize = TRUE, dist = "gaussian", rotate = "none")
print(plot_means_by_gamma(res_prop))

# ============================================================

print(plot_means_by_n(res_spec[res_spec$spec_name == 'weak',]))

ggsave("baseline.pdf", plot_means_by_n(res_spec[res_spec$spec_name == 'weak',]), width = 7, height = 3)
plot_means_by_n <- function(df) {
  ggplot(df, aes(x = n)) +
    geom_line(aes(y = mean_naive, linetype = "Naive")) +
    geom_point(aes(y = mean_naive)) +
    geom_line(aes(y = mean_cdm,   linetype = "CDM")) +
    geom_point(aes(y = mean_cdm)) +
    geom_hline(yintercept = 1, color = "red", linetype = "dashed", linewidth = 0.8) + 
    facet_wrap(~ j, nrow = 1, labeller = label_bquote(j == .(j))) +
    labs(x = "n", y = expression("mean ratio   " ~ hat(lambda)[j]/lambda[j] ~ "," ~ tilde(lambda)[j]/lambda[j]),
         linetype = NULL, title = "Weak spectrum: mean ratios vs n") +
    theme_bw()
}

plot_means_by_n <- function(df) {
  ggplot(df, aes(x = n)) +
    geom_line(aes(y = mean_naive, linetype = "Naive")) +
    geom_point(aes(y = mean_naive)) +
    geom_line(aes(y = mean_cdm,   linetype = "CDM")) +
    geom_point(aes(y = mean_cdm)) +
    geom_hline(yintercept = 1, color = "red", linetype = "dashed", linewidth = 0.8) +
    facet_grid(spec_name ~ j, labeller = label_bquote(cols = j == .(j))) +
    labs(x = "n", y = expression("mean ratio   " ~ hat(lambda)[j]/lambda[j] ~ "," ~ tilde(lambda)[j]/lambda[j]),
         linetype = NULL, title = "Spectra variants: mean ratios vs n") +
    theme_bw()
}
ggsave("spectra.pdf", plot_means_by_n(res_spec[res_spec$spec_name != 'weak',]), width = 7, height = 3)

plot_means_by_gamma <- function(df) {
  ggplot(df, aes(x = gamma)) +
    geom_line(aes(y = mean_naive, linetype = "Naive")) +
    geom_point(aes(y = mean_naive)) +
    geom_line(aes(y = mean_cdm,   linetype = "CDM")) +
    geom_point(aes(y = mean_cdm)) +
    facet_grid(d ~ j, labeller = label_bquote(d == .(d), 
                                              j == .(j))) +
    labs(x = expression(gamma == n/d),
         y = expression("mean ratio   " ~ hat(lambda)[j]/lambda[j] ~ "," ~ tilde(lambda)[j]/lambda[j]),
         linetype = NULL, title = "Proportional growth: mean ratios vs gamma") +
    theme_bw()
}
print(plot_means_by_gamma(res_prop))
ggsave("prop_growth.pdf", print(plot_means_by_gamma(res_prop)), width = 7, height = 6)


