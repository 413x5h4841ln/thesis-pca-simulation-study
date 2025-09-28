## ---------------------------------------------
## Mean largest eigenvalue vs gamma, two methods
##  - Sample covariance (standard)
##  - CDM estimator (Aoshima-Lab HDLSS-Tools)
## ---------------------------------------------

## Load CDM() from the URL (run once)
if (!exists("CDM")) {
  source("https://raw.githubusercontent.com/Aoshima-Lab/HDLSS-Tools/main/CDM/CDM.r")
}

## --- Helpers ---

# Largest eigenvalue of S = (1/n) X X^T using SVD
largest_empirical_eig <- function(n, d) {
  X <- matrix(rnorm(d * n), nrow = d, ncol = n)
  s <- svd(X, nu = 0, nv = 0)$d
  max((s^2) / n)
}

# Largest eigenvalue estimate via CDM (returns CDM$values[1])
# CDM expects X as d x n, n >= 6 to safely allow r=2 and the split.
cdm_largest_eig <- function(n, d) {
  X <- matrix(rnorm(d * n), nrow = d, ncol = n)
  out <- CDM(X, r = 2, random = 'False')
  out$values[1]
}

mean_largest_eigs_vs_gamma <- function(gammas, d = 500, reps = 100, seed = 1) {
  set.seed(seed)
  res <- lapply(gammas, function(g) {
    n <- max(6, round(g * d))  # ensure n >= 6 for CDM split and r=2
    # Standard sample covariance estimator
    std_vals <- replicate(reps, largest_empirical_eig(n, d))
    # CDM estimator
    cdm_vals <- replicate(reps, cdm_largest_eig(n, d))
    c(gamma = g,
      mean_std = mean(std_vals),
      mean_cdm = mean(cdm_vals))
  })
  as.data.frame(do.call(rbind, res))
}

## --- Example usage ---
gammas <- seq(0.25, 4, length.out = 12)  # n/d values to test
d <- 500
reps <- 100

results <- mean_largest_eigs_vs_gamma(gammas, d = d, reps = reps, seed = 42)


library(ggplot2)
library(tidyr)

## --- Plot ---
plot_means_by_gamma <- function(df) {
  ggplot(df, aes(x = gamma)) +
    geom_line(aes(y = mean_cdm,   linetype = "CDM")) +
    geom_point(aes(y = mean_cdm)) +
    geom_line(aes(y = mean_std, linetype = "Sample covariance")) +
    geom_point(aes(y = mean_std)) +
    geom_hline(yintercept = 1, color = "red", linetype = "dashed", linewidth = 0.8) +
    labs(x = expression(gamma == n/d),
         y = "Largest eigenvalue",
         linetype = NULL, title = "Estimated largest eigenvalue vs gamma: Sample vs CDM") +
    theme_bw() +
    scale_y_continuous(limits = c(0, NA)) +   # force axis to start at 0
    scale_linetype_manual(values = c("Sample covariance" = "solid",
                                     "CDM" = "dashed"))   # or "solid"=1, "dashed"=2
}
print(plot_means_by_gamma(results[results$gamma > 1,]))
ggsave("MP_law viz_CDM.pdf", print(plot_means_by_gamma(results[results$gamma > 1,])), width = 7, height = 6)

plot_means_by_gamma <- function(df) {
  ggplot(df, aes(x = gamma)) +
    geom_line(aes(y = mean_std)) +
    geom_point(aes(y = mean_std)) +
    geom_hline(yintercept = 1, color = "red", linetype = "dashed", linewidth = 0.8) +
    labs(x = expression(gamma == n/d),
         y = "Largest eigenvalue",
         linetype = NULL, title = "Estimated largest eigenvalue vs gamma") +
    theme_bw() +
    scale_y_continuous(limits = c(0, NA))   # force axis to start at 0
}
print(plot_means_by_gamma(results[results$gamma > 1,]))
ggsave("MP_viz.pdf", print(plot_means_by_gamma(results[results$gamma > 1,])), width = 7, height = 6)
