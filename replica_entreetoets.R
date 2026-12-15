## replica_entreetoets.R ----------------------------------------------------
## Synthetic replica of the Entreetoets latent regression design (paper,
## Section 6). The design follows the original analysis (Verhelst, 2009) as
## closely as the available information allows:
##   - 60 items, with the integer discriminations and the CML difficulty
##     estimates of the first 60 arithmetic items (N.D. Verhelst, personal
##     communication, December 2026);
##   - 8,156 boys and 7,938 girls, the group sizes of the original analysis;
##   - group-specific right-skew latent distributions with the skewness
##     estimates of the original analysis (lambda = 0.1118 for boys, 0.1782
##     for girls), and locations and scales close to the original estimates.
## The latent scale is the one in which the discriminations are the integers
## 2-7; multiply theta by their geometric mean (4.097) to obtain the metric
## of the moment table in the paper (mean and variance close to 1).
## Fits M0-M5; saves everything needed for the paper (deviance table,
## parameter tables, latent moments, predicted raw-score distributions,
## Pearson X2, parameter correlation matrix).
## Run: Rscript replica_entreetoets.R      (writes replica_results.rds,
##      entreetoets_fake.csv and entreetoets_fake_items.csv)
## --------------------------------------------------------------------------
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "bcm.R"))

## ---- design ---------------------------------------------------------------
alpha <- c(
  2, 5, 4, 4, 5, 3, 4, 6, 5, 7, 4, 6, 3, 4, 6, 4, 3, 6, 5, 5, 5, 2, 5,
  4, 5, 5, 5, 4, 4, 3, 3, 5, 6, 6, 3, 4, 3, 4, 3, 4, 5, 3, 4, 4, 4, 6,
  2, 5, 5, 3, 4, 4, 4, 5, 5, 3, 3, 4, 4, 4)
delta <- c(
  0.224, -0.052, -0.171, -0.278, 0.156, -0.318, 0.224, 0.088, -0.051,
  -0.028, 0.071, -0.019, -0.005, 0.080, -0.180, 0.039, 0.127, 0.169,
  0.243, 0.140, 0.119, -0.496, 0.100, 0.125, -0.061, 0.057, 0.091,
  -0.255, -0.166, 0.230, -0.479, -0.100, -0.032, -0.267, -0.210, 0.021,
  0.389, 0.088, -0.140, -0.117, 0.087, -0.070, 0.326, -0.006, 0.108,
  -0.008, -0.036, -0.117, 0.024, -0.211, -0.030, 0.030, 0.095, 0.082,
  -0.073, 0.086, -0.054, 0.135, 0.179, 0.092)
kblock <- length(alpha)                 # 60 items
ng_t   <- c(8156L, 7938L)               # boys, girls
n      <- sum(ng_t)
## truth: median regression a = 0.28 - 0.10 * girl; group scales and skews
beta_t <- c(0.28, -0.10)
b_t    <- c(0.25, 0.23)                 # boys, girls
lam_t  <- c(0.1118, 0.1782)             # boys, girls  (skew to the right)

dat <- sim_bcm_data(n, alpha, delta, beta_t, b_t, lam_t,
                    x1 = rep(0:1, ng_t), seed = 20090115)
X   <- rbind(c(1, 0), c(1, 1))
wg  <- ng_t / n

## ---- save the synthetic data set for distribution ------------------------
## entreetoets_fake.csv: one row per simulated student -- id, girl (0/1),
## the 60 item responses and the generating latent value theta_true.
## entreetoets_fake_items.csv: discrimination alpha and difficulty delta of
## each item (treated as known in the fits).
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
Yd <- as.data.frame(dat$Y); names(Yd) <- sprintf("i%02d", seq_len(kblock))
write.csv(data.frame(id = seq_len(n), girl = dat$x1, Yd,
                     theta_true = round(dat$theta, 6)),
          file.path(here, "entreetoets_fake.csv"), row.names = FALSE, quote = FALSE)
write.csv(data.frame(item = sprintf("i%02d", seq_len(kblock)),
                     alpha = alpha, delta = delta),
          file.path(here, "entreetoets_fake_items.csv"), row.names = FALSE, quote = FALSE)

blocks <- list(est = 1:kblock)
models <- c("M0", "M1", "M2", "M3", "M4", "M5")

results <- list(truth = list(beta = beta_t, b = b_t, lambda = lam_t,
                             alpha = alpha, delta = delta, wg = wg),
                blocks = list())

for (bl in names(blocks)) {
  items <- blocks[[bl]]
  al    <- alpha[items]; de <- delta[items]
  sw    <- as.numeric(dat$Y[, items] %*% al)
  sr    <- rowSums(dat$Y[, items])
  freq  <- freq_by_group(sw, dat$x1, sum(al))
  fits  <- list()
  for (m in models) {
    cat(sprintf("[%s] fitting %s ...\n", bl, m))
    t0 <- proc.time()[3]
    fits[[m]] <- fit_bcm(X, freq, al, de, model = m, nq = 180L,
                         hessian = TRUE)
    cat(sprintf("      logLik = %.2f  (%.1fs, converged: %s)\n",
                fits[[m]]$loglik, proc.time()[3] - t0, fits[[m]]$converged))
  }
  ## deviance differences from M0
  dev <- vapply(models, function(m) 2 * (fits[[m]]$loglik - fits$M0$loglik),
                numeric(1))
  ## latent moments per model
  mom <- t(vapply(models, function(m) latent_moments(fits[[m]], wg), numeric(2)))
  ## observed & predicted raw-score distributions (M0 and M5)
  obs_raw <- lapply(0:1, function(g)
    tabulate(sr[dat$x1 == g] + 1L, nbins = length(items) + 1L))
  ng      <- c(sum(dat$x1 == 0), sum(dat$x1 == 1))
  pred    <- lapply(c("M0", "M5"), function(m) {
    P <- predicted_raw(fits[[m]])
    sweep(P, 2, ng, "*")     # expected frequencies per group
  })
  names(pred) <- c("M0", "M5")
  ## total (both groups) observed and expected; Pearson X2 with tail pooling
  obs_tot  <- obs_raw[[1]] + obs_raw[[2]]
  x2 <- vapply(pred, function(E) {
    e_tot <- rowSums(E)
    keep  <- e_tot >= 5
    ## pool the low-expected tail cells (guard: only if any)
    o <- obs_tot[keep]; e <- e_tot[keep]
    if (any(!keep)) { o <- c(sum(obs_tot[!keep]), o); e <- c(sum(e_tot[!keep]), e) }
    sum((o - e)^2 / e)
  }, numeric(1))
  results$blocks[[bl]] <- list(
    fits = lapply(fits, function(f) f[c("par", "se", "loglik", "npar",
                                        "model", "converged", "pcor")]),
    deviance_diff = dev, latent_moments = mom,
    obs_raw_total = obs_tot, pred_raw = lapply(pred, rowSums),
    pearson_x2 = x2, ng = ng)
}

saveRDS(results, file.path(dirname(sub("--file=", "",
  grep("--file=", commandArgs(FALSE), value = TRUE))), "replica_results.rds"))

## ---- console summary ------------------------------------------------------
for (bl in names(results$blocks)) {
  r <- results$blocks[[bl]]
  cat(sprintf("\n===== block %s =====\n", bl))
  cat("deviance differences from M0:\n")
  print(round(r$deviance_diff, 1))
  cat("latent moments:\n"); print(round(r$latent_moments, 3))
  gm <- exp(mean(log(alpha)))
  cat("latent moments in the metric of the paper (geometric mean alpha = 1):\n")
  print(round(sweep(r$latent_moments, 2, c(gm, gm^2), "*"), 3))
  sc <- rep(seq_along(r$obs_raw_total) - 1, r$obs_raw_total)
  cat(sprintf("raw scores: mean %.2f, skewness %.3f\n", mean(sc),
              mean((sc - mean(sc))^3) / sd(sc)^3))
  cat(sprintf("Pearson X2: M0 = %.1f, M5 = %.1f\n",
              r$pearson_x2["M0"], r$pearson_x2["M5"]))
  cat("M5 estimates:\n")
  print(round(rbind(est = r$fits$M5$par, se = r$fits$M5$se), 4))
  for (m in c("M2", "M5")) {
    cat(m, "parameter correlations:\n"); print(round(r$fits[[m]]$pcor, 2))
    cat(m, "max |param corr|:",
        round(max(abs(r$fits[[m]]$pcor[upper.tri(r$fits[[m]]$pcor)])), 3), "\n")
  }
  cat("SE(beta0) M0..M5:",
      round(vapply(r$fits, function(f) f$se[1], numeric(1)), 5), "\n")
}
cat("\nDONE\n")
