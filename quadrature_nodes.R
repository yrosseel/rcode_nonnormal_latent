## quadrature_nodes.R ---------------------------------------------------------
## Effect of the number of Gauss-Hermite nodes on model M5 of the latent
## regression design of the first application (paper, Section 4.3).
## Two data sets with the same item design, covariate and seeds:
##   (a) the synthetic replica itself  (lambda =  0.17 /  0.06, b = 1.03/0.97)
##   (b) a variant with stronger skew  (lambda = -0.30 / -0.20, b = 1.05/0.95)
## For each: M0 and M5 on items 1-60 with 48, 96, 180 and 360 nodes; reported
## are the LR statistic of M5 against M0 and the M5 estimates, as deviations
## from the 360-node fit in units of its standard errors.
## Run: Rscript quadrature_nodes.R      (writes quadrature_nodes_log.txt)
## --------------------------------------------------------------------------
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "bcm.R"))
sink(file.path(here, "quadrature_nodes_log.txt"), split = TRUE)

set.seed(2009)                                   # item design as in the replica
kblock <- 60L
alpha  <- sample(1:4, 2 * kblock, replace = TRUE, prob = c(.2, .35, .3, .15))
delta  <- c(seq(-2.5, 2.5, length.out = kblock)[sample(kblock)],
            seq(-2.5, 2.5, length.out = kblock)[sample(kblock)])
al <- alpha[1:kblock]; de <- delta[1:kblock]
X  <- rbind(c(1, 0), c(1, 1))

cases <- list("replica (lambda = 0.17/0.06)"          = list(b = c(1.03, 0.97), lam = c(0.17, 0.06)),
              "stronger skew (lambda = -0.30/-0.20)"  = list(b = c(1.05, 0.95), lam = c(-0.30, -0.20)))
for (cs in names(cases)) {
  dat  <- sim_bcm_data(16000L, alpha, delta, c(1.00, 0.10), cases[[cs]]$b,
                       cases[[cs]]$lam, pgirl = 0.493, seed = 20090115)
  freq <- freq_by_group(as.numeric(dat$Y[, 1:kblock] %*% al), dat$x1, sum(al))
  cat(sprintf("\n===== %s =====\n", cs))
  ref <- NULL
  for (nq in c(360L, 180L, 96L, 48L)) {
    f0 <- fit_bcm(X, freq, al, de, model = "M0", nq = nq)
    f5 <- fit_bcm(X, freq, al, de, model = "M5", nq = nq, hessian = TRUE)
    lr <- 2 * (f5$loglik - f0$loglik)
    if (is.null(ref)) ref <- list(par = f5$par, se = f5$se, lr = lr)
    cat(sprintf("nq = %3d   LR(M5:M0) = %8.2f  (%+.1f%%)\n", nq, lr, 100 * (lr / ref$lr - 1)))
    print(round(rbind(est = f5$par, diff_in_se = (f5$par - ref$par) / ref$se), 3))
  }
}
sink()
