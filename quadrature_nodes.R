## quadrature_nodes.R ---------------------------------------------------------
## Effect of the number of Gauss-Hermite nodes on model M5 of the latent
## regression design of the first application (paper, Section 4.3).
## Four data sets, n about 16,000, two groups, 60 items:
##   (a) the synthetic replica of Section 6 (lambda = 0.1118 / 0.1782);
##   (b) the same design with stronger skew (lambda = -0.30 / -0.20);
##   (c) a more informative test: integer discriminations 1-4 and difficulties
##       spread over [-2.5, 2.5] on a latent scale with unit SD (discrimination
##       times latent SD about 2.4 on average, against 1.0 in the replica),
##       lambda = 0.17 / 0.06;
##   (d) design (c) with stronger skew (lambda = -0.30 / -0.20).
## For each: M0 and M5 with 24, 48, 96, 180 and 360 nodes; reported
## are the LR statistic of M5 against M0 and the M5 estimates, as deviations
## from the 360-node fit in units of its standard errors.
## Run: Rscript quadrature_nodes.R      (writes quadrature_nodes_log.txt)
## --------------------------------------------------------------------------
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "bcm.R"))
sink(file.path(here, "quadrature_nodes_log.txt"), split = TRUE)

items <- read.csv(file.path(here, "entreetoets_fake_items.csv"))   # replica design
al <- items$alpha; de <- items$delta
ng <- c(8156L, 7938L)
X  <- rbind(c(1, 0), c(1, 1))

run_case <- function(label, freq, al, de) {
  cat(sprintf("\n===== %s =====\n", label))
  ref <- NULL
  for (nq in c(360L, 180L, 96L, 48L, 24L)) {
    f0 <- fit_bcm(X, freq, al, de, model = "M0", nq = nq)
    f5 <- fit_bcm(X, freq, al, de, model = "M5", nq = nq, hessian = TRUE)
    lr <- 2 * (f5$loglik - f0$loglik)
    if (is.null(ref)) ref <- list(par = f5$par, se = f5$se, lr = lr)
    cat(sprintf("nq = %3d   LR(M5:M0) = %8.2f  (%+.1f%%)\n", nq, lr, 100 * (lr / ref$lr - 1)))
    print(round(rbind(est = f5$par, diff_in_se = (f5$par - ref$par) / ref$se), 3))
  }
}

## ---- (a), (b): replica design ---------------------------------------------
cases <- list("(a) replica (lambda = 0.1118/0.1782)"            = c(0.1118, 0.1782),
              "(b) replica design, stronger skew (-0.30/-0.20)" = c(-0.30, -0.20))
for (cs in names(cases)) {
  dat  <- sim_bcm_data(sum(ng), al, de, c(0.28, -0.10), c(0.25, 0.23),
                       cases[[cs]], x1 = rep(0:1, ng), seed = 20090115)
  run_case(cs, freq_by_group(dat$sw, dat$x1, sum(al)), al, de)
}

## ---- (c), (d): more informative test --------------------------------------
set.seed(2009)
kblock <- 60L
alpha2 <- sample(1:4, 2 * kblock, replace = TRUE, prob = c(.2, .35, .3, .15))
delta2 <- c(seq(-2.5, 2.5, length.out = kblock)[sample(kblock)],
            seq(-2.5, 2.5, length.out = kblock)[sample(kblock)])
al2 <- alpha2[1:kblock]; de2 <- delta2[1:kblock]   # first 60 of 120 generated items
cases2 <- list("(c) more informative test (lambda = 0.17/0.06)"         = list(b = c(1.03, 0.97), lam = c(0.17, 0.06)),
               "(d) more informative test, stronger skew (-0.30/-0.20)" = list(b = c(1.05, 0.95), lam = c(-0.30, -0.20)))
for (cs in names(cases2)) {
  dat  <- sim_bcm_data(16000L, alpha2, delta2, c(1.00, 0.10), cases2[[cs]]$b,
                       cases2[[cs]]$lam, pgirl = 0.493, seed = 20090115)
  run_case(cs, freq_by_group(as.numeric(dat$Y[, 1:kblock] %*% al2), dat$x1, sum(al2)), al2, de2)
}
sink()
