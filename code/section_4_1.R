####################################################################
#### Simulation study in Section 4.1 & Supplementary Sections S3-S4
####################################################################
path = getwd()
source(paste(path, "/code/Functions.R", sep = ""))

library(NoSleepR)

dir.create("new_result", showWarnings = FALSE)

####################################################################
#### Part 1: Independent Simulation - Bivariate t distribution
#### (Main Section 4.1 for n = 3000; Supp. Section S3 for n = 500, 1000)
####################################################################

##############################################################
## Generate random samples from multivariate t distribution
## Inputs: N: sample size
##         d: dimension of (X,Y)
##         rho: (scaled) correlation between X and Y
##         nu: degrees of freedom
##############################################################
generate_points = function(N, d, rho, nu){
  Sig = diag(d)
  Sig[1:(d-1), d] = rho
  Sig[d, 1:(d-1)] = rho
  Sig[which(Sig == 0)] = 0.5
  Z = rmvt(N, sigma = Sig, df = nu)
  return(Z)
}

## True conditional density and conditional mode for bivariate t
con_den_x = function(x, l, rho, nu){
  fun = function(y){
    d = length(x) + 1
    Sig = diag(d)
    Sig[1:(d-1), d] = rho
    Sig[d, 1:(d-1)] = rho
    Sig[which(Sig == 0)] = 0.5
    if (length(x) == 1) x = rep(x, length(y))
    else x = matrix(rep(x, length(y)), nrow = length(y), byrow = TRUE)
    dat = cbind(x, y)
    return(dmvt(dat, sigma = Sig, df = nu, log = FALSE))
  }
  int = integrate(fun, lower = l, upper = Inf, subdivisions = 1000,
                  rel.tol = 10^(-5))$value
  return(int)
}

argmax_fun_x = function(p, d, rho, nu){
  thred = qt(1 - p, nu)
  optim_fun = function(u) -con_den_x(u, thred, rho, nu) / p
  if (d == 2)
    argmax_p = optim(par = 1, fn = optim_fun, lower = -1,
                     upper = 20, method = "Brent")$par
  if (d > 2)
    argmax_p = DEoptim::DEoptim(optim_fun, lower = rep(0, d - 1),
                                upper = rep(100, d - 1))$optim$bestmem
  return(c(argmax_p, thred))
}

rho = 0.7
d = 2
B = 1000     ## number of replications
B_boot = 200
p1 = 0.01

## Sample sizes and k grids considered in Section 4.1 and Section S3
sim_specs = list(
  list(n = 3000, k_set = seq(30, 300, 10), xmax = 0.10, ymx = 0.08),
  list(n = 1000, k_set = seq(20, 200, 10), xmax = 0.20, ymx = 0.25),
  list(n = 500,  k_set = seq(20, 100, 5),  xmax = 0.20, ymx = 0.47)
)

nu_vals = c(2, 3, 4, 5)
n_estimates = 5

with_nosleep({
  plan(multisession, workers = parallel::detectCores() - 1)
  handlers(global = TRUE)
  handlers("txtprogressbar")

  for (sp in sim_specs) {
    sample_size = sp$n
    k_set = sp$k_set
    n_k = length(k_set)

    for (nu in nu_vals) {
      print(sprintf("Bivariate t: n = %d, nu = %d", sample_size, nu))
      set.seed(2000 + nu + sample_size)
      RNGkind("L'Ecuyer-CMRG")

      with_progress({
        p <- progressor(steps = B)

        results <- future_lapply(seq_len(B), function(j) {
          p(sprintf("n=%d, nu=%d: sample %d/%d", sample_size, nu, j, B))

          sample <- generate_points(N = sample_size, d = d, rho = rho, nu = nu)
          n <- nrow(sample)
          Y <- sample[, d]

          l1 <- quantile(Y, 1 - p1)
          sub_dat_l1 <- sample[Y > l1, -d]

          ## Pre-generate i.i.d. bootstrap indices
          boot_ind <- matrix(
            sample.int(n, size = n * B_boot, replace = TRUE),
            nrow = B_boot,
            ncol = n
          )

          res_sample <- lapply(k_set, function(k_i) {
            est_p1 <- matrix(NA, nrow = 1, ncol = 2*(d - 1) + 3)
            est_p1[1, 1:(2*(d - 1) + 1)] <- EVT_est(sample, k_i, p1)
            est_p1[1, 2*(d - 1) + 2] <- emp_argmax(sub_dat_l1)
            boot_p1 <- RST_boot_d2_fast(sample[, c(1, 2)], boot_ind, k_i, p1)
            est_p1[1, 2*(d - 1) + 3] <- sd(boot_p1)
            est_p1
          })

          names(res_sample) <- paste0("k_", k_set)
          res_sample
        }, future.seed = TRUE)
      })

      all_results <- array(NA, dim = c(B, n_estimates, n_k),
                           dimnames = list(
                             paste0("sample_", 1:B),
                             paste0("est_", 1:n_estimates),
                             paste0("k_", k_set)
                           ))
      for (j in seq_len(B)) {
        for (ii in seq_along(k_set)) {
          all_results[j, , ii] <- results[[j]][[ii]]
        }
      }

      save(all_results, file = sprintf("new_result/results_t%d_n%d.RData", nu, sample_size))
    }
  }
})

## --- Analysis & plots for Bivariate t distribution ---
alpha <- 0.05
z <- qnorm(1 - alpha / 2)

for (sp in sim_specs) {
  n_sim <- sp$n
  res_t <- lapply(nu_vals, function(nu) {
    m.p <- argmax_fun_x(p = p1, d = 2, rho = rho, nu = nu)[1]
    load(sprintf("new_result/results_t%d_n%d.RData", nu, n_sim))
    k_vals <- as.numeric(sub("^k_", "", dimnames(all_results)[[3]]))
    k_frac <- k_vals / n_sim

    m.hat.evt <- all_results[, 3, ]
    m.hat.kme <- all_results[, 4, ]
    sd.boot   <- all_results[, 5, ]

    bias.evt <- (colMeans(m.hat.evt, na.rm = TRUE) - m.p)^2 / m.p^2
    bias.kme <- (colMeans(m.hat.kme, na.rm = TRUE) - m.p)^2 / m.p^2
    var.evt  <- apply(m.hat.evt, 2, var, na.rm = TRUE) / m.p^2
    var.kme  <- apply(m.hat.kme, 2, var, na.rm = TRUE)[1] / m.p^2
    mse.evt  <- colMeans((m.hat.evt - m.p)^2, na.rm = TRUE) / m.p^2
    mse.kme  <- colMeans((m.hat.kme - m.p)^2, na.rm = TRUE)[1] / m.p^2

    lower <- m.hat.evt - z * sd.boot
    upper <- m.hat.evt + z * sd.boot
    coverage <- colMeans((lower <= m.p) & (upper >= m.p), na.rm = TRUE)

    list(nu = nu, k_frac = k_frac,
         bias.evt = bias.evt, bias.kme = bias.kme[1],
         var.evt = var.evt, var.kme = var.kme,
         mse.evt = mse.evt, mse.kme = mse.kme,
         coverage = coverage)
  })

  ## Relative Bias^2, Variance, MSE
  par(mfrow = c(4, 3), mar = c(4.2, 2.5, 2.8, 1.5))
  for (r in res_t) {
    plot(r$k_frac, r$bias.evt, pch = 20, xlim = c(0, sp$xmax), ylim = c(0, sp$ymx),
         xlab = expression(k/n), ylab = "", main = expression(Bias^2))
    abline(h = r$bias.kme, col = 1, lty = 2)

    plot(r$k_frac, r$var.evt, pch = 20, xlim = c(0, sp$xmax), ylim = c(0, sp$ymx),
         xlab = expression(k/n), ylab = "", main = "Variance")
    abline(h = r$var.kme, col = 1, lty = 2)

    plot(r$k_frac, r$mse.evt, pch = 20, xlim = c(0, sp$xmax), ylim = c(0, sp$ymx),
         xlab = expression(k/n), ylab = "", main = "MSE")
    abline(h = r$mse.kme, col = 1, lty = 2)
  }

  ## Empirical coverage probabilities of 95% CI
  par(mfrow = c(1, 4), mar = c(4.2, 2.8, 2.8, 1.5))
  for (r in res_t) {
    plot(r$k_frac, r$coverage, pch = 20, xlim = c(0, sp$xmax), ylim = c(0, 1),
         xlab = expression(k/n), ylab = "", main = bquote(nu == .(r$nu)))
    abline(h = 1 - alpha, lty = 3)
  }
}


####################################################################
#### Part 2: Serial Dependence Simulation - Bivariate GARCH(1,1)
#### (Supplementary Material Section S4)
####################################################################

####################################################################
## Bivariate GARCH(1,1) with common volatility:
##   sigma_t^2 = omega0 + alpha1 * Y_{t-1}^2 + beta1 * sigma_{t-1}^2
##   (X_t, Y_t) = sigma_t * (Z_{t,1}, Z_{t,2}),  Z_t ~ N_2(0, Sigma)
##   with Sigma_{11} = Sigma_{22} = 1, Sigma_{12} = rho.
## Stationary, beta-mixing, and MRV (tail index via Kesten's equation).
####################################################################
generate_biv_garch = function(N, rho = 0.7, alpha1 = 0.20, beta1 = 0.75,
                              omega0 = 1 - alpha1 - beta1, burn = 1000,
                              return_sigma = FALSE){
  total_len <- N + burn
  Sig <- matrix(c(1, rho, rho, 1), nrow = 2, ncol = 2)
  Z <- rmvnorm(total_len, mean = c(0, 0), sigma = Sig)

  sigma2 <- numeric(total_len)
  sigma2[1] <- omega0 / (1 - alpha1 - beta1)
  Y <- numeric(total_len)
  Y[1] <- sqrt(sigma2[1]) * Z[1, 2]

  for (t in 2:total_len) {
    sigma2[t] <- omega0 + alpha1 * Y[t - 1]^2 + beta1 * sigma2[t - 1]
    Y[t] <- sqrt(sigma2[t]) * Z[t, 2]
  }

  idx <- (burn + 1):total_len
  sig <- sqrt(sigma2[idx])
  out <- cbind(sig * Z[idx, 1], Y[idx])
  if (return_sigma) return(list(dat = out, sigma = sig))
  return(out)
}

####################################################################
## Stationary block bootstrap index generator (Politis & Romano, 1994)
## Matches block_boot() in Functions.R: Geom(n^(-1/3) * c) + 1
####################################################################
block_boot_ind = function(n, B_boot, c = 1){
  prob <- min(1, n^(-1/3) * c)
  boot_ind <- matrix(NA_integer_, nrow = B_boot, ncol = n)
  for (b in seq_len(B_boot)) {
    idx <- integer(0)
    while (length(idx) < n) {
      start_pt <- sample.int(n, 1L)
      b_len <- rgeom(1L, prob = prob) + 1L
      blk <- ((start_pt - 1L + seq_len(b_len) - 1L) %% n) + 1L
      idx <- c(idx, blk)
    }
    boot_ind[b, ] <- idx[seq_len(n)]
  }
  return(boot_ind)
}

####################################################################
## True tail index gamma = 1/alpha for GARCH(1,1) via Kesten's equation:
##   E[(alpha1 * Z^2 + beta1)^(alpha/2)] = 1,  Z ~ N(0,1)
####################################################################
garch_true_gamma = function(alpha1 = 0.20, beta1 = 0.75){
  obj <- function(a) {
    val <- integrate(function(z) (alpha1 * z^2 + beta1)^(a / 2) * dnorm(z),
                     lower = -Inf, upper = Inf, rel.tol = 1e-8)$value
    val - 1
  }
  alpha_root <- uniroot(obj, interval = c(0.1, 30))$root
  return(1 / alpha_root)
}

####################################################################
## High-precision true conditional mode m(p) for Bivariate GARCH(1,1)
## using Rao-Blackwellized conditional density over a long chain:
##   X_t | (Y_t, sigma_t) ~ N(rho * Y_t, sigma_t^2 * (1 - rho^2))
####################################################################
garch_true_mode = function(p, rho = 0.7, alpha1 = 0.20, beta1 = 0.75,
                           omega0 = 1 - alpha1 - beta1, M = 2e6, seed = 9999){
  set.seed(seed)
  sim <- generate_biv_garch(N = M, rho = rho, alpha1 = alpha1,
                            beta1 = beta1, omega0 = omega0,
                            burn = 2000, return_sigma = TRUE)
  Y <- sim$dat[, 2]
  sig <- sim$sigma
  thred <- as.numeric(quantile(Y, 1 - p))
  exc <- which(Y >= thred)
  Y_exc <- Y[exc]
  sd_exc <- sig[exc] * sqrt(1 - rho^2)

  neg_cond_den <- function(x) {
    -mean(dnorm(x, mean = rho * Y_exc, sd = sd_exc))
  }
  m_p <- optim(par = rho * thred, fn = neg_cond_den,
               lower = -1, upper = 20, method = "Brent")$par
  return(c(m_p, thred))
}

alpha1_garch = 0.20
beta1_garch  = 0.75
omega0_garch = 1 - alpha1_garch - beta1_garch

with_nosleep({
  plan(multisession, workers = parallel::detectCores() - 1)
  handlers(global = TRUE)
  handlers("txtprogressbar")

  for (sp in sim_specs) {
    sample_size = sp$n
    k_set = sp$k_set
    n_k = length(k_set)

    print(sprintf("Bivariate GARCH(1,1): n = %d", sample_size))
    set.seed(2006)
    RNGkind("L'Ecuyer-CMRG")

    with_progress({
      p <- progressor(steps = B)

      results <- future_lapply(seq_len(B), function(j) {
        p(sprintf("GARCH (n=%d): sample %d/%d", sample_size, j, B))

        sample <- generate_biv_garch(N = sample_size, rho = rho,
                                     alpha1 = alpha1_garch,
                                     beta1 = beta1_garch,
                                     omega0 = omega0_garch)

        n <- nrow(sample)
        Y <- sample[, d]
        l1 <- quantile(Y, 1 - p1)
        sub_dat_l1 <- sample[Y > l1, -d]

        ## Stationary block bootstrap indices (Politis & Romano, 1994)
        boot_ind <- block_boot_ind(n = n, B_boot = B_boot, c = 1)

        res_sample <- lapply(k_set, function(k_i) {
          est_p1 <- matrix(NA, nrow = 1, ncol = 2*(d - 1) + 3)
          est_p1[1, 1:(2*(d - 1) + 1)] <- EVT_est(sample, k_i, p1)
          est_p1[1, 2*(d - 1) + 2] <- emp_argmax(sub_dat_l1)
          boot_p1 <- RST_boot_d2_fast(sample[, c(1, 2)], boot_ind, k_i, p1)
          est_p1[1, 2*(d - 1) + 3] <- sd(boot_p1)
          est_p1
        })

        names(res_sample) <- paste0("k_", k_set)
        res_sample
      }, future.seed = TRUE)
    })

    all_results <- array(NA, dim = c(B, n_estimates, n_k),
                         dimnames = list(
                           paste0("sample_", 1:B),
                           paste0("est_", 1:n_estimates),
                           paste0("k_", k_set)
                         ))
    for (j in seq_len(B)) {
      for (ii in seq_along(k_set)) {
        all_results[j, , ii] <- results[[j]][[ii]]
      }
    }

    save(all_results, file = sprintf("new_result/results_garch_%d.RData", sample_size))
  }
})

## --- Analysis & plots for Bivariate GARCH(1,1) ---
gam_garch    <- garch_true_gamma(alpha1 = alpha1_garch, beta1 = beta1_garch)
true.m_garch <- garch_true_mode(p = p1, rho = rho,
                                alpha1 = alpha1_garch, beta1 = beta1_garch)
m.p_garch    <- true.m_garch[1]

res_garch <- lapply(sim_specs, function(sp) {
  load(sprintf("new_result/results_garch_%d.RData", sp$n))
  k_vals <- as.numeric(sub("^k_", "", dimnames(all_results)[[3]]))
  k_frac <- k_vals / sp$n

  m.hat.evt <- all_results[, 3, ]
  m.hat.kme <- all_results[, 4, ]
  sd.boot   <- all_results[, 5, ]

  bias.evt <- (colMeans(m.hat.evt, na.rm = TRUE) - m.p_garch)^2 / m.p_garch^2
  bias.kme <- (colMeans(m.hat.kme, na.rm = TRUE) - m.p_garch)^2 / m.p_garch^2
  var.evt  <- apply(m.hat.evt, 2, var, na.rm = TRUE) / m.p_garch^2
  var.kme  <- apply(m.hat.kme, 2, var, na.rm = TRUE)[1] / m.p_garch^2
  mse.evt  <- colMeans((m.hat.evt - m.p_garch)^2, na.rm = TRUE) / m.p_garch^2
  mse.kme  <- colMeans((m.hat.kme - m.p_garch)^2, na.rm = TRUE)[1] / m.p_garch^2

  lower <- m.hat.evt - z * sd.boot
  upper <- m.hat.evt + z * sd.boot
  coverage <- colMeans((lower <= m.p_garch) & (upper >= m.p_garch), na.rm = TRUE)

  list(n = sp$n, k_frac = k_frac, xmax = sp$xmax, ymx = sp$ymx,
       bias.evt = bias.evt, bias.kme = bias.kme[1],
       var.evt = var.evt, var.kme = var.kme,
       mse.evt = mse.evt, mse.kme = mse.kme,
       coverage = coverage)
})

## Relative Bias^2, Variance, MSE across n = 3000, 1000, 500
par(mfrow = c(length(res_garch), 3), mar = c(4.2, 2.5, 2.8, 1.5))
for (r in res_garch) {
  plot(r$k_frac, r$bias.evt, pch = 20, xlim = c(0, r$xmax), ylim = c(0, r$ymx),
       xlab = expression(k/n), ylab = "", main = expression(Bias^2))
  abline(h = r$bias.kme, col = 1, lty = 2)

  plot(r$k_frac, r$var.evt, pch = 20, xlim = c(0, r$xmax), ylim = c(0, r$ymx),
       xlab = expression(k/n), ylab = "", main = "Variance")
  abline(h = r$var.kme, col = 1, lty = 2)

  plot(r$k_frac, r$mse.evt, pch = 20, xlim = c(0, r$xmax), ylim = c(0, r$ymx),
       xlab = expression(k/n), ylab = "", main = "MSE")
  abline(h = r$mse.kme, col = 1, lty = 2)
}

## 95% Coverage across n = 3000, 1000, 500
par(mfrow = c(1, length(res_garch)), mar = c(4.2, 2.8, 2.8, 1.5))
for (r in res_garch) {
  plot(r$k_frac, r$coverage, pch = 20, xlim = c(0, r$xmax), ylim = c(0, 1),
       xlab = expression(k/n), ylab = "", main = bquote(n == .(r$n)))
  abline(h = 1 - alpha, lty = 3)
}
