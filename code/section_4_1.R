####################################################################
#### Simulation study in Section 4.1 ###############################
path = getwd()
source(paste(path, "/code/Functions.R", sep = ""))

library(NoSleepR)

#### Data generation and estimation ################################

##############################################################
## This function provides generate random samples 
## from multivariate t distribution
## Inputs: N: sample size
##         d: dimension of (X,Y)
##         rho: vector of (scaled) correlation between X and Y
##         nu: degrees of freedom
##         seed: seed of the random generation
##############################################################
generate_points = function(N, d, rho, nu){
  
  Sig = diag(d)
  Sig[1:(d-1),d] = rho
  Sig[d,1:(d-1)] = rho
  Sig[which(Sig == 0)] = 0.5
  Z = rmvt(N, sigma = Sig, df = nu)
  
  return(Z)
}
##############################################################

rho=0.7
d = 2

#B = 1000 ## number of replications
B = 500 ## number of replications
B_boot=200

p1=30/3000

k_set = seq(30, 300, 10)

n_estimates = 5
n_k = length(k_set)

with_nosleep({

  ## =========================================
  print("Case: nu = 2")
  nu = 2 
  ## =========================================
  
  set.seed(2002)
  RNGkind("L'Ecuyer-CMRG")
  
  #plan(multisession, workers = parallel::detectCores() - 1)
  plan(multisession, workers = 10)
  
  handlers(global = TRUE)
  handlers("txtprogressbar")
  
  with_progress({
    
    p <- progressor(steps = B)
    
    results <- future_lapply(seq_len(B), function(j) {
      
      p(sprintf("sample %d/%d", j, B))
      
      ## --- simulate sample ---
      sample <- generate_points(N = 3000, d = d, rho = rho, nu = nu)
      
      n <- nrow(sample)
      
      ## precompute Y once
      Y <- sample[, d]
      
      ## thresholds
      l1 <- quantile(Y, 1 - p1)
      
      sub_dat_l1 <- sample[Y > l1, -d]
      
      ## pre-generate bootstrap indices
      boot_ind <- matrix(
        sample.int(n, size = n * B_boot, replace = TRUE),
        nrow = B_boot,
        ncol = n
      )
      
      res_sample <- lapply(k_set, function(k_i) {
        
        est_p1 <- matrix(NA, nrow = 1, ncol = 2*(d-1)+3)
        
        ## EVT estimates
        est_p1[1, 1:(2*(d-1)+1)] <- EVT_est(sample, k_i, p1)
        
        ## empirical (kernel mode) estimates
        est_p1[1, 2*(d-1)+2] <- emp_argmax(sub_dat_l1)
        
        boot_p1 <- RST_boot_d2_fast(sample[, c(1,2)], boot_ind, k_i, p1)
        
        est_p1[1, 2*(d-1)+3] <- sd(boot_p1)
        
        est_p1
      })
      
      names(res_sample) <- paste0("k_", k_set)
      
      res_sample
      
    }, future.seed = TRUE)
    
  })
  # Flattening the output into 3D matrix
  # Array: [B samples × n_estimates*2 (est_p1 + est_p2) × n_k values]
  n_estimates = 5
  n_k = length(k_set)
  all_results <- array(NA, dim = c(B, n_estimates, n_k),
                       dimnames = list(
                         paste0("sample_", 1:B),
                         paste0("est_", 1:(n_estimates)),
                         paste0("k_", k_set)
                       ))
  
  for (j in seq_len(B)) {
    for (ii in seq_along(k_set)) {
      all_results[j, , ii] <- results[[j]][[ii]]
    }
  }
  
  save(all_results, file="new_result/results_t2.RData")

  
## =========================================
print("Case: nu = 3")
nu = 3 
## =========================================

set.seed(2003)
RNGkind("L'Ecuyer-CMRG")

plan(multisession, workers = parallel::detectCores() - 1)

handlers(global = TRUE)
handlers("txtprogressbar")

with_progress({
  
  p <- progressor(steps = B)
  
  results <- future_lapply(seq_len(B), function(j) {
    
    p(sprintf("sample %d/%d", j, B))
    
    ## --- simulate sample ---
    sample <- generate_points(N = 3000, d = d, rho = rho, nu = nu)
    
    n <- nrow(sample)
    
    ## precompute Y once
    Y <- sample[, d]
    
    ## thresholds
    l1 <- quantile(Y, 1 - p1)
    
    sub_dat_l1 <- sample[Y > l1, -d]
    
    ## pre-generate bootstrap indices
    boot_ind <- matrix(
      sample.int(n, size = n * B_boot, replace = TRUE),
      nrow = B_boot,
      ncol = n
    )
    
    res_sample <- lapply(k_set, function(k_i) {
      
      est_p1 <- matrix(NA, nrow = 1, ncol = 2*(d-1)+3)
      
      ## EVT estimates
      est_p1[1, 1:(2*(d-1)+1)] <- EVT_est(sample, k_i, p1)
      
      ## empirical (kernel mode) estimates
      est_p1[1, 2*(d-1)+2] <- emp_argmax(sub_dat_l1)
      
      boot_p1 <- RST_boot_d2_fast(sample[, c(1,2)], boot_ind, k_i, p1)
      
      est_p1[1, 2*(d-1)+3] <- sd(boot_p1)
      
      est_p1
    })
    
    names(res_sample) <- paste0("k_", k_set)
    
    res_sample
    
  }, future.seed = TRUE)
  
})
# Flattening the output into 3D matrix
# Array: [B samples × n_estimates*2 (est_p1 + est_p2) × n_k values]
n_estimates = 5
n_k = length(k_set)
all_results <- array(NA, dim = c(B, n_estimates, n_k),
                     dimnames = list(
                       paste0("sample_", 1:B),
                       paste0("est_", 1:(n_estimates)),
                       paste0("k_", k_set)
                     ))

for (j in seq_len(B)) {
  for (ii in seq_along(k_set)) {
    all_results[j, , ii] <- results[[j]][[ii]]
  }
}

save(all_results, file="new_result/results_t3.RData")

## ==========================================================
## =========================================
print("Case: nu = 4")
nu = 4 
## =========================================

set.seed(2004)
RNGkind("L'Ecuyer-CMRG")

plan(multisession, workers = parallel::detectCores() - 1)

handlers(global = TRUE)
handlers("txtprogressbar")

with_progress({
  
  p <- progressor(steps = B)
  
  results <- future_lapply(seq_len(B), function(j) {
    
    p(sprintf("sample %d/%d", j, B))
    
    ## --- simulate sample ---
    sample <- generate_points(N = 3000, d = d, rho = rho, nu = nu)
    
    n <- nrow(sample)
    
    ## precompute Y once
    Y <- sample[, d]
    
    ## thresholds
    l1 <- quantile(Y, 1 - p1)
    
    sub_dat_l1 <- sample[Y > l1, -d]
    
    ## pre-generate bootstrap indices
    boot_ind <- matrix(
      sample.int(n, size = n * B_boot, replace = TRUE),
      nrow = B_boot,
      ncol = n
    )
    
    res_sample <- lapply(k_set, function(k_i) {
      
      est_p1 <- matrix(NA, nrow = 1, ncol = 2*(d-1)+3)
      
      ## EVT estimates
      est_p1[1, 1:(2*(d-1)+1)] <- EVT_est(sample, k_i, p1)
      
      ## empirical (kernel mode) estimates
      est_p1[1, 2*(d-1)+2] <- emp_argmax(sub_dat_l1)
      
      boot_p1 <- RST_boot_d2_fast(sample[, c(1,2)], boot_ind, k_i, p1)
      
      est_p1[1, 2*(d-1)+3] <- sd(boot_p1)
      
      est_p1
    })
    
    names(res_sample) <- paste0("k_", k_set)
    
    res_sample
    
  }, future.seed = TRUE)
  
})
# Flattening the output into 3D matrix
# Array: [B samples × n_estimates*2 (est_p1 + est_p2) × n_k values]
n_estimates = 5
n_k = length(k_set)
all_results <- array(NA, dim = c(B, n_estimates, n_k),
                     dimnames = list(
                       paste0("sample_", 1:B),
                       paste0("est_", 1:(n_estimates)),
                       paste0("k_", k_set)
                     ))

for (j in seq_len(B)) {
  for (ii in seq_along(k_set)) {
    all_results[j, , ii] <- results[[j]][[ii]]
  }
}

save(all_results, file="new_result/results_t4.RData")

## ==========================================================
## =========================================
print("Case: nu = 5")
nu = 5 
## =========================================

set.seed(2005)
RNGkind("L'Ecuyer-CMRG")

plan(multisession, workers = parallel::detectCores() - 1)

handlers(global = TRUE)
handlers("txtprogressbar")

with_progress({
  
  p <- progressor(steps = B)
  
  results <- future_lapply(seq_len(B), function(j) {
    
    p(sprintf("sample %d/%d", j, B))
    
    ## --- simulate sample ---
    sample <- generate_points(N = 3000, d = d, rho = rho, nu = nu)
    
    n <- nrow(sample)
    
    ## precompute Y once
    Y <- sample[, d]
    
    ## thresholds
    l1 <- quantile(Y, 1 - p1)
    
    sub_dat_l1 <- sample[Y > l1, -d]
    
    ## pre-generate bootstrap indices
    boot_ind <- matrix(
      sample.int(n, size = n * B_boot, replace = TRUE),
      nrow = B_boot,
      ncol = n
    )
    
    res_sample <- lapply(k_set, function(k_i) {
      
      est_p1 <- matrix(NA, nrow = 1, ncol = 2*(d-1)+3)
      
      ## EVT estimates
      est_p1[1, 1:(2*(d-1)+1)] <- EVT_est(sample, k_i, p1)
      
      ## empirical (kernel mode) estimates
      est_p1[1, 2*(d-1)+2] <- emp_argmax(sub_dat_l1)
      
      boot_p1 <- RST_boot_d2_fast(sample[, c(1,2)], boot_ind, k_i, p1)
      
      est_p1[1, 2*(d-1)+3] <- sd(boot_p1)
      
      est_p1
    })
    
    names(res_sample) <- paste0("k_", k_set)
    
    res_sample
    
  }, future.seed = TRUE)
  
})
# Flattening the output into 3D matrix
# Array: [B samples × n_estimates*2 (est_p1 + est_p2) × n_k values]
n_estimates = 5
n_k = length(k_set)
all_results <- array(NA, dim = c(B, n_estimates, n_k),
                     dimnames = list(
                       paste0("sample_", 1:B),
                       paste0("est_", 1:(n_estimates)),
                       paste0("k_", k_set)
                     ))

for (j in seq_len(B)) {
  for (ii in seq_along(k_set)) {
    all_results[j, , ii] <- results[[j]][[ii]]
  }
}

save(all_results, file="new_result/results_t5.RData")

})

## ==========================================================
## Analysis of results

## true values of the conditional mode
# load("t2_true_m.RData") #output contains conditional mode value and threshold
con_den_x = function(x,l, rho, nu){
  fun = function(y){
    d = length(x) + 1
    Sig = diag(d)
    Sig[1:(d-1),d] = rho
    Sig[d,1:(d-1)] = rho
    Sig[which(Sig == 0)] = 0.5
    if(length(x) == 1) x = rep(x, length(y))
    else x = matrix(rep(x, length(y)), nrow = length(y), byrow = T)
    dat = cbind(x,y)
    return(dmvt(dat, sigma = Sig, df = nu, log = FALSE))
  }
  int = integrate(fun, lower = l, upper = Inf, subdivisions = 1000, 
                  rel.tol = 10^(-5))$value
  return(int)
}

argmax_fun_x = function(p, d, rho,nu){
  thred = qt(1-p, nu)
  
  optim_fun = function(u) -con_den_x(u, thred, rho,nu)/p
  
  if(d == 2)
    #argmax_p = nlm(optim_fun, p = 2)$minimum
    argmax_p = optim(par = 1, fn = optim_fun, lower = -1,
                     upper = 20, method = "Brent")$par
  if(d > 2)
    argmax_p = DEoptim::DEoptim(optim_fun, lower = rep(0,d-1), 
                                upper = rep(100,d-1))$optim$bestmem
  return(c(argmax_p, thred))
}



## nu=2
gam <- 1/2
true.m <- argmax_fun_x(p = 30/3000, d = 2, rho = 0.7, nu = 2)
load("new_result/results_t2.RData")
#load("results_t2.RData")
k_set = seq(40, 300, 10)


## nu=3
gam <- 1/3
true.m <- argmax_fun_x(p = 30/3000, d = 2, rho = 0.7, nu = 3)
load("new_result/results_t3.RData")
k_set = seq(40, 300, 10)

## nu=4
gam <- 1/4
true.m <-argmax_fun_x(p = 30/3000, d = 2, rho = 0.7, nu = 4)
load("new_result/results_t4.RData")

## nu=5
gam <- 1/5
true.m <- argmax_fun_x(p = 30/3000, d = 2, rho = 0.7, nu = 5)
load("new_result/results_t5.RData")

#p1
#m.p <- true.m[1,1]
m.p <- true.m[1]
out <- all_results[ ,(1:5),]
m.hat.evt <- out[ ,3,]
m.hat.kme <- out[ ,4,]
sd.boot <- out[ ,5,]


## estimates
par(mfrow=c(1,4))

gam.hat <- all_results[ ,1, 1] # based on Huisman et al estimator, doesn't depend on k 
plot(density(gam.hat), xlab = "", main=expression(paste(nu, "=5")))
abline(v=gam,lty="dotted")
# gam.bias <- (colMeans(gam.hat)-gam)
# plot(k_set/3000,gam.bias)

# p1 = 30/3000; p2=3/3000

# bias, variance, MSE as a function of k
bias.m.evt <- colMeans(m.hat.evt)-m.p
bias.m.kme <- colMeans(m.hat.kme)-m.p
var.m.evt <- apply(m.hat.evt,2,var)
var.m.kme <- apply(m.hat.kme,2,var)[1]
mse.m.evt <- colMeans((m.hat.evt-m.p)^2)
mse.m.kme <- colMeans((m.hat.kme-m.p)^2)[1]

par(mfrow=c(4,3))

plot(k_set/3000,bias.m.evt^2, pch=20, xlim=c(0,0.1), ylim=c(0,max(bias.m.evt,bias.m.kme)), xlab=expression(k/n), ylab="",main=expression(Bias^2))
abline(h=bias.m.kme^2, col=1, lty=2)

plot(k_set/3000,var.m.evt, pch=20, xlim=c(0,0.1), ylim=c(0,max(var.m.evt,var.m.kme)), xlab=expression(k/n), ylab="",main=expression(Variance))
abline(h=var.m.kme, col=1, lty=2)

plot(k_set/3000,mse.m.evt, pch=20, xlim=c(0,0.1), ylim=c(0,max(mse.m.evt,mse.m.kme)), xlab=expression(k/n), ylab="",main=expression(MSE))
abline(h=mse.m.kme, col=1, lty=2)

dev.off()

# sampling density of m.hat.evt with k=150

par(mfrow=c(1,4))

plot(density(m.hat.evt[,12]), xlim=c(min(c(m.hat.evt[,12],m.hat.kme[,1]))-1,max(c(m.hat.evt[,12],m.hat.kme[,1]))+1),xlab=expression(), ylab="", main=expression(paste(nu,"=5"))) #k=150
abline(v=m.p, lty=3)
lines(density(m.hat.kme[,1]), lty=2)

## empirical coverage probabilities of 95% CI
alpha <- 0.05
z <- qnorm(1 - alpha/2)

lower <- m.hat.evt - z * sd.boot
upper <- m.hat.evt + z * sd.boot

coverage <- colMeans((lower <= m.p) & (upper >= m.p))

coverage

par(mfrow=c(1,4))

plot(k_set/3000,coverage,xlim=c(0,0.1),ylim=c(0.93,1.05),xlab=expression(k/n),main=expression(paste(nu,"=5")),pch=20)
abline(h=1-alpha, lty=3)



