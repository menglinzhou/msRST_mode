####################################################################
#### Simulation study in Section 4##################################
path = ".../"
source(paste(path, "Functions.R", sep = ""))


#### Multivariate t distribution ###################################
#### Take 3d as example ############################################
#### For 4d, change dimension and model parameters #################

#### Compute true value ############################################

##############################################################
## This function provides the conditional density of X 
## given Y>=l
## Inputs: x: value of quantile
##         l: threshold
##         rho: vector of (scaled) correlation between X and Y
##         nu: degrees of freedom
##############################################################
con_den_x <- function(x,l, rho, nu){
  fun = function(y){
    d = length(x) + 1
    Sig <- diag(d)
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

##############################################################
#### compute the true value m(p)
## This function provides the conditional density of X 
## given Y>=U(1/p)
## Inputs: rho: vector of (scaled) correlation between X and Y
##         nu: degrees of freedom
##         p: probability of the upper quantile
##         d: dimension of (X,Y)
##############################################################
argmax_fun_x <- function(p, d, rho,nu){
  thred <- qt(1-p, nu)
  
  optim_fun <- function(u) -con_den_x(u, thred, rho,nu)/p
  
  if(d == 2)
    argmax_p <- nlm(optim_fun, p = 0)$minimum
  if(d > 2)
    argmax_p <- DEoptim::DEoptim(optim_fun, lower = rep(0,d-1), 
                                 upper = rep(1000,d-1))$optim$bestmem
  return(c(argmax_p, thred))
}


##############################################################
set = cbind(c(1000,3000,3000), c(0.01,3/3000,1/3000))

cl <- parallel::makeCluster(getOption('cl.cores', 10))
doParallel::registerDoParallel(cl)
true_d3 <- foreach::foreach(i=1:nrow(set), 
                            .export = ls(envir = globalenv()), 
                            .combine = rbind,
                            .packages = c("mvtnorm"), 
                            .errorhandling = "pass") %dopar% 
  argmax_fun_x(p = set[i,2], d = 3, rho = c(0.6,0.4), nu = 4)
stopCluster(cl)
####################################################################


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
generate_points <- function(N, d, rho, nu, seed = 2020){
  set.seed(seed)
  
  Sig <- diag(d)
  Sig[1:(d-1),d] = rho
  Sig[d,1:(d-1)] = rho
  Sig[which(Sig == 0)] = 0.5
  Z <- rmvt(N, sigma = Sig, df = nu)
  
  return(Z)
}
##############################################################

rho = c(0.6,0.4)
nu = 4
B = 1000 ## number of replications
d = 3

cl <- parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
out_d3 <- foreach::foreach(i=1:nrow(set), 
                           .export = ls(envir = globalenv()), 
                           .packages = c("mvtnorm"), 
                           .errorhandling = "pass") %dopar% {
                             est = matrix(NA, nrow = B, 
                                          ncol = (2*d-2))
                             for(j in 1:B){
                               
                              sample = generate_points(N = set[i,1], 
                                                       d, 
                                                       rho = rho, 
                                                       nu = nu, 
                                                       seed = j)
                              est[j,] = EVT_est(dat = sample, 
                                                k = round(set[i,1]*150/3000), 
                                                p = set[i,2])
                               
                             }
                             return(est)
                           }
stopCluster(cl)

####################################################################





####################################################################


#### Multivariate skew-t distribution ##############################
#### Take 3d as example ############################################
#### For 4d, change dimension and model parameters #################

#### Compute true value ############################################
con_den_x <- function(x,l, rho, nu, alpha){
  fun = function(y){
    d <- length(x) + 1
    Sig <- diag(d)
    Sig[1:(d-1),d] = rho
    Sig[d,1:(d-1)] = rho
    Sig[which(Sig == 0)] = 0
    if(length(x) == 1) x = rep(x, length(y))
    else x = matrix(rep(x, length(y)), nrow = length(y), byrow = T)
    dat = cbind(x,y)
    return(dmst(dat, Omega = Sig, alpha = alpha, nu = nu))
  }
  int = integrate(fun, lower = l, upper = Inf, subdivisions = 1000, 
                  rel.tol = 10^(-5))$value
  return(int)
}

argmax_fun_x <- function(p, d, rho,nu,alpha){
  w = rep(0,d)
  w[d] = 1
  weight <- matrix(w, nrow = 1)
  
  alpha <- matrix(alpha, ncol = 1)
  Omega <- diag(d)
  Omega[1:(d-1),d] = rho
  Omega[d,1:(d-1)] = rho
  Omega[which(Omega == 0)] = 0
  
  Omega_T <- weight%*%Omega%*%t(weight)
  omega <- sqrt(diag(diag(Omega)))
  Omega_bar <- solve(omega)%*%Omega%*%solve(omega)
  B <- solve(omega)%*%Omega%*%t(weight)
  alpha_T <- (sqrt(solve(Omega_T))*t(B)%*%alpha)/as.numeric(sqrt(1+t(alpha)%*%(Omega_bar - B%*%solve(Omega_T)%*%t(B))%*%alpha))
  thred <- qst(1-p, omega = sqrt(as.numeric(Omega_T)), alpha = as.numeric(alpha_T), nu = nu)
  
  optim_fun <- function(u) -con_den_x(u, thred, rho,nu, alpha)/p
  
  if(d == 2)
    argmax_p <- optimize(optim_fun, lower = 0, upper = 10000)$minimum
  if(d > 2)
    argmax_p <- DEoptim::DEoptim(optim_fun, lower = rep(0,d-1), 
                                 upper = rep(1000,d-1))$optim$bestmem
  return(c(argmax_p, thred))
}


set = cbind(c(1000,3000,3000), c(0.01,3/3000,1/3000))

cl <- parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
true_d3 <- foreach::foreach(i=1:nrow(set), 
                            .export = ls(envir = globalenv()), 
                            .combine = rbind,
                            .packages = c("mvtnorm","sn"), 
                            .errorhandling = "pass") %dopar% 
  argmax_fun_x(p = set[i,2], d = 3, rho = c(0.5,0.6), nu = 4, 
               alpha = c(1,5,0.5))
stopCluster(cl)

####################################################################


#### Data generation and estimation ################################
generate_points <- function(N, d, rho, nu, alpha, seed = 2020){
  set.seed(seed)
  Sig <- diag(d)
  Sig[1:(d-1),d] = rho
  Sig[d,1:(d-1)] = rho
  Sig[which(Sig == 0)] = 0
  Z <- rmst(N, Omega = Sig, alpha = alpha, nu = nu)
  return(Z)
  
}

alpha = c(1,5,0.5) ## skewness parameter
rho = c(0.6,0.4)
nu = 4
B = 1000 ## number of replications
d = 3

cl <- parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
out_d3 <- foreach::foreach(i=1:nrow(set), 
                           .export = ls(envir = globalenv()), 
                           .packages = c("mvtnorm", "sn"), 
                           .errorhandling = "pass") %dopar% {
                             est = matrix(NA, nrow = B, 
                                          ncol = (2*d-2))
                             for(j in 1:B){
                               
                               sample = generate_points(N = set[i,1], 
                                                        d, 
                                                        rho = rho, 
                                                        nu = nu, 
                                                        alpha = alpha, 
                                                        seed = j)
                               est[j,] = EVT_est(dat = sample, 
                                                 k = round(set[i,1]*150/3000), 
                                                 p = set[i,2])
                               
                             }
                             return(est)
                           }
stopCluster(cl)
####################################################################





#### Mixture of skew-t #############################################


#### Compute true value ############################################


##############################################################
#### Find the (1-p)-quantile of Y
## This function calculate the p upper quantile of Y
## Inputs: p: probability level
##         d: dimension of (X,Y)
##         nu: degrees of freedom
##         prob: pi_1 in the mixture model
##############################################################
thred_find <- function(p, d, nu, prob){
  w = rep(0,d)
  w[d] = 1
  weight <- matrix(w, nrow = 1)
  
  #### get dist of L and boundary
  alpha <- matrix(c(1,3), ncol = 1)
  Omega <- diag(d)
  Omega[which(Omega == 0)] = 0.6
  Omega_T1 <- weight%*%Omega%*%t(weight)
  omega <- sqrt(diag(diag(Omega)))
  Omega_bar <- solve(omega)%*%Omega%*%solve(omega)
  B <- solve(omega)%*%Omega%*%t(weight)
  alpha_T1 <- (sqrt(solve(Omega_T1))*t(B)%*%alpha)/as.numeric(sqrt(1+t(alpha)%*%(Omega_bar - B%*%solve(Omega_T1)%*%t(B))%*%alpha))
  
  alpha <- matrix(c(-1,3), ncol = 1)
  Omega <- diag(d)
  Omega[which(Omega == 0)] = 0.4
  Omega_T2 <- weight%*%Omega%*%t(weight)
  omega <- sqrt(diag(diag(Omega)))
  Omega_bar <- solve(omega)%*%Omega%*%solve(omega)
  B <- solve(omega)%*%Omega%*%t(weight)
  alpha_T2 <- (sqrt(solve(Omega_T2))*t(B)%*%alpha)/as.numeric(sqrt(1+t(alpha)%*%(Omega_bar - B%*%solve(Omega_T2)%*%t(B))%*%alpha))
  
  fun <- function(y){
    f = prob*pst(y, omega = sqrt(as.numeric(Omega_T1)), alpha = as.numeric(alpha_T1), nu = nu) +
      (1-prob)*pst(y, omega = sqrt(as.numeric(Omega_T2)), alpha = as.numeric(alpha_T2), nu = nu)
    return(f - (1-p))
  }
  thred = uniroot(fun, interval = c(0,100))$root
  return(thred)
}
##############################################################


con_den_x <- function(x,l, nu, prob){
  d <- length(x) + 1
  fun = function(y){
    Sig_1 <- Sig_2 <- diag(d)
    Sig_1[which(Sig_1 == 0)] <- 0.6
    Sig_2[which(Sig_2 == 0)] <- 0.4
    if(length(x) == 1) x = rep(x, length(y))
    else x = matrix(rep(x, length(y)), nrow = length(y), byrow = T)
    dat = cbind(x,y)
    return(dmst(dat, Omega = Sig_1, alpha = c(1,3), nu = nu, log = F)*prob + 
             dmst(dat, Omega = Sig_2, alpha = c(-1,3), nu = nu, log = F)*(1-prob))
  }
  int = integrate(fun, lower = l, upper = Inf, subdivisions = 1000, 
                  rel.tol = 10^(-5))$value
}

argmax_fun_x <- function(p, d, nu, prob){
  
  thred <- thred_find(p, d, nu, prob)
  
  optim_fun <- function(u) - con_den_x(u, thred, nu, prob)/p
  
  if(d == 2)
    argmax_p <- optimize(optim_fun, lower = 0, upper = 10000)$minimum
  if(d > 2)
    argmax_p <- DEoptim::DEoptim(optim_fun, lower = rep(0,d-1), 
                                 upper = rep(1000,d-1))$optim$bestmem
  return(c(argmax_p, thred))
}


set = cbind(rep(c(1000,3000,3000),2), 
            rep(c(0.01,3/3000,1/3000),2), 
            rep(c(0.3,0.6), each = 3))

cl <- parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
true_d2 <- foreach::foreach(i=1:nrow(set), 
                            .export = ls(envir = globalenv()), 
                            .combine = rbind,
                            .packages = c("mvtnorm","sn"), 
                            .errorhandling = "pass") %dopar% 
  argmax_fun_x(p = set[i,2], d = 2, nu = 4, prob = set[i,3])
stopCluster(cl)

####################################################################


#### Data generation and estimation ################################

generate_points <- function(N, d, nu, prob, seed){
  set.seed(seed)
  id = sample(1:2, size = N, prob = c(prob, 1-prob), replace = T)
  Sig_1 = Sig_2 <- diag(d)
  Sig_1[which(Sig_1 == 0)] = 0.6
  Sig_2[which(Sig_2 == 0)] = 0.4
  set.seed(seed)
  X = rmst(N, Omega = Sig_1, alpha = c(1,3), nu = nu)
  ind = which(id == 2)
  X[ind,] = rmst(length(ind), Omega = Sig_2, alpha = c(-1,3), nu = nu)
  return(X)
}


nu = 4
B = 1000 ## number of replications
d = 2

cl <- parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
out_d2 <- foreach::foreach(i=1:nrow(set), 
                           .export = ls(envir = globalenv()), 
                           .packages = c("mvtnorm","sn"), 
                           .errorhandling = "pass") %dopar% {
                             est = matrix(NA, nrow = B, 
                                          ncol = (2*d-2))
                             for(j in 1:B){
                               
                               sample = generate_points(N = set[i,1], 
                                                        d, nu, 
                                                        prob = set[i,3], 
                                                        seed = j)
                               est[j,] = EVT_est(dat = sample, 
                                                 k = round(set[i,1]*150/3000), 
                                                 p = set[i,2])
                               
                             }
                             return(est)
                           }
stopCluster(cl)


#### Bivariate logistic model ######################################


#### Compute true value ############################################
con_den_x <- function(x,l, theta, alpha){
  fun = function(y){
    d <- length(x) + 1
    if(length(x) == 1) x = rep(x, length(y))
    else x = matrix(rep(x, length(y)), nrow = length(y), byrow = T)
    dat = cbind(x,y)
    return(dmvevd(dat, dep = theta, d = d, model = "log",
                  mar = c(1,1/alpha,1/alpha)))
  }
  int = integrate(fun, lower = l, upper = Inf, subdivisions = 1000, 
                  rel.tol = 10^(-5))$value
  return(int)
}

argmax_fun_x <- function(p, d, theta, alpha){
  thred = qfrechet(1-p, shape = alpha)
  
  optim_fun <- function(u) -log(con_den_x(u, thred, theta, alpha))
  
  if(d == 2)
    argmax_p <- nlm(optim_fun, p = (alpha/(1+alpha))^(1/alpha))$estimate
  if(d > 2)
    argmax_p <- DEoptim::DEoptim(optim_fun, lower = rep(0,d-1), 
                                 upper = rep(1000,d-1))$optim$bestmem
  return(c(argmax_p, thred))
}


set = cbind(rep(c(1000,3000,3000),2), 
            rep(c(0.01,3/3000,1/3000),2), 
            rep(c(0.35,0.6), each = 3))

cl <- parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
true_d2 <- foreach::foreach(i=1:nrow(set), 
                            .export = ls(envir = globalenv()), 
                            .combine = rbind,
                            .packages = c("mvtnorm","evd"), 
                            .errorhandling = "pass") %dopar% 
  argmax_fun_x(p = set[i,2], d = 2, theta = set[i,3], alpha = 3)
stopCluster(cl)

####################################################################


#### Data generation and estimation ################################

generate_points <- function(N, d, theta, alpha, seed = 2020){
  set.seed(seed)
  
  X <- rmvevd(n = N, dep = theta, model = "log", d = d,
              mar = c(1,1/alpha,1/alpha))
  
  return(X)
  
}

alpha = 3 ## shape parameter
B = 1000 ## number of replications
d = 2

cl <- parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
out_d2 <- foreach::foreach(i=1:nrow(set), 
                           .export = ls(envir = globalenv()), 
                           .packages = c("mvtnorm", "evd"), 
                           .errorhandling = "pass") %dopar% {
                             est = matrix(NA, nrow = B, 
                                          ncol = (2*d-2))
                             for(j in 1:B){
                               sample = generate_points(N = set[i,1], 
                                                        d,
                                                        theta = set[i,3], 
                                                        alpha = alpha, 
                                                        seed = j)
                               est[j,] = EVT_est(dat = sample, 
                                                 k = round(set[i,1]*350/3000), 
                                                 p = set[i,2])
                               
                             }
                             return(est)
                           }
stopCluster(cl)