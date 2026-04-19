####################################################################
#### Stress scenario estimation ##################
path = getwd()
source(paste(path, "/code/Functions.R", sep = ""))

#### Multivariate t distribution ###################################


#### Compute true value ############################################

##############################################################
## This function provides the conditional density of X 
## given L>=l
## Inputs: x: value of quantile
##         l: threshold
##         weight: weight vector to determine L
##         rho: vector of (scaled) correlation between Xi and Xj
##         nu: degrees of freedom
##############################################################

con_den = function(x,l,weight, rho, nu){
  d = length(weight)
  if(sum(weight*x) < l) f = -10^(100)
  if(sum(weight*x) >= l) {
    Sig = diag(d)
    Sig[which(Sig == 0)] = rho
    f = dmvt(x, sigma = Sig, df = nu)
  }
  return(f)
}

##############################################################
#### This function computes the true value m(p)
## Inputs: rho: vector of (scaled) correlation between Xi
##         and Xj
##         weight: weight vector to determine L
##         nu: degrees of freedom
##         p: probability of the upper quantile
##############################################################
argmax_fun = function(p,weight,rho,nu){
  d = length(weight)
  Sig = diag(d)
  Sig[which(Sig == 0)] = rho
  weight = matrix(weight, nrow = 1)
  thred = qt(1-p, nu)*sqrt(weight%*%Sig%*%t(weight))
  
  optim_fun = function(u) - con_den(u, thred, weight,rho,nu)
  
  set.seed(1234)
  argmax_p = DEoptim::DEoptim(optim_fun, lower = rep(0,d), 
                               upper = rep(1000,d))$optim$bestmem
  
  return(c(argmax_p, thred))
}


##############################################################
set = cbind(rep(c(3000,3000), each=3), 
            rep(c(3/3000,1/3000), each = 3),
            rep(c(0.1,0.5,0.9), 2))

cl = parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
true_d4 = foreach::foreach(i=1:nrow(set), 
                            .export = ls(envir = globalenv()), 
                            .packages = c("mvtnorm"), 
                            .combine = rbind, 
                            .errorhandling = "pass") %dopar% 
  argmax_fun(p = set[i,2], weight = c(0.5,0.2,0.2,0.1), 
             rho = set[i,3], nu = 4)
stopCluster(cl)

####################################################################


#### Data generation and estimation ################################

##############################################################
## This function provides generate random samples of X 
## from multivariate t distribution
## Inputs: N: sample size
##         d: dimension of X
##         rho: vector of (scaled) correlation between Xi and Xj
##         nu: degrees of freedom
##         seed: seed of the random generation
##############################################################
generate_points = function(N, d, rho, nu, seed = 2020){
  set.seed(seed)
  
  Sig = diag(d)
  Sig[which(Sig == 0)] = rho
  Z = rmvt(N, sigma = Sig, df = nu)
  
  return(Z)
}
##############################################################
d = 4
nu = 4
weight = c(0.5,0.2,0.2,0.1)
B = 1000 ## number of replications

cl = parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
out_d4 = foreach::foreach(i=1:nrow(set), 
                          .export = ls(envir = globalenv()), 
                          .packages = c("mvtnorm","purrr"), 
                          .errorhandling = "pass") %dopar% {
                            EVT = matrix(NA, nrow = 100000, 
                                         ncol = d)
                            GKK = matrix(NA, nrow = 100000, 
                                             ncol = d)
                            for(j in 1:100000){
                              
                              sample = generate_points(N = set[i,1], d, 
                                                       rho = set[i,3], 
                                                       nu = nu, 
                                                       seed = j)
                              L = sample%*%matrix(weight, ncol = 1)
                              sample = cbind(sample, L)
                              GKK[j,] = GKK_est(data = sample, 
                                              boundary = true_d4[i,5])[1:d]
                              EVT[j,] = EVT_est(dat = sample, 
                                                k = round(150/3000*set[i,1]), 
                                                p = set[i,2])[(d+2):(2*d+1)]
                              
                              if(nrow(na.omit(GKK)) == B) {
                                
                                GKK = GKK[1:j, ]
                                EVT = EVT[1:j, ]
                                
                                break
                              }
                            }
                            est = cbind(EVT,GKK)
                            return(est)
                          }
stopCluster(cl)

####################################################################





####################################################################


#### Multivariate skew-t distribution ##############################

#### Compute true value ############################################

con_den = function(x,l, weight, rho, nu, alpha){
  d = length(weight)
  if(sum(weight*x) < l) f = -10^(100)
  if(sum(weight*x) >= l) {
    Omega = diag(d)
    Omega[which(Omega == 0)] = rho
    f = dmst(x, Omega = Omega, alpha = alpha, nu = nu)
  }
  return(f)
}

argmax_fun = function(p, weight, rho, nu, alpha){
  d = length(weight)
  weight = matrix(weight, nrow = 1)
  
  #### get dist of L and boundary
  alpha = matrix(alpha, ncol = 1)
  Omega = diag(d)
  Omega[which(Omega == 0)] = rho
  Omega_T = weight%*%Omega%*%t(weight)
  omega = sqrt(diag(diag(Omega)))
  Omega_bar = solve(omega)%*%Omega%*%solve(omega)
  B = solve(omega)%*%Omega%*%t(weight)
  alpha_T = (sqrt(solve(Omega_T))*t(B)%*%alpha)/as.numeric(sqrt(1+t(alpha)%*%(Omega_bar - B%*%solve(Omega_T)%*%t(B))%*%alpha))
  thred = qst(1-p, omega = sqrt(as.numeric(Omega_T)), alpha = as.numeric(alpha_T), nu = nu)
  
  optim_fun = function(u) - con_den(u, thred, weight, alpha = alpha, rho = rho, nu = nu)
  
  set.seed(1234)
  argmax_p = DEoptim::DEoptim(optim_fun, lower = rep(0,d), upper = rep(1000,d))$optim$bestmem
  
  return(c(argmax_p, thred))
}

##############################################################
set = cbind(rep(c(3000,3000), each=3), 
            rep(c(3/3000,1/3000), each = 3),
            rep(c(0.1,0.5,0.9), 2))

cl = parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
true_d4 = foreach::foreach(i=1:nrow(set), 
                           .export = ls(envir = globalenv()), 
                           .packages = c("mvtnorm", "sn"), 
                           .combine = rbind, 
                           .errorhandling = "pass") %dopar% 
  argmax_fun(p = set[i,2], weight = c(0.5,0.2,0.2,0.1), 
             rho = set[i,3], nu = 4, alpha = c(3,1,3,-1))
stopCluster(cl)

####################################################################


#### Data generation and estimation ################################

generate_points = function(N, d, rho, nu, alpha, seed = 2020){
  set.seed(seed)
  Sig = diag(d)
  Sig[which(Sig == 0)] = rho
  Z = rmst(N, Omega = Sig, alpha = alpha, nu = nu)
  return(Z)
}

##############################################################
d = 4
nu = 4
alpha = c(3,1,3,-1)  ## skewness parameter
weight = c(0.5,0.2,0.2,0.1)
B = 1000 ## number of replications

cl = parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
out_d4 = foreach::foreach(i=1:nrow(set), 
                          .export = ls(envir = globalenv()), 
                          .packages = c("mvtnorm", "sn","purrr"), 
                          .errorhandling = "pass") %dopar% {
                            EVT = matrix(NA, nrow = 100000, 
                                         ncol = d)
                            GKK = matrix(NA, nrow = 100000, 
                                         ncol = d)
                            for(j in 1:100000){
                              
                              sample = generate_points(N = set[i,1], d, 
                                                       rho = set[i,3], 
                                                       nu = nu, alpha = alpha,
                                                       seed = j)
                              L = sample%*%matrix(weight, ncol = 1)
                              sample = cbind(sample, L)
                              GKK[j,] = GKK_est(data = sample, 
                                                boundary = true_d4[i,5])[1:d]
                              EVT[j,] = EVT_est(dat = sample, 
                                                k = round(200/3000*set[i,1]), 
                                                p = set[i,2])[(d+2):(2*d+1)]
                              if(nrow(na.omit(GKK)) == B) {
                                GKK = GKK[1:j, ]
                                EVT = EVT[1:j, ]
                                break
                              }
                            }
                            est = cbind(EVT,GKK)
                            return(est)
                          }
stopCluster(cl)


####################################################################


#### Bivariate logistic model ######################################

#### Compute true value ############################################

con_den = function(x,l, weight, theta, alpha){
  d = length(weight)
  if(sum(weight*x) < l) f = -10^(100)
  if(sum(weight*x) >= l) {
    f = evd::dbvevd(x = x, dep = theta, model = "log", mar1 = c(1,1/alpha,1/alpha))
  }
  return(f)
}

argmax_fun = function(p, theta, alpha, weight, thred){
  d = length(weight)
  
  optim_fun = function(u) - con_den(u, thred, weight, theta, alpha)
  
  argmax_p = DEoptim::DEoptim(optim_fun, lower = rep(0,d), 
                               upper = rep(1000,d))$optim$bestmem
  
  return(c(argmax_p, thred))
}

##############################################################
set = cbind(rep(c(3000,3000), each=3), 
            rep(c(3/3000,1/3000), each = 3),
            rep(c(0.15, 0.35, 0.55), 2))

thred = c(9.97900, 9.87327, 9.61947,
           14.39377, 14.24097, 13.87315)  ## calculated from Matlab

cl = parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
true_d2 = foreach::foreach(i=1:nrow(set), 
                            .export = ls(envir = globalenv()), 
                            .packages = c("mvtnorm"), 
                            .combine = rbind, .errorhandling = "pass") %dopar% 
  argmax_fun(p = set[i,2],theta = set[i,3], alpha = 3, 
             weight = c(0.7,0.3), thred = thred[i])
stopCluster(cl)
####################################################################


#### Data generation and estimation ################################

generate_points = function(N, d, theta, alpha, seed = 2020){
  
  set.seed(seed)
  X = evd::rbvevd(n = N, dep = theta, model = "log", 
                   mar1 = c(1,1/alpha,1/alpha))
  
  return(X)
}

##############################################################
d = 2
alpha = 3 ##  shape parameter
weight = c(0.7, 0.3)
B = 1000 ## number of replications


cl = parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
out_d2 = foreach::foreach(i=1:nrow(set), 
                          .export = ls(envir = globalenv()), 
                          .packages = c("mvtnorm", "sn","purrr"), 
                          .errorhandling = "pass") %dopar% {
                            EVT = matrix(NA, nrow = 100000, 
                                         ncol = d)
                            GKK = matrix(NA, nrow = 100000, 
                                         ncol = d)
                            for(j in 1:100000){
                              
                              sample = generate_points(N = set[i,1], d, 
                                                       theta = set[i,3], 
                                                       alpha = alpha,
                                                       seed = j)
                              L = sample%*%matrix(weight, ncol = 1)
                              sample = cbind(sample, L)
                              GKK[j,] = GKK_est(data = sample, 
                                                boundary = true_d2[i,3])[1:2]
                              EVT[j,] = EVT_est(dat = sample, 
                                                k = round(450/3000*set[i,1]), 
                                                p = set[i,2])[4:5]
                              if(nrow(na.omit(GKK)) == B) {
                                
                                GKK = GKK[1:j, ]
                                EVT = EVT[1:j, ]
                                
                                break
                              }
                            }
                            est = cbind(EVT,GKK)
                            return(est)
                          }
stopCluster(cl)

####################################################################
