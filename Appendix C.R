####################################################################
#### Simulation study in Appendix C ################################
path = ".../"
source(paste(path, "Functions.R", sep = ""))

#### Multivariate t distribution ###################################


#### Compute true value ############################################

##############################################################
## This function provides the conditional density of X 
## given Y>=l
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
#### compute the true value m(p)
## This function provides the conditional density of X 
## given Y>=U(1/p)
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
set = cbind(rep(c(1000,3000,3000), each=3), 
            rep(c(0.01,3/3000,1/3000), each = 3),
            rep(c(0.1,0.5,0.9), 3))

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
                          .packages = c("mvtnorm"), 
                          .errorhandling = "pass") %dopar% {
                            EVT = matrix(NA, nrow = 100000, 
                                         ncol = 2*d)
                            GKK = matrix(NA, nrow = 100000, 
                                             ncol = d+1)
                            for(j in 1:100000){
                              
                              sample = generate_points(N = set[i,1], d, 
                                                       rho = set[i,3], 
                                                       nu = nu, 
                                                       seed = j)
                              L = sample%*%matrix(weight, ncol = 1)
                              sample = cbind(sample, L)
                              GKK[j,] = GKK_est(data = sample, 
                                              boundary = true_d4[i,5])
                              
                              EVT[j,] = EVT_est(dat = sample, 
                                                k = round(150/3000*set[i,1]), 
                                                p = set[i,2])
                              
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
set = cbind(rep(c(1000,3000,3000), each=3), 
            rep(c(0.01,3/3000,1/3000), each = 3),
            rep(c(0.1,0.5,0.9), 3))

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
                          .packages = c("mvtnorm", "sn"), 
                          .errorhandling = "pass") %dopar% {
                            EVT = matrix(NA, nrow = 100000, 
                                         ncol = 2*d)
                            GKK = matrix(NA, nrow = 100000, 
                                         ncol = d+1)
                            for(j in 1:100000){
                              
                              sample = generate_points(N = set[i,1], d, 
                                                       rho = set[i,3], 
                                                       nu = nu, alpha = alpha,
                                                       seed = j)
                              L = sample%*%matrix(weight, ncol = 1)
                              sample = cbind(sample, L)
                              GKK[j,] = GKK_est(data = sample, 
                                                boundary = true_d4[i,5])
                              
                              EVT[j,] = EVT_est(dat = sample, 
                                                k = round(200/3000*set[i,1]), 
                                                p = set[i,2])
                              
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
set = cbind(rep(c(1000,3000,3000), each=3), 
            rep(c(0.01,3/3000,1/3000), each = 3),
            rep(c(0.15, 0.35, 0.55), 3))

thred = c(4.62502, 4.57728, 4.46619,
           9.97900, 9.87327, 9.61947,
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
                          .packages = c("mvtnorm", "sn"), 
                          .errorhandling = "pass") %dopar% {
                            EVT = matrix(NA, nrow = 100000, 
                                         ncol = 2*d)
                            GKK = matrix(NA, nrow = 100000, 
                                         ncol = d+1)
                            for(j in 1:100000){
                              
                              sample = generate_points(N = set[i,1], d, 
                                                       theta = set[i,3], 
                                                       alpha = alpha,
                                                       seed = j)
                              L = sample%*%matrix(weight, ncol = 1)
                              sample = cbind(sample, L)
                              GKK[j,] = GKK_est(data = sample, 
                                                boundary = true_d2[i,3])
                              
                              EVT[j,] = EVT_est(dat = sample, 
                                                k = round(450/3000*set[i,1]), 
                                                p = set[i,2])
                              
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





#### Mixture of skew-t #############################################

#### Compute true value ############################################

con_den = function(x,l, weight, rho_1, rho_2,nu,alpha_1, 
                    alpha_2, prob){
  d = length(weight)
  if(sum(weight*x) < l) f = -10^(100)
  if(sum(weight*x) >= l) {
    Sig_1 = Sig_2 = diag(d)
    Sig_1[which(Sig_1 == 0)] = rho_1
    Sig_2[which(Sig_2 == 0)] = rho_2
    f = dmst(x, Omega = Sig_1, alpha = alpha_1, nu = nu, 
             log = F)*prob + 
      dmst(x, Omega = Sig_2, alpha = alpha_2, nu = nu, 
           log = F)*(1-prob)
  }
  return(f)
}

argmax_fun = function(p,rho_1, rho_2,nu,alpha_1, alpha_2, weight, 
                       thred, prob){
  
  d = length(weight)
  
  optim_fun = function(u) - con_den(u, thred, weight, rho_1, rho_2,nu,
                                     alpha_1, alpha_2, prob)
  
  argmax_p = DEoptim::DEoptim(optim_fun, lower = rep(0,d), 
                               upper = rep(1000,d))$optim$bestmem
  
  return(c(argmax_p, thred))
}
##############################################################

set = expand.grid(rho_1 = 0.1, weight = c(0.2, 0.4, 0.6, 0.8), 
                  level = 3/3000)

thred = c(8.088146344567642, 7.922614540315806, 
          7.935787702322404, 8.148571296498746)

cl = parallel::makeCluster(getOption('cl.cores', 6))
doParallel::registerDoParallel(cl)
true_d2 = foreach::foreach(i=1:nrow(set), .export = ls(envir = globalenv()), 
                            .packages = c("mvtnorm","sn"), 
                            .combine = rbind, .errorhandling = "pass") %dopar% 
  argmax_fun(p = set[i,3],rho_1 = set[i,1], rho_2 = (1-set[i,1]), nu = 4,
             alpha_1 = c(3,1), alpha_2 = c(3,-1), 
             weight = c(set[i,2], 1-set[i,2]), 
             thred = thred[i], prob = 0.3)
stopCluster(cl)



####################################################################


#### Data generation and estimation ################################

generate_points = function(N, d, rho_1, rho_2, alpha_1, 
                            alpha_2, nu, prob, seed){
  set.seed(seed)
  id = sample(1:2, size = N, prob = c(prob, 1-prob), 
              replace = T)
  Sig_1 = Sig_2 = diag(d)
  Sig_1[which(Sig_1 == 0)] = rho_1
  Sig_2[which(Sig_2 == 0)] = rho_2
  set.seed(seed)
  X = rmst(N, Omega = Sig_1, alpha = alpha_1, nu = nu)
  ind = which(id == 2)
  X[ind,] = rmst(length(ind), Omega = Sig_2, 
                 alpha = alpha_2, nu = nu)
  return(X)
}

##############################################################
d = 2
nu = 4
B = 1000 ## number of replications


cl = parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
out_d2 = foreach::foreach(i=1:nrow(set), 
                          .export = ls(envir = globalenv()), 
                          .packages = c("mvtnorm", "sn"), 
                          .errorhandling = "pass") %dopar% {
                            EVT = matrix(NA, nrow = 100000, 
                                         ncol = 2*d)
                            GKK = matrix(NA, nrow = 100000, 
                                         ncol = d+1)
                            for(j in 1:100000){
                              
                              sample = generate_points(N = 3000, d = d, 
                                                       rho_1 = set[i,1], 
                                                       rho_2 = (1-set[i,1]),
                                                       alpha_1 = c(3,1), 
                                                       alpha_2 = c(3,-1), 
                                                       nu = nu, prob = 0.3, 
                                                       seed = j)
                              weight = c(set[i,2], 1-set[i,2])
                              L = sample%*%matrix(weight, ncol = 1)
                              sample = cbind(sample, L)
                              GKK[j,] = GKK_est(data = sample, 
                                                boundary = true_d2[i,3])
                              
                              EVT[j,] = EVT_est(dat = sample, 
                                                k = 250, 
                                                p = set[i,3])
                              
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