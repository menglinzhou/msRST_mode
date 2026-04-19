####################################################################
#### Simulation study in Section 4.2 ###############################
path = getwd()
source(paste(path, "/code/Functions.R", sep = ""))

#### Multivariate t distribution ###################################

#### Compute true value ############################################

##############################################################
## This function provides the conditional density of X 
## given Y>=l
## Inputs: x: value of quantile
##         l: threshold
##         rho: vector of (scaled) correlation between X and Y
##         nu: degrees of freedom
##############################################################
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

##############################################################
#### This function computes the true value m(p)
## Inputs: rho: vector of (scaled) correlation between X and Y
##         nu: degrees of freedom
##         p: probability of the upper quantile
##         d: dimension of (X,Y)
##############################################################
argmax_fun_x = function(p, d, rho,nu){
  thred = qt(1-p, nu)
  
  optim_fun = function(u) -con_den_x(u, thred, rho,nu)/p
  
  if(d == 2)
    argmax_p = nlm(optim_fun, p = 0)$minimum
  if(d > 2)
    argmax_p = DEoptim::DEoptim(optim_fun, lower = rep(0,d-1), 
                                 upper = rep(100,d-1))$optim$bestmem
  return(c(argmax_p, thred))
}


##############################################################
set = cbind(c(3000,3000), c(3/3000,1/3000))

cl = parallel::makeCluster(getOption('cl.cores', 2))
doParallel::registerDoParallel(cl)
true_d4 = foreach::foreach(i=1:nrow(set), .export = ls(envir = globalenv()), 
                            .combine = rbind,
                            .packages = c("mvtnorm"), .errorhandling = "pass") %dopar% 
  argmax_fun_x(p = set[i,2], d = 4, rho = c(0.5,0.3,0.2), nu = 4)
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
generate_points = function(N, d, rho, nu, seed = 2020){
  set.seed(seed)
  
  Sig = diag(d)
  Sig[1:(d-1),d] = rho
  Sig[d,1:(d-1)] = rho
  Sig[which(Sig == 0)] = 0.5
  Z = rmvt(N, sigma = Sig, df = nu)
  
  return(Z)
}
##############################################################

rho = c(0.5,0.3,0.2)
nu = 4
B = 1000 ## number of replications
d = 4

cl = parallel::makeCluster(getOption('cl.cores', 2))
doParallel::registerDoParallel(cl)
out_d4 = foreach::foreach(i=1:nrow(set), 
                           .export = ls(envir = globalenv()), 
                           .packages = c("mvtnorm","purrr"), 
                           .errorhandling = "pass") %dopar% {
                             est = matrix(NA, nrow = B, 
                                          ncol = (2*d-1))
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



#### Multivariate skew-t distribution ##############################

#### Compute true value ############################################
con_den_x = function(x,l, rho, nu, alpha){
  fun = function(y){
    d = length(x) + 1
    Sig = diag(d)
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

argmax_fun_x = function(p, d, rho,nu,alpha){
  w = rep(0,d)
  w[d] = 1
  weight = matrix(w, nrow = 1)
  
  alpha = matrix(alpha, ncol = 1)
  Omega = diag(d)
  Omega[1:(d-1),d] = rho
  Omega[d,1:(d-1)] = rho
  Omega[which(Omega == 0)] = 0
  
  Omega_T = weight%*%Omega%*%t(weight)
  omega = sqrt(diag(diag(Omega)))
  Omega_bar = solve(omega)%*%Omega%*%solve(omega)
  B = solve(omega)%*%Omega%*%t(weight)
  alpha_T = (sqrt(solve(Omega_T))*t(B)%*%alpha)/as.numeric(sqrt(1+t(alpha)%*%(Omega_bar - B%*%solve(Omega_T)%*%t(B))%*%alpha))
  thred = qst(1-p, omega = sqrt(as.numeric(Omega_T)), alpha = as.numeric(alpha_T), nu = nu)
  
  optim_fun = function(u) -con_den_x(u, thred, rho,nu, alpha)/p
  
  if(d == 2)
    argmax_p = optimize(optim_fun, lower = 0, upper = 100)$minimum
  if(d > 2)
    argmax_p = DEoptim::DEoptim(optim_fun, lower = rep(0,d-1), 
                                upper = rep(100,d-1))$optim$bestmem
  return(c(argmax_p, thred))
}


set = cbind(c(3000,3000), c(3/3000,1/3000))

cl = parallel::makeCluster(getOption('cl.cores', 2))
doParallel::registerDoParallel(cl)
true_d4 = foreach::foreach(i=1:nrow(set), 
                           .export = ls(envir = globalenv()), 
                           .combine = rbind,
                           .packages = c("mvtnorm","sn"), 
                           .errorhandling = "pass") %dopar% 
  argmax_fun_x(p = set[i,2], d = 4, rho = c(0.5,0.6,0.6), nu = 4, 
               alpha = c(1,3,-1,0))
stopCluster(cl)

####################################################################



#### Data generation and estimation ################################
##############################################################
## This function provides generate random samples 
## from multivariate skew-t distribution
## Inputs: N: sample size
##         d: dimension of (X,Y)
##         rho: vector of (scaled) correlation between X and Y
#3         alpha: shape parameter
##         nu: degrees of freedom
##         seed: seed of the random generation
##############################################################
generate_points = function(N, d, rho, nu, alpha, seed = 2020){
  set.seed(seed)
  Sig = diag(d)
  Sig[1:(d-1),d] = rho
  Sig[d,1:(d-1)] = rho
  Sig[which(Sig == 0)] = 0
  Z = rmst(N, Omega = Sig, alpha = alpha, nu = nu)
  return(Z)
}

alpha = c(1,3,-1,0) ## skewness parameter
rho = c(0.5,0.6,0.6)
nu = 4
B = 1000 ## number of replications
d = 4

cl = parallel::makeCluster(getOption('cl.cores', 2))
doParallel::registerDoParallel(cl)
out_d4 = foreach::foreach(i=1:nrow(set), 
                          .export = ls(envir = globalenv()), 
                          .packages = c("mvtnorm", "sn","purrr"), 
                          .errorhandling = "pass") %dopar% {
                            est = matrix(NA, nrow = B, 
                                         ncol = (2*d-1))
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