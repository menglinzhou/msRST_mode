####################################################################
#### Simulation study in Section 4##################################
path = ".../"
source(paste(path, "Functions.R", sep = ""))


#### Multivariate t distribution ###################################
#### Take 3d as example ############################################


#### Compute true value ############################################

##############################################################
#### conditional density of X given Y>=l
## This function provides the conditional density of X given Y>=l
## Inputs: rho: vector of correlation between X and Y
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
## This function provides the conditional density of X given Y>=l
## Inputs: rho: vector of correlation between X and Y
##         nu: degrees of freedom
##         p: probablity of the upper quantile
##         d: dimension of (X,Y)
##############################################################
argmax_fun_x <- function(p, d, rho,nu){
  thred <- qt(1-p, nu)
  
  optim_fun <- function(u) -con_den_x(u, thred, rho,nu)/p
  
  if(d == 2)
    argmax_p <- nlm(optim_fun)$minimum
  if(d > 2)
    argmax_p <- DEoptim::DEoptim(optim_fun, lower = rep(0,d-1), 
                                 upper = rep(1000,d-1))$optim$bestmem
  return(c(argmax_p, thred))
}


##############################################################
set = cbind(c(1000,3000,3000), c(0.01,3/3000,1/3000))

cl <- parallel::makeCluster(getOption('cl.cores', 10))
doParallel::registerDoParallel(cl)
true_d3 <- foreach::foreach(i=1:nrow(set), .export = ls(envir = globalenv()), 
                            .combine = rbind,
                            .packages = c("mvtnorm"), .errorhandling = "pass") %dopar% 
  argmax_fun_x(p = set[i,2], d = 3, rho = c(0.6,0.4), nu = 4)
stopCluster(cl)
####################################################################


#### Data generation and estimation ################################

##############################################################
#### generate random samples from multivariate t distribution
## This function provides generate random samples from multivariate t distribution
## Inputs: N: sample size
##         d: dimension of (X,Y)
##         rho: vector of correlation between X and Y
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
out_d3 <- foreach::foreach(i=1:nrow(set), .export = ls(envir = globalenv()), 
                           .packages = c("mvtnorm"), .errorhandling = "pass") %dopar% {
                             est = matrix(NA, nrow = B, ncol = (2*d-2))
                             for(j in 1:B){
                               
                              sample = generate_points(N = set[i,1], d, rho = rho, 
                                                        nu = nu, seed = j)
                              est[j,] = CEV_est(dat = sample, k = round(set[i,1]*150/3000), 
                                                p = set[i,2])
                               
                             }
                             return(est)
                           }
stopCluster(cl)

####################################################################





####################################################################


#### Multivariate skew-t distribution ##############################
#### Take 3d as example ############################################


