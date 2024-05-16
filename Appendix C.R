####################################################################
#### Simulation study in Appendix c#################################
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

con_den <- function(x,l,weight, rho, nu){
  d <- length(weight)
  if(sum(weight*x) < l) f = -10^(100)
  if(sum(weight*x) >= l) {
    Sig <- diag(d)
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
argmax_fun <- function(p,weight,rho,nu){
  d <- length(weight)
  Sig <- diag(d)
  Sig[which(Sig == 0)] <- rho
  weight <- matrix(weight, nrow = 1)
  thred <- qt(1-p, nu)*sqrt(weight%*%Sig%*%t(weight))
  
  optim_fun <- function(u) - con_den(u, thred, weight,rho,nu)
  
  set.seed(1234)
  argmax_p <- DEoptim::DEoptim(optim_fun, lower = rep(0,d), 
                               upper = rep(1000,d))$optim$bestmem
  
  return(c(argmax_p, thred))
}


##############################################################
set = cbind(rep(c(1000,3000,3000), each=3), 
            rep(c(0.01,3/3000,1/3000), each = 3),
            rep(c(0.1,0.5,0.9), 3))

cl <- parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
true_d4 <- foreach::foreach(i=1:nrow(set), 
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
generate_points <- function(N, d, rho, nu, seed = 2020){
  set.seed(seed)
  
  Sig <- diag(d)
  Sig[which(Sig == 0)] = rho
  Z <- rmvt(N, sigma = Sig, df = nu)
  
  return(Z)
}
##############################################################
d = 4
nu = 4
weight = c(0.5,0.2,0.2,0.1)
B = 1000 ## number of replications

cl <- parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
out_d4 = foreach::foreach(i=1:nrow(set), 
                          .export = ls(envir = globalenv()), 
                          .packages = c("mvtnorm"), 
                          .errorhandling = "pass") %dopar% {
                            EVT = matrix(NA, nrow = B, 
                                         ncol = 2*d)
                            GKK = matrix(NA, nrow = B, 
                                             ncol = d+1)
                            for(j in 1:100000){
                              
                              sample = generate_points(N = set[i,1], d, 
                                                       rho = set[i,3], 
                                                       nu = nu, 
                                                       seed = j)
                              L = sample%*%matrix(weight, ncol = 1)
                              sample = cbind(sample, L)
                              GKK[j,] = GKK_est(data = sample, 
                                              weight = weight, 
                                              boundary = true_d4[i,5])
                              
                              EVT[j,] = EVT_est(dat = sample, 
                                                weight = weight, 
                                                k = k, p = lp)
                              
                              if(nrow(na.omit(EL)) == N_sim) {
                                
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