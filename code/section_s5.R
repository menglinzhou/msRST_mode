####################################################################
#### Analysis for weakly dependent cases in S5 #####################
path = getwd()
source(paste(path, "/code/Functions.R", sep = ""))

#### Case (i) ######################################################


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
##         mu: vector of location parameters of X
##############################################################
argmax_fun = function(p,weight,rho,nu, mu = 0){
  d = length(weight)
  if(length(mu) == 1) mu = rep(mu, d)
  Sig = diag(d)
  Sig[which(Sig == 0)] = rho
  weight = matrix(weight, nrow = 1)
  thred = as.numeric(qt(1-p, nu)*sqrt(weight%*%Sig%*%t(weight))) + sum(weight*mu)
  
  argmax_p = weight%*%Sig*(thred - sum(weight*mu))/as.numeric(weight%*%Sig%*%t(weight)) + mu
  
  return(c(argmax_p, thred))
}
##############################################################


weight = c(0.75,0.2,0.05)
mu = c(0,0,0)

## true Kendall's tau and upper tail dependence coefficient
## between each Xj and L
BiCopPar2Tau(family = 2, par = weight/sqrt(sum(weight^2)), par2 = 4)
BiCopPar2TailDep(family = 2, par = weight/sqrt(sum(weight^2)), 
                 par2 = 4)$upper

set = expand.grid(N = 3000, d = 3, rho = 0, nu = 4, 
                   lp = c(0.01, 3/3000, 1/3000))

cl = parallel::makeCluster(getOption('cl.cores', 6))
doParallel::registerDoParallel(cl)
true_d3 = foreach::foreach(i=1:nrow(set), 
                            .export = ls(envir = globalenv()), 
                            .packages = c("mvtnorm"), 
                            .combine = rbind, .errorhandling = "pass") %dopar% 
  argmax_fun(p = set[i,5], weight = weight, rho = set[i,3], 
             nu = set[i,4], mu = mu)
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
##         mu: vector of location parameters of X
##         seed: seed of the random generation
##############################################################

generate_points = function(N, d, rho, nu, mu = 0, seed = 2020){
  set.seed(seed)
  if(length(mu) == 1) mu = rep(mu, d)
  Sig = diag(d)
  Sig[which(Sig == 0)] = rho
  Z = mvtnorm::rmvt(N, sigma = Sig, delta = mu, df = nu)
  return(Z)
}
##############################################################
B = 1000 ## number of replications
d = set[1,2]


cl = parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
out = foreach::foreach(i=1:nrow(set), 
                         .export = ls(envir = globalenv()), 
                         .packages = c("mvtnorm","purrr"), 
                         .errorhandling = "pass") %dopar% {
                            joint = matrix(NA, nrow = B, 
                                         ncol = d)
                            remove = matrix(NA, nrow = B, 
                                         ncol = d)
                            for(j in 1:B){
                              
                              sample = generate_points(N = set[i,1], 
                                                       d = d, 
                                                       rho = set[i,3], 
                                                       nu = set[i,4], 
                                                       mu = mu,
                                                       seed = j)
                              L = sample%*%matrix(weight, ncol = 1)
                              sample = cbind(sample, L)
                              joint[j,] = EVT_est(dat = sample, 
                                                  k = 150, 
                                                  p = set[i,5])[(d+2):(2*d+1)]
                              
                              remove[j,1:2] = EVT_est(dat = sample[,-3], 
                                                k = 150, 
                                                p = set[i,5])[(d+1):(2*d-1)]
                              remove[j,3] = emp_argmax(sample[,3])
                            
                            }
                            est = cbind(joint, remove)
                            return(est)
                          }
stopCluster(cl)

####################################################################





#### Case (ii) #####################################################

#### Compute true value ############################################

weight = c(0.75,0.24,0.01)
mu = c(0,0,0.5)

## true Kendall's tau and upper tail dependence coefficient
## between each Xj and L
BiCopPar2Tau(family = 2, par = weight/sqrt(sum(weight^2)), par2 = 4)
BiCopPar2TailDep(family = 2, par = weight/sqrt(sum(weight^2)), 
                 par2 = 4)$upper

set = expand.grid(N = 3000, d = 3, rho = 0, nu = 4, 
                  lp = c(0.01, 3/3000, 1/3000))

cl = parallel::makeCluster(getOption('cl.cores', 6))
doParallel::registerDoParallel(cl)
true_d3 = foreach::foreach(i=1:nrow(set), 
                           .export = ls(envir = globalenv()), 
                           .packages = c("mvtnorm"), 
                           .combine = rbind, .errorhandling = "pass") %dopar% 
  argmax_fun(p = set[i,5], weight = weight, rho = set[i,3], 
             nu = set[i,4], mu = mu)
stopCluster(cl)

####################################################################



#### Data generation and estimation ################################

B = 1000 ## number of replications
d = set[1,2]

cl = parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
out = foreach::foreach(i=1:nrow(set), 
                       .export = ls(envir = globalenv()), 
                       .packages = c("mvtnorm","purrr"), 
                       .errorhandling = "pass") %dopar% {
                         joint = matrix(NA, nrow = B, 
                                        ncol = d)
                         remove = matrix(NA, nrow = B, 
                                         ncol = d)
                         for(j in 1:B){
                           
                           sample = generate_points(N = set[i,1], 
                                                    d = d, 
                                                    rho = set[i,3], 
                                                    nu = set[i,4], 
                                                    mu = mu,
                                                    seed = j)
                           L = sample%*%matrix(weight, ncol = 1)
                           sample = cbind(sample, L)
                           joint[j,] = EVT_est(dat = sample, 
                                               k = 150, 
                                               p = set[i,5])[(d+2):(2*d+1)]
                           
                           remove[j,1:2] = EVT_est(dat = sample[,-3], 
                                                   k = 150, 
                                                   p = set[i,5])[(d+1):(2*d-1)]
                           remove[j,3] = emp_argmax(sample[,3])
                           
                         }
                         est = cbind(joint, remove)
                         return(est)
                       }
stopCluster(cl)

####################################################################


#### Case (iii) ####################################################


#### Compute true value ############################################

##############################################################
## This function provides the joint density of X 
## Inputs: x: vector or matrix of quantiles
##         RVM: An RVineMatrix() object of (X,L) including the 
##              structure and the pair-copula families and parameters
##         nu: degrees of freedom
##         mu: location parameters of the marginal distribution
##############################################################

joint_den_x = function(x, RVM, nu, mu = 0){
  d = length(RVM$names)
  if(length(mu) == 1) mu = rep(mu, d)
  x = matrix(x, ncol = d)
  uvec = dmargin = x
  for(i in 1:d){
    uvec[,i] = pt(x[,i] - mu[i], df = nu)
    dmargin[,i] = dt(x[,i] - mu[i], df = nu)}
  prod_margin = apply(dmargin, MARGIN = 1, FUN = prod)
  re = RVinePDF(uvec, RVM)*prod_margin
  return(re)
}

##############################################################
## This function provides the conditional density of X 
## given L>=l
## Inputs: x: value of quantile
##         thred: threshold l
##         RVM: An RVineMatrix() object of (X,L) including the 
##              structure and the pair-copula families and parameters
##         weight: weight vector to determine L
##         nu: degrees of freedom
##         mu: location parameters of the marginal distribution
##############################################################

con_den = function(x, thred, RVM, nu, mu = 0, weight){
  if(sum(weight*x) < thred) f = 0
  if(sum(weight*x) >= thred) {
    f = joint_den_x(x, RVM, nu, mu = mu)
  }
  return(f)
}

##############################################################
#### This function computes the true value m_tilde(l)
## Inputs: thred: threshold l
##         weight: weight vector to determine L
##         nu: degrees of freedom
##         RVM: An RVineMatrix() object of (X,L) including the 
##              structure and the pair-copula families and parameters
##         mu: location parameters of the marginal distribution
##############################################################
get_true = function(thred, RVM, nu, mu = 0, weight){
  d = length(RVM$names)
  if(length(mu) == 1) mu = rep(mu, d)
  fun = function(y) -log(con_den(y, thred, RVM, nu, mu = mu, weight))
  
  set.seed(100)
  argmax_p = DEoptim(fun, lower = -5*(thred + mu),
                      upper = 5*(thred + mu),
                      control = DEoptim.control(trace = F, 
                                                itermax = 500))$optim$bestmem
  
  return(c(argmax_p, thred))
}

##############################################################

generate_points = function(N, RVM, nu, mu = 0, seed = 2020){
  set.seed(seed)
  simudata <- RVineSim(N = N, RVM = RVM)
  d = ncol(RVM$names)
  if(length(mu) == 1) mu = rep(mu, d)
  colnames(simudata) = RVM$names
  data = qt(simudata, df = nu) + matrix(rep(mu, N), nrow = N, byrow = T)
  return(data)
}


mat = matrix(c(1,1,1,0,2,2,0,0,3),3,3, byrow = T)
family = matrix(c(0,2,1,0,0,1,0,0,0), 3, 3, byrow = T)
par = matrix(c(0,0.8,0.05,0,0,0,0,0,0), 3, 3, byrow = T)
par2 = matrix(c(0,4,0,0,0,0,0,0,0), 3, 3, byrow = T)
RVM = RVineMatrix(Matrix = mat, family = family,
                  par = par, par2 = par2,
                  names = c("X1", "X2", "X3"))
rm(mat, family, par, par2)



weight = c(0.8,0.5,-0.1)
mu = c(0,0,0.5)

X = generate_points(N=100000, RVM, nu=4, mu = mu, seed = 100)
L = as.vector(X %*% matrix(weight,ncol = 1))
rm(X)  
## set threshold as the empirical quantile of L
set = expand.grid(N = 3000, nu = 4, 
                  thred = quantile(L, prob = 1-c(0.01,3/3000, 1/3000)))

cl = parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
true_d3 = foreach::foreach(i=1:nrow(set), .export = ls(envir = globalenv()), 
                            .packages = c("mvtnorm", "VineCopula", "DEoptim"), 
                            .errorhandling = "pass", .combine = rbind) %dopar% 
  get_true(RVM = RVM, thred = set[i,3], nu = set[i,2], mu = mu, weight = weight)
stopCluster(cl)
####################################################################



#### Data generation and estimation ################################

##############################################################
## This function provides generate random samples of X 
## from copula model
## Inputs: N: sample size
##         RVM: An RVineMatrix() object of (X,L) including the 
##              structure and the pair-copula families and parameters
##         nu: degrees of freedom
##         mu: location parameters of the marginal distribution
##         seed: seed of the random generation
##############################################################
generate_points = function(N, RVM, nu, mu = 0, seed = 2020){
  set.seed(seed)
  simudata = RVineSim(N = N, RVM = RVM)
  d = ncol(RVM$names)
  if(length(mu) == 1) mu = rep(mu, d)
  colnames(simudata) = RVM$names
  data = qt(simudata, df = nu) + matrix(rep(mu, N), nrow = N, 
                                        byrow = T)
  return(data)
}
##############################################################


B = 1000 ## number of replications
d = 3


cl = parallel::makeCluster(getOption('cl.cores', 3))
doParallel::registerDoParallel(cl)
out = foreach::foreach(i=1:nrow(set), 
                       .export = ls(envir = globalenv()), 
                       .packages = c("mvtnorm", "VineCopula", 
                                     "ismev","purrr"), 
                       .errorhandling = "pass") %dopar% {
                         joint = matrix(NA, nrow = B, 
                                        ncol = d)
                         remove = matrix(NA, nrow = B, 
                                         ncol = d)
                         for(j in 1:B){
                           
                           sample = generate_points(N=set[i,1], 
                                                    RVM, nu=set[i,2], 
                                                    mu = mu, 
                                                    seed = j)
                           L = sample%*%matrix(weight, ncol = 1)
                           sample = cbind(sample, L)
                           
                           joint[j,] = EVT_est(dat = sample, 
                                               k = 150, 
                                               p = GPD_prob(L,true_d3[i,4]))[(d+2):(2*d+1)]
                           
                           remove[j,1:2] = EVT_est(dat = sample[,-3], 
                                                   k = 150, 
                                                   p = GPD_prob(L,true_d3[i,4]))[(d+1):(2*d-1)]
                           remove[j,3] = emp_argmax(sample[,3])
                           
                         }
                         est = cbind(joint, remove)
                         return(est)
                       }
stopCluster(cl)