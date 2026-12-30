##############################################################
#### Load Packages ##################################
library(mvtnorm)
library(sn)
library(evd)
library(foreach)
library(doParallel)
library(DEoptim)
library(VineCopula)

library(future)
library(future.apply)
library(purrr)  # only if used in your functions

library(progressr)

##############################################################

## Hill estimator for a sequence of k values
## Modification of evir:: hill function to omit plotting and restrict to 'xi' form

hill_xi <- function(data, start=15, end=NA)
{
  data <- as.numeric(data)
  ordered <- rev(sort(data))
  ordered <- ordered[ordered > 0]
  n <- length(ordered)
  k <- 1:n
  loggs <- logb(ordered)
  avesumlog <- cumsum(loggs)/(1:n)
  xihat <- c(NA, (avesumlog - loggs)[2:n])
  y<-xihat
  x <- trunc(seq(from = min(end, length(data)), to = start))
  y <- y[x]
  return(list(x=x, y=y))
}

##############################################################
## This function estimate the tail index with method in 
## Huisman et al.[2001]
## Inputs: Z: a matrix of data
##         start: starting value of the sample fraction in
#                 Hill estimator
##         end: end value of the sample fraction in 
##              Hill estimator
##         weight: return the weight or not
##############################################################
Hill_small = function(Z, start, end, weight = FALSE){
  ncol = ncol(Z)
  n = nrow(Z)
  p = c(rep(NA,n))
  for(i in 1:n){
    p[i] = sqrt(sum(Z[i,]^2))
  }
  
  # v_temp = evir::hill(p, start = start,end = end, option = "xi")
  v_temp = hill_xi(p, start = start,end = end)
  
  gamma = v_temp$y
  Num = end-start +1
  
  W = as.matrix(Matrix::Diagonal(n=Num, x=sqrt(v_temp$x)))
  Z = cbind((rep(1,Num)),v_temp$x)
  WW = solve(t(Z)%*%t(W)%*%W%*%Z) %*% t(Z)%*%t(W)%*%W
  b = WW%*%gamma
  est_v = 1/b[1]
  if(!weight){
    return(1/est_v)}
  if(weight){
    return(list(weight = WW[1,], est = 1/est_v))
  }
}



##############################################################
## This function estimate the mode from estimated 
## kernel density
## Inputs: Y: a matrix or a vector of data
##############################################################
emp_argmax = function(Y){
  n = nrow(Y)
  d = ncol(Y)
  
  if(!is.null(d)){
    ### Rule of thumb
    SD = apply(Y, MARGIN = 2, FUN = sd)
    A = apply(Y,MARGIN = 2, FUN = quantile, probs = 0.75)/1.34 - 
      apply(Y,MARGIN = 2, FUN = quantile, probs = 0.25)/1.34
    A = apply(rbind(SD, A), MARGIN = 2, FUN = min)
    H = (diag((4/(d+2))^(1/(d+4))*n^(-1/(d+4))*A))^2
    
    den = function(x) {
      X = matrix(rep(x, n),nrow = n, byrow = T)
      f = apply((X-Y), MARGIN = 1, dmvnorm, sigma = H)
      return(-log(mean(f)))
    }
    
    re = optim(par = apply(Y, MARGIN = 2, median), 
               fn = den, method = "Nelder-Mead")$par}
  
  else {
    n = length(Y)
    if (n < 2) return(Y[1])
    s_sd = sd(Y)
    if (is.na(s_sd) || s_sd <= 0) return(Y[1])
    s_iqr = IQR(Y)
    sd = if (s_iqr > 0) min(s_sd, s_iqr) else s_sd
    h = 1.06*sd*n^(-1/5)
    
    d_est = density(Y, bw = h, n = 256)
    x0 = d_est$x[which.max(d_est$y)]
    
    den = function(x) {
      -mean(dnorm(x - Y, sd = h))
    }
    re = optim(par = x0, fn = den, lower = x0 - h,
               upper = x0 + h, method = "Brent")$par
  }
  
  return(re)
}


##############################################################
#### GKK estimator
## This function provides the estimator in 
## Glasserman et al. (2015)
## Inputs: data: a matrix of risk factor changes
##         boundary: the threshold \ell
##############################################################
GKK_est = function(data, boundary){
  n = nrow(data)
  d = ncol(data)
  gamma_hill = Hill_small(data, start = 10, end = round(0.5*n))
  
  L = data[,d]
  ind = which(L >= boundary)
  if(length(ind) > 0){
    MEL = colMeans(matrix(data[ind,-d], ncol = d-1))}
  
  if(length(ind) == 0){MEL = rep(NA, d-1)}
  
  EL = MEL*(1-gamma_hill)
  
  return(c(EL, gamma_hill))
}


##############################################################
## This function provides the proposed EVT-based estimator
## Inputs: dat: a matrix of (X,Y)
##         k: sample fraction for m(k/n)
##         p: probability level of upper quantile
## Return: [estimated m(k/n), estimated m(p)] # MODIFIED!!
## Return: [estimated gamma, estimated m(k/n), estimated m(p)]
##############################################################
EVT_est =function(dat, k, p){
  n = nrow(dat)
  start = 10 #start of range of k values for tail index estimate of Huisman et al.
  end = round(0.5*n) #end of range of k values for tail index estimate of Huisman et al.
  d = ncol(dat)
  
  Y = dat[,d]
  
  ken = cor(Y, dat[,-d], method = "kendall")
  dat[,-d] = dat[,-d]*matrix(rep(sign(ken), n),nrow = n, byrow = T)
  
  gam = Hill_small(Z = dat, start = start, end = end)
  
  thred = Y[which(rank(Y) == n-k)]
  if(length(thred)==0)
  #if(is_empty(thred))
     thred = quantile(Y, 1-k/n)
  
  ## EVT estimate
  exc_ind = which(Y > thred)
  if (length(exc_ind) == 0) exc_ind = which(Y >= thred)
  sub_dat = dat[exc_ind,-d]
  
  emp = emp_argmax(sub_dat)
  est = emp*(k/(n*p))^gam

  return(c(gam, emp, est*sign(ken)))
}


##############################################################
#### GPD estimation of upper quantile and extreme probability
##############################################################
## Inputs: x: a vector of data
##         level: probability level of the upper quantile
##         quantile: the value at which right tail probability
##                   is calculated
##############################################################

GPD_VaR = function(x, level){
  k=.15*length(x) # upper order statistic used as a threshold
  u=sort(x,decreasing=T)[k+1] # threshold
  # Fit GPD to threshold excesses
  GPDfit = ismev::gpd.fit(x,threshold=u,show=F)
  beta=GPDfit$mle[1]; xi=GPDfit$mle[2] 
  # MLE's of scale and shape parameters
  qPOT = u + beta/xi*((level/(k/length(x)))^(-xi)-1)
  return(qPOT)
}

GPD_prob = function(x, quantile){
  k=.15*length(x) # upper order statistic used as a threshold
  u=sort(x,decreasing=T)[k+1] # threshold
  # Fit GPD to threshold excesses
  GPDfit = ismev::gpd.fit(x,threshold=u,show=F)
  beta=GPDfit$mle[1]; xi=GPDfit$mle[2] 
  # MLE's of scale and shape parameters
  level = ((quantile - u)*xi/beta + 1)^(-1/xi)*(k/length(x))
  return(level)
}

##############################################################




##############################################################
## Below functions only used in Application studies and in 
## Supplementary Material S1
##############################################################



##############################################################
#### MRV test in Einmahl et al. (2021)
##############################################################
## This function tests the radial component
## Inputs: data: matrix of data
##         k: percentage of sample fraction
##         eta: parameter in PE test in Huisler and Lee (2006)
##         scale: scale the data before test or not
##         alpha: significance level
##############################################################
test_R = function(data, k = 0.1, eta = 0.5, scale = T, alpha){
  if(scale) data = apply(data, MARGIN = 2, FUN = scale)
  if(is.null(ncol(data))) R = data
  if(!is.null(ncol(data))) R = sqrt(rowSums(data^2))
  #par(mfrow = c(1,2))
  #evmix::hillplot(R)
  #hist(R, breaks = 50)
  n = length(R)
  if(k < 1) k = round(k*n)
  R_k = sort(R, decreasing = F)[n-k]
  ind = which(R > R_k)
  gamma_all = sum(log(R[ind]) - log(R_k))/k
  int_t = function(t){
    R_kt = sort(R, decreasing = F)[n-round(k*t)]
    ((log(R_kt) - log(R_k))/gamma_all + log(t))^2*(t^eta)
  }
  Qn = k*integrate(int_t, lower = 0, upper = 1, subdivisions = 1000)$value
  if(alpha == 0.975) reject = ifelse(Qn > 1.792, 1, 0) ## 0.975
  if(alpha == 0.95) reject = ifelse(Qn > 1.515, 1, 0) ## 0.95
  if(alpha == 0.99) reject = ifelse(Qn > 2.145, 1, 0) ## 0.99
  re = c(Qn, reject)
  names(re) = c("Qn", "reject")
  return(re)
}

##############################################################
## Test the angular component
##############################################################
## This function split the dataset into 3 pieces by specific 
## column values
## Inputs: data: matrix of data to subset
##         colnum: which column to look at
##         nsplit: number of subsets
##         final_subsets: list used to store final subsets
##############################################################

subset_bycol = function(data, colnum, nsplit, final_subsets){
  break_points = quantile(data[,colnum], seq(0,1,1/nsplit))
  res = list()
  for (i in 1:nsplit) {
    if (i == 1) {
      subset_row = which(data[,colnum] <= break_points[i+1])
      subset = data[subset_row,]
      res[[i]] = subset
      
    } else {
      subset_row = which((data[,colnum] > break_points[i]) & (data[,colnum] <= break_points[i+1]))
      subset = data[subset_row,]
      res[[i]] = subset
    }
  }
  if (colnum == (ncol(data) -1)) { # splitted at the last column
    for (sub_data in res) {
      final_subsets[[length(final_subsets)+1L]] = sub_data
    }
    return(final_subsets)
  }
  for (i in 1:nsplit) { # recursion
    final_subsets = Recall(res[[i]], colnum+1, nsplit, final_subsets)
  }
  return(final_subsets)
}


##############################################################
## This function split a dataset into nsplit^nvar subsets
## Inputs: data: matrix of data to split
##         nsplit: number of splits for each column
##############################################################
subset_main = function(data, nsplit) {
  res = list()
  final_res = subset_bycol(data, 1, nsplit, res)
  return(final_res)
}

##############################################################
## This function transform a dataset to polar coordinate
## Inputs: data: matrix of data to transform
##############################################################
polar_trans = function(data){
  d = ncol(data)
  psi = matrix(NA, nrow = nrow(data), ncol = (d-1))
  for(i in 1:(d-1)){
    psi[,i] = acos(data[,i]/sqrt(rowSums(data[,i:d]^2)))
  }
  ind = which(data[,d] < 0)
  psi[ind, (d-1)] =  2*pi - psi[ind, (d-1)]
  return(psi)
}

##############################################################
## This function tests the angular component
## Inputs: data: matrix of data
##         k: percentage of sample fraction
##         m: number of disjoint parts
##         scale: scale the data before testing or not
##############################################################
test_A = function(data, k = 0.1, m, scale = F){
  if(scale) data = apply(data, MARGIN = 2, FUN = scale)
  
  dim = ncol(data)
  R = sqrt(rowSums(data^2))
  psi = polar_trans(data)
  
  n = length(R)
  if(k < 1) k = round(k*n)
  R_k = sort(R, decreasing = F)[n-k]
  ind = which(R > R_k)
  gamma_all = sum(log(R[ind]) - log(R_k))/k
  
  sub = data.frame(cbind(psi[ind,], R[ind]))
  re = subset_main(data = sub, nsplit = m)
  gamma = rep(0, length(re))
  for(i in 1:length(re)){
    gamma[i] = sum(log(re[[i]][,ncol(sub)]) - log(R_k))/nrow(re[[i]])
  }
  Tn = (k/m^(dim-1))*sum((gamma/gamma_all - 1)^2)
  pvalue = pchisq(Tn, df = (m^(dim-1)-1), lower.tail = F)
  reject = ifelse(pvalue < 0.025, 1,0)
  return(list(subset = re, test = data.frame(Tn = Tn, 
                                             pvalue = pvalue, 
                                             reject = reject)))
}


##############################################################
## This function provides estimate of upper tail dependence
## coefficient together with standard error from bootstrap
## Inputs: x: vector of data
##         y: vector of data
##         B: number of bootstrapping replications
##############################################################
boot_se = function(x, y, B = 5000){
  lambda_est = rep(0, B)
  est = tailDep(u1 = x, u2 = y, alpha = 10:30, 
                rank = FALSE, eps = 0.2,iprint = F)
  for(i in 1:B){
    set.seed(i)
    ind = sample.int(length(x), size = length(x), replace = TRUE)
    lambda_est[i] = tailDep(u1 = x[ind], u2 = y[ind], alpha = 10:30, 
                            rank = FALSE, eps = 0.2,iprint = F)
  }
  se = sd(lambda_est)
  return(c(est, se))
}


##############################################################
## This function implements the block bootstrap
## Inputs: data: matrix of data
##         c: parameter to determine the probability of 
##         geometric distribution
##         seed: seed of generation
##############################################################
block_boot = function(data, c = 1, seed = 100){
  N = nrow(data)
  set.seed(seed)
  start_point = sample.int(n = N, size = N, replace = TRUE)
  b_size = rgeom(n = N, prob = N^(-1/3)*c) + 1
  boot_dat = matrix(rep(NA, ncol(data)), nrow = 1)
  colnames(boot_dat) = colnames(data)
  j = 1
  while(nrow(boot_dat)-1 < N){
    end_point = start_point[j] + b_size[j] - 1
    ee = min(N, end_point)
    boot_dat = rbind(boot_dat, data[start_point[j]:ee,])
    if(end_point > N) {
      end_point = end_point %% N
      boot_dat = rbind(boot_dat, data[1:end_point,])
    }
    j = j + 1
  }
  return(boot_dat[2:(N+1),])
}

############################################
## This function implements the bootstrap 
## estimation
## Inputs: L: vector of Portfolio losses
##         rf: matrix of risk factors
##         k: sample fraction
##         level: value of p
##         ind: name of independent rf
##         B: number of replications
##         ncores: number of cores used in
##                 parallel
###########################################
RST_boot = function(L, rf, k, level = NA, ind = NA, 
                    B = 500, ncores = 5){
  n = length(L)
  if (is.null(dim(rf))) d=1 else d=ncol(rf)
  #d = ncol(rf)
  point_est = rep(NA, d)
  if(!is.na(ind)){
    ind = which(colnames(rf) == ind)
    point_est[ind] = emp_argmax(rf[,ind])
  }
  if(is.na(ind)){
    ind = d+2}
  re = EVT_est(dat = cbind(rf[,-ind], L), 
               k = k, p = level)
  re = re[-c(1:(length(re)/2))]
  point_est[-ind] = re
  
  cl = parallel::makeCluster(getOption('cl.cores', ncores))
  doParallel::registerDoParallel(cl)
  est_mat = foreach::foreach(i=1:B, 
                             .export = ls(envir = globalenv()), 
                             .packages = c("mvtnorm","purrr"), 
                             .combine = rbind, 
                             .errorhandling = "pass") %dopar% {
                               sample = block_boot(data = cbind(rf, L), 
                                                   seed = i)
                               est = rep(NA, ncol(rf))
                               re = EVT_est(dat = sample[,-ind], k = k, 
                                            p = level)
                               re = re[-c(1:(length(re)/2))]
                               est[-ind] = re
                               if(ind <= d) 
                                 est[ind] = emp_argmax(sample[,ind])
                               return(est)}
  stopCluster(cl)
  names(point_est) = colnames(rf)
  colnames(est_mat) = colnames(rf)
  return(list(point = point_est, boot_est = est_mat))
}

## Version of RST_boot adapted for one risk factor and iid sampling (with replacement)
## remove 'ind' for weakly dependent factors

# RST_boot_d2 = function(L, rf, k, level = NA, 
#                     B = 500, ncores = 5){
#   dat = cbind(rf, L)
#   n = length(L)
#   #d=1
#   #if (is.null(dim(rf))) d=1 else d=ncol(rf)
#   #d = ncol(rf)
#   #point_est = rep(NA, d)
#   point_est = EVT_est(dat = dat, k = k, p = level)[3]
#   
#   cl = parallel::makeCluster(getOption('cl.cores', ncores))
#   doParallel::registerDoParallel(cl)
#   est_mat = foreach::foreach(i=1:B, 
#                              .export = ls(envir = globalenv()), 
#                              .packages = c("mvtnorm","purrr"), 
#                              .combine = rbind, 
#                              .errorhandling = "pass") %dopar% {
#                                #sample = block_boot(data = cbind(rf, L), seed = i)
#                                boot_sample = dat[sample(nrow(dat), replace = TRUE), ]
#                                #est = rep(NA, ncol(rf))
#                                est=EVT_est(dat = boot_sample, k = k, p = level)[3]
#                                #re = EVT_est(dat = sample, k = k, p = level)
#                                #re = re[-c(1:(length(re)/2))]
#                                #est[-ind] = re
#                                #if(ind <= d) 
#                                 # est[ind] = emp_argmax(sample[,ind])
#                                return(est)}
#   stopCluster(cl)
#   # names(point_est) = colnames(rf)
#   # colnames(est_mat) = colnames(rf)
#   return(list(point = point_est, boot_est = est_mat))
# }

# RST_boot_d2 <- function(L, rf, k, level = NA, B = 500) {
#   # Combine the data
#   dat <- cbind(rf, L)
#   
#   # Point estimate using the full sample
#   point_est <- EVT_est(dat = dat, k = k, p = level)[3]
#   
#   # Parallel bootstrap with future_lapply
#   # - future.seed = TRUE ensures reproducible random numbers
#   # - No need to manually create clusters
#   est_mat <- future.apply::future_lapply(seq_len(B), function(i) {
#     # Bootstrap sample
#     boot_sample <- dat[sample(nrow(dat), replace = TRUE), ]
#     
#     # EVT estimate for bootstrap sample
#     EVT_est(dat = boot_sample, k = k, p = level)[3]
#     
#   }, future.seed = TRUE)
#   
#   # Convert list to matrix (B × 1)
#   est_mat <- do.call(rbind, est_mat)
#   
#   # Return point estimate + bootstrap estimates
#   return(list(point = point_est, boot_est = est_mat))
# }

## Better optimized version of the code

# RST_boot_d2 <- function(L, rf, k, level = NA, B = 500) {
#   
#   dat <- cbind(rf, L)
#   n <- nrow(dat)
#   
#   # point estimate
#   point_est <- EVT_est(dat = dat, k = k, p = level)[3]
#   
#   # preallocate
#   boot_est <- numeric(B)
#   
#   for (b in seq_len(B)) {
#     
#     ind <- sample.int(n, n, replace = TRUE)
#     boot_sample <- dat[ind, , drop = FALSE]
#     
#     boot_est[b] <- EVT_est(dat = boot_sample, k = k, p = level)[3]
#   }
#   
#   list(point = point_est, boot_est = boot_est)
# }

RST_boot_d2_fast <- function(dat, boot_ind, k, level = NA) {
  
  B <- nrow(boot_ind)
  boot_est <- numeric(B)
  
  for (b in seq_len(B)) {
    boot_sample <- dat[boot_ind[b, ], , drop = FALSE]
    boot_est[b] <- EVT_est(dat = boot_sample, k = k, p = level)[3]
  }
  
  return(boot_est)
}
