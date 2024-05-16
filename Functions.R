##############################################################
#### Load Packages ##################################
library(mvtnorm)
library(sn)
library(evd)
library(foreach)
library(doParallel)
library(DEoptim)
library(VineCopula)

##############################################################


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
  v_temp = evir::hill(p, start = start,end = end, option = "xi")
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
    A = apply(Y,MARGIN = 2, FUN = quantile, probs = 0.75)/1.34 - apply(Y,MARGIN = 2, FUN = quantile, probs = 0.25)/1.34
    A = apply(rbind(SD, A), MARGIN = 2, FUN = min)
    H = (diag((4/(d+2))^(1/(d+4))*n^(-1/(d+4))*A))^2
    
    den = function(x) {
      X = matrix(rep(x, n),nrow = n, byrow = T)
      f = apply((X-Y), MARGIN = 1, dmvnorm, sigma = H)
      return(-log(mean(f)))
    }
    
    re = optim(par = apply(Y, MARGIN = 2, median), fn = den, method = "Nelder-Mead")$par}
  
  else {
    n = length(Y)
    sd = min(sd(Y), IQR(Y))
    h = sqrt(1.06*sd*n^(-1/5))
    
    den = function(x) {
      f = dnorm(x-Y, sd = h)
      return(-log(mean(f)))
    }
    re = optim(par = median(Y), fn = den, lower = min(Y), upper = max(Y), method = "Brent")$par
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
##############################################################
EVT_est =function(dat, k, p){
  n = nrow(dat)
  start = 10
  end = round(0.5*n)
  d = ncol(dat)
  
  Y = dat[,d]
  
  ken = cor(Y, dat[,-d], method = "kendall")
  dat[,-d] = dat[,-d]*matrix(rep(sign(ken), nrow(dat[,-d])), 
                             nrow = nrow(dat[,-d]), byrow = T)
  
  alpha = 1/Hill_small(Z = dat, start = start, end = end)
  
  thred = Y[which(rank(Y) == (n-k))]
  
  sub_dat = dat[which(Y > thred),-d]
  
  emp = emp_argmax(sub_dat)
  
  est = emp*(k/(n*p))^(1/alpha)
  
  return(c(emp,est*sign(ken)))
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
  beta=GPDfit$mle[1]; xi=GPDfit$mle[2] # MLE's of scale and shape parameters
  qPOT = u + beta/xi*((level/(k/length(x)))^(-xi)-1)
  return(qPOT)
}

GPD_prob = function(x, quantile){
  k=.15*length(x) # upper order statistic used as a threshold
  u=sort(x,decreasing=T)[k+1] # threshold
  # Fit GPD to threshold excesses
  GPDfit = ismev::gpd.fit(x,threshold=u,show=F)
  beta=GPDfit$mle[1]; xi=GPDfit$mle[2] # MLE's of scale and shape parameters
  level = ((quantile - u)*xi/beta + 1)^(-1/xi)*(k/length(x))
  return(level)
}

##############################################################
