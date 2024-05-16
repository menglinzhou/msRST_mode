# Tail-weighted dependence measure [zeta(alpha), alpha>0 large].
# Lee D, Joe H and Krupskii P (2018).
# A tail-weighted dependence measure with limit being tail dependence coefficient. 
# J Nonparametric Statistics, 30(2), 262-290.
# http://dx.doi.org/10.1080/10485252.2017.1407414


#' @description
#' Upper Tail-weighted dependence measure zeta(C,alpha)
#'
#' @param pcop copula cdf C
#' @param cpar copula parameter (vector) of pcop
#' @param alpha scalar alpha>0 for zeta measure
#' @param zero tolerance to use for zero if integrate is used, e.g., 0.0001
#' @param iGL TRUE to use Gauss-Legendre quadrature
#' @param gl Gauss-Legendre node/weight object if iGL=TRUE
#'
#' @return zeta(C,alpha) ; this is upper tail-weighted is alpha>>1
#'
#' @references
#' Lee D, Joe H, Krupskii P (2018). J Nonparametric Statistics, 30(2), 262-290
#' @details
#' zeta(alpha)=2+alpha-alpha/integral
#' integral \int_0^1 C( x^{1/alpha}, x^{1/alpha} ) dx.
#' This is a central dependence of measure if alpha =1 and
#' upper tail-weighted is alpha>>1
#'
zetaDepC=function(cpar,pcop,alpha,zero=0,iGL=FALSE,gl=0)
{ a1=1/alpha
  gfn=function(x) { pcop(x^a1,x^a1,cpar) }
  if(iGL)
  { xq=gl$nodes
    wq=gl$weight
    tem=sum(wq*gfn(xq))
  }
  else
  { tem=integrate(gfn,zero,1-zero)
    tem=tem$value
  }
  zeta=2+alpha-alpha/tem
  zeta
}



#' @description
#' Empirical version of zeta(alpha) tail-weighted dependence measure
#'
#' @param dat nx2 data matrix with values (in (0,1) if rank=FALSE)
#' @param alpha vector of alpha>0 for zeta measure
#' @param rank TRUE (default) if to convert data matrix to uniform scores in (0,1)
#' @param lowertail TRUE if lower tail-weighted dependence measure, default is FALSE
#' @return zeta(C,alpha)
#'
#' @references
#' Lee D, Joe H, Krupskii P (2018). J Nonparametric Statistics, 30(2), 262-290
#' @details
#' This is a central dependence of measure if alpha =1 and
#' upper tail-weighted is alpha>>1
#'
zetaDep=function(dat,alpha,rank=TRUE,lowertail=FALSE)
{ if(rank) dat=uscore(dat)
  if(lowertail) dat=1-dat
  nalp=length(alpha)
  zeta=rep(0,nalp)
  for(i in 1:nalp)
  { alp=alpha[i]
    nu = 0.5*mean(abs(dat[,1]^alp-dat[,2]^alp))
    theta = (alp+alp*(alp+1)*nu) / (alp-(alp+1)*nu)
    zeta[i]=2-theta
  }
  return(zeta)
}


#Regression (extrapolation) approaches to estimate lambda_U = upper tail dependence parameter

#' @description
#' Regression Method 1 in Lee at al 2018
#'
#' @param b 2-dimensional vector for WLS zetahat ~ b1 + b2/alpha
#' @param mat matrix with alpha values in column 1 and zetas in column 2
#' @param w weight for weighted least squares
#' @return WLS objective
#'
obj1=function(b,mat,w)
{ if(b[1]<0 | b[1]>1) { return(1e100);} 
  return(mean(((mat[,2]-b[2]/mat[,1]-b[1])^2)/w))
}

# power b[3] is estimated (regression Method 2 in Lee at al 2018)

#' @description
#' Regression method 2 in Lee at al 2018
#'
#' @param p 3-dimensional vector for WLS zetahat ~ b1 + b2/alpha^b3
#' @param mat matrix with alpha values in column 1 and zetas in column 2
#' @param w weight for weighted least squares
#' @return WLS objective
#'
obj2=function(b,mat,w)
{ if(b[3]<0 | b[3]>1 | b[1]<0) { return(1e100);} 
  return(mean(((mat[,2] - b[2]/(mat[,1])^b[3] - b[1])^2)/w))
}

# increasing measures => only need to estimate 1 parameter

#' @description
#' Regression method 3 in Lee at al 2018
#'
#' @param p scalar for WLS zetahat ~ (2-2*p)+(2*p-4*p*p)/(alpha+1-2*p)
#' @param mat matrix with alpha values in column 1 and zetas in column 2
#' @param w weight for weighted least squares
#'
#' @return WLS objective, b=2*p in Lee at al 2018
#'
obj3=function(p,mat,w) 
{ if(p<.5 | p>1) { return(1e100) }
  return(mean(((mat[,2]-(2*p-4*p*p)/(mat[,1]+1-2*p)-(2-2*p))^2)/w))
}

#' @description
#' Plot zeta(alpha) against alpha (alpha vector)
#'
#' @param dat nx2 data matrix with values (in (0,1) if rank=FALSE)
#' @param alpha vector of alpha>0 for zeta measure
#' @param ylim limits for yaxis to pass to plot
#' @param inverse if T, plot zeta against 1/alpha
zetaPlot=function(dat,alpha,rank=FALSE, inverse=FALSE)
{ y=rep(NA,length(alpha)); 
  u1=dat[,1]; u2=dat[,2]
  if(!rank){ 
    n=length(u1)
    u1=(rank(u1)-.5)/n; u2=(rank(u2)-.5)/n}
  a=alpha
  for(j in 1:length(a)) 
  { y[j]=2+a[j]*(1-(a[j]/(a[j]+1)-mean(.5*abs(u1^a[j]-u2^a[j])))^(-1)) }
  if(!inverse) plot(alpha,y,xlab="alpha",ylab="zeta(alpha)", main = colnames(dat)[2])
  if(inverse) plot(1/alpha,y,xlab="1/alpha",ylab="zeta(alpha)",main = colnames(dat)[2])
  invisible(0)
}

#' @description
#' Tail dependence parameter estimate based on extrapolating zeta(alpha)
#'
#' @param u1 nx1 vector with values (in (0,1) if rank=FALSE)
#' @param u2 nx1 vector with values (in (0,1) if rank=FALSE)
#' @param lowertail TRUE if lower tail-weighted dependence measure, default is FALSE
#' @param eps tolerance (default 0.1) for rate parameter in method 2; non-linear (use method 2) if rate < 1-eps
#' @param semictol tolerance (default 0.1) for exceedance of normal semicorrelation to treat as tail dependent
#' @param rank TRUE (default) if to convert data matrix to uniform scores in (0,1)
#' @param iprint TRUE for intermediate prints
#'
#' @return upper tail dependence parameter based on extrapolation of zeta(alpha) for large alpha
#'
#' @references
#' Lee D, Joe H, Krupskii P (2018). J Nonparametric Statistics, 30(2), 262-290
#'
tailDep=function(u1,u2, lowertail=FALSE, alpha, eps=0.2, semictol=0.04, rank=FALSE,
  iprint=FALSE)
{ if(!rank)
  { n=length(u1)
    u1=(rank(u1)-.5)/n; u2=(rank(u2)-.5)/n
}
  semictol = 0.04/(n/500)/4*2 #quadrupling the sample size reduces semictol by one half.
  if(lowertail) { u1=1-u1; u2=1-u2 }  # reflect
  a=alpha 
  # a = seq(10,20,by=0.1) 
  y=rep(0,length(a)) 
  for(j in 1:length(a))
  { y[j]=2+a[j]*(1-(a[j]/(a[j]+1)-mean(.5*abs(u1^a[j]-u2^a[j])))^(-1)) }
  # check that above is same as zetaDep(cbind(u1,u2),a[j],rank=FALSE,lowertail)
  if(iprint) print(cbind(a,y))
  # try different non-linear regressions
  ee1 = nlm(obj1, c(0,1), mat=cbind(a,y), w=a)
  ee2 = nlm(obj2, c(0,1,0.9), mat=cbind(a,y), w=a^0.5)
  ee3 = nlm(obj3, 0.8, mat=cbind(a,y), w=a)
  est1 = ee1$estimate;
  est2 = ee2$estimate;
  est3 = ee3$estimate; # bhat = 2*phat to match publication
  if(iprint)
  { cat("method 1 coeff ", est1, "\n")
    cat("method 2 coeff ", est2, "\n")
    cat("method 3 coeff ", est3, "\n")
  }
  # could add a plot here
  # Decide which estimate/method to use (zeta)
  ainv=1/a; lmobj=lm(y~ainv); coeff=summary(lmobj)$coefficients
  semic=semiCor(nscore(cbind(u1,u2)))
  semicor=semic[3]; scnorm=bvnSemiCor(semic[1])
  if(iprint & !lowertail) cat("ucor, bvnsemic:", semicor, scnorm,"\n")
  if(iprint & lowertail) cat("lcor, bvnsemic:", semicor, scnorm,"\n")
  if(coeff[2,1]<0)
  { #y vs 1/a is decreasing, i.e. increasing to limit
    lambda=2-2*est3; method=3 # method 3 in paper
  } 
  else 
  { if(ee2$estimate[3] >= 1-eps | semicor-scnorm > semictol)
    { #can assume linearly increasing, method 1
      lambda=est1[1]; method=1
    } 
    else 
    { #curved increasing, method 2
      lambda=est2[1]; method=2
    }
  }
  if(iprint & !lowertail) cat("lambdaU: ", "use method", method, "lambda is", lambda,"\n")
  if(iprint & lowertail) cat("lambdaL: ", "use method", method, "lambda is", lambda, "\n")
  lambda
}


#' @description
#' C_{2|1}^{-1}(p|u} for bivariate Student t copula
#'
#' @param p 0<p<1, could be a vector
#' @param u 0<u<1, could be a vector 
#' @param cpar  copula parameter: 2-vector with -1<rho<1, df>0
#' @return conditional quantiles
#'
qcondbvtcop=function(p,u,cpar)
{ rho=cpar[1]; df=cpar[2] 
  x2=qt(p,df+1)
  x1=qt(u,df)
  tem=x2*sqrt((df+x1*x1)*(1-rho*rho)/(df+1))+rho*x1
  pt(tem,df)
}

#' @description
#' Frank bivariate copula
#'
#' @param p 0<p<1, could be a vector
#' @param u 0<u<1, could be a vector 
#' @param cpar  copula parameter: cpar>0 or cpar<0; cpar=0 input will not work
#' @return conditional quantiles
#' @details
#'  1-exp(-cpar) becomes 1 in double precision for cpar>37.4
#'  any argument can be a vector, but all vectors must have same length
#'
qcondFrank=function(p,u,cpar)
{ #if(cpar==0) return(p)
  cpar0=exp(-cpar)
  cpar1=1-cpar0
  etem=exp(-cpar*u+log(1./p-1.))   
  tem=1.-cpar1/(etem+1.);
  v=(-log(tem))/cpar
  isinf=is.infinite(v)
  #print(cbind(v[isinf],tem[isinf],etem[isinf]))
  # v Inf, tem is 0 and etem < 1.e-16
  v[isinf]=(-log(cpar0+etem[isinf]))/cpar
  v
} 

#' @description
#'  test function of zetaDep, tailDep, zetaPlot
#'
#' @param qcond copula conditional cdf
#' @param cpar copula parameter (vector)
#' @param n simulation sample size
#' @param seed seed 

mytest=function(qcond,cpar,n=500,seed=123)
{ set.seed(seed)
  u1=runif(n)
  u2=qcond(runif(n),u1,cpar)
  #convert to uniform scores (marginals are usually not known)
  u1=(rank(u1)-.5)/n
  u2=(rank(u2)-.5)/n
  alp=c(1,5,10:20)
  zetaL=zetaDep(cbind(u1,u2),alp,rank=F,lowertail=F)
  zetaU=zetaDep(cbind(u1,u2),alp,rank=F,lowertail=T)
  print(cbind(alp,zetaL,zetaU))
  lambdau=tailDep(u1,u2, lowertail=F, eps=0.1, semictol=0.1, rank=F, iprint=T)
  lambdal=tailDep(u1,u2, lowertail=T, eps=0.1, semictol=0.1, rank=F, iprint=T)
  cat(lambdal,lambdau,"\n")
  lambdau=tailDep(u1,u2, lowertail=F, eps=0.1, semictol=0.1, rank=F, iprint=F)
  lambdal=tailDep(u1,u2, lowertail=T, eps=0.1, semictol=0.1, rank=F, iprint=F)
  cat(lambdal,lambdau,"\n")
  par(mfrow=c(2,1))
  zetaPlot(cbind(u1,u2),alp,ylim=c(0,1),inverse=F)
  zetaPlot(cbind(u1,u2),alp,ylim=c(0,1),inverse=T)
  0
}

myexample=function() 
{ mytest(qcondFrank,3)
  mytest(qcondbvtcop,c(.6,5))
}

#source("semicor.R")
#myexample()
