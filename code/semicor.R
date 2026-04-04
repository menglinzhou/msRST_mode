# Functions for semi-correlations

#' @description
#' semicorrelation assuming bivariate normal/Gaussian copula 
#' 
#' @param rho correlation in (-1,1)
#' @return Cor(Z1,Z2| Z1>0,Z2>0) when (Z1,Z2)~bivariate standard normal(rho)
#' 
#' @references 
#' Joe (2014), Dependence Modeling with Copulas, Chapman&Hall/CRC; p 71
#' 
bvnSemiCor=function(rho)
{ bp=.25+asin(rho)/(2*pi)
  r1=sqrt(1-rho^2)
  denom=2*bp*sqrt(2*pi)
  v10=(1+rho)/denom
  v20=1+rho*r1/(2*bp*pi)
  v11=rho+r1/(2*bp*pi)
  sc=(v11-v10^2)/(v20-v10^2)
  sc
}

#' @description
#' semi-correlations (lower and upper) applied to data after normal scores transform
#' 
#' @param bivdat  nx2 data set
#' @param inscore  TRUE if bivdat has already been converted to normal scores, default FALSE
#' 
#' @return 3-vector with rhoN = correlation of normal scores (vander Waerden correlation) and lower/ upper semi-correlations
#' 
semiCor=function(bivdat,inscore=FALSE)
{ if(!inscore) bivdat=nscore(bivdat)
  ii1=(bivdat[,1]<0 & bivdat[,2]<0)
  ii2=(bivdat[,1]>0 & bivdat[,2]>0)
  lcor=cor(bivdat[ii1,1],bivdat[ii1,2])
  ucor=cor(bivdat[ii2,1],bivdat[ii2,2])
  ncor=cor(bivdat[,1],bivdat[,2])
  out=c(ncor,lcor,ucor)
  names(out)=c("ncor","lcor","ucor")
  out
}

#' @description
#' Semi-correlation table for several variables
#' 
#' @param mdat nxd multivariate data set with d>=2 columns
#' @param inscore TRUE if mdat has already been converted to normal scores, default FALSE
#' 
#' @return d*(d-1)/2 by 6 matrix with columns j1,j2,ncor,lcor,ucor,bvnsemic
#' for 2 variable indices, correlation of normal scores, lower semi-correlation,
#' upper semi-correlation and semi-correlation assuming Gaussian copula
#' Stronger than Gaussian dependence in upper tail if ucor>bvnsemic
#' 
semiCorTable=function(mdat,inscore=FALSE)
{ if(!inscore) mdat=nscore(mdat)
  d=ncol(mdat)
  d2=(d*(d-1))/2
  out=matrix(0,d2,6)
  ii=0
  for(j2 in 2:d)
  { for(j1 in 1:(j2-1))
    { scs=semiCor(mdat[,c(j1,j2)])
      bvnsc=bvnSemiCor(scs[1])
      ii=ii+1
      out[ii,]=c(j1,j2,scs, bvnsc)
    }
  }
  out=as.data.frame(out)
  names(out)=c("j1","j2","ncor","lcor","ucor","bvnsemic")
  out
}

#' @description
#' Rank-based Normal score transform
#'
#' @param data dataframe or matrix, or vector, of reals
#'
#' @return matrix or vector of normal scores
#'
nscore=function(data)
{ if(is.vector(data))
  { nr=length(data)
    anormal=-0.5  
    # this is a good adjustment 
    # (better than 0 in order than variance transform is closer to 1)
    qn=qnorm(((1:nr)+anormal)/(nr+1+2*anormal))
    jj=rank(data)
    out=qn[jj]
  }
  else
  { nc=ncol(data)
    nr=nrow(data)
    anormal=-0.5
    out=matrix(0,nr,nc)
    qn=qnorm(((1:nr)+anormal)/(nr+1+2*anormal))
    for(j in 1:nc)
    { jj=rank(data[,j])
      tem=qn[jj]
      out[,j]=tem
    }
  }
  out
}


#' @description
#' Rank-based Uniform score transform
#'
#' @param data dataframe or matrix, or vector, of reals
#' @param aunif adjustment 'a' for (rank+a)/(n+1+2*a) as scores. n=sample size , default is -0,5
#'
#' @return matrix or vector of uniform scores
#'
uscore=function(data,aunif=-0.5)
{ if(is.vector(data))
  { nr=length(data)
    us=((1:nr)+aunif)/(nr+1+2*aunif)
    jj=rank(data)
    out=us[jj]
  }
  else
  { nc=ncol(data)
    nr=nrow(data)
    out=matrix(0,nr,nc)
    us=((1:nr)+aunif)/(nr+1+2*aunif)
    for(j in 1:nc)
    { jj=rank(data[,j])
      tem=us[jj]
      out[,j]=tem
    }
  }
  out
}

#' @description
#' Random multivariate normal (standard N(0,1) margins)
#'
#' @param n simulation sample size
#' @param rmat correlation matrix 
#'
#' @return nxd matrix, where d=nrow(rmat)
#' 
rmvn=function(n,rmat)
{ if(any(diag(rmat)!=1)) return(NA)
  Amat=try(chol(rmat), silent=TRUE)
  if(class(Amat)!="matrix") return(NA)
  d=nrow(rmat)
  z=matrix(rnorm(n*d),n,d)
  z%*%Amat
}

#' @description
#' Random multivariate t (standard t(nu) margins)
#'
#' @param n simulation sample size
#' @param rmat correlation matrix 
#' @param nu degree of freedom parameter 
#'
#' @return nxd matrix, where d=nrow(rmat)
#' 
rmvt=function(n,rmat,nu)
{ if(any(diag(rmat)!=1)) return(NA)
  Amat=try(chol(rmat), silent=TRUE)
  if(class(Amat)!="matrix") return(NA)
  d=nrow(rmat)
  z=matrix(rnorm(n*d),n,d)
  z=z%*%Amat
  w=rchisq(n,nu)
  w=sqrt(w/nu)
  z/w
}


#======================================================================


example=function()
{ # examples with simulation from multivariate normal and t
  rmat=toeplitz(c(1,.7,.4))
  cat("correlation matrix\n")
  print(rmat)
  set.seed(1234)
  zdat=rmvn(n=500,rmat)
  set.seed(12345)
  tdat=rmvt(n=500,rmat,nu=5)
  zsemi=semiCorTable(zdat)
  tsemi=semiCorTable(tdat)
  cat("trivariate normal\n")
  print(zsemi)
  cat("trivariate t(5)\n")
  print(tsemi)
}

# example()
