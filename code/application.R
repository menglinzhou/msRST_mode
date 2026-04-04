##############################################################
############## Dynamic forecast ##############################
path = getwd()
source(paste(path, "/Functions.R", sep = ""))

##############################################################
#### Estimation of upper tail dependence coefficient using 
#### tail-weighted dependence measure in Lee et al. (2018)
##############################################################
source(paste(path, "/semicor.R", sep = ""))
source(paste(path, "/zeta-twdm.R", sep = ""))
## this two R scripts are from Joe Harry
##############################################################


##############################################################
library(tidyverse)
library(data.table)

###### Loading data ############################
PnL = fread(paste(path,"/FX_PnL_partial.csv",sep=""))
shocks = fread(paste(path,"/FX_shocks.csv",sep=""))
PnL = na.omit(PnL)
PnL$Scenario = as.Date(PnL$Scenario)
shocks$Scenario = as.Date(shocks$Scenario)
PnL = PnL %>%
  spread(key=Portfolio,value=`P&L`)
shocks = shocks %>%
  spread(key=`Risk Factor`,value=Shock)

PA = data.frame(PnL$ACMIPO, shocks$CAD, shocks$GBP, shocks$AUD, shocks$HKD)
colnames(PA) = c("PnL", "CAD", "GBP", "AUD", "HKD")
PA_diff = data.frame(apply(PA, MARGIN = 2, FUN = diff, lag = 1))
PA_diff = data.frame(cbind(-PA_diff$PnL, PA_diff[,-1]/PA[1:(nrow(PA) - 1),-1]))
colnames(PA_diff) = c("PnL", "CAD", "GBP", "AUD", "HKD")
PA_scale = PA_diff
PA_scale$PnL = PA_scale$PnL/10^7
rm(PA, PA_diff, PnL, shocks)
#################################################


####### MRV test ###############################
####### Radial component
evmix::hillplot(sqrt(rowSums(PA_scale^2)), 
                orderlim = c(20,500))
## suggest a k from 200 to 300 is good
test_R(data = PA_scale, k = 300, scale = F, 
       alpha = 0.975)

####### Angular component
test_A(data = PA_scale, scale = F, m = 3, 
       k = 300)$test

#################################################


####### Upper tail dependence coefficient ########
cl = parallel::makeCluster(getOption('cl.cores', 5))
doParallel::registerDoParallel(cl)
tail_boot = foreach(j = 2:ncol(PA_scale), 
                            .export = ls(envir = globalenv()), 
                            .combine = rbind,
                            .packages=c('rugarch'), 
                            .errorhandling = "pass") %dopar% 
  boot_se(x = -PA_scale[,j], y = PA_scale$PnL, B = 1000)
stopCluster(cl)
#################################################


#########Point estimation#######################
####### Table 3
####### Treat HKD as independent
p_seq = seq(0.01, 0.001, length.out = 10)

cl = parallel::makeCluster(getOption('cl.cores', 5))
PA_ind = foreach(i=1:length(p_seq), 
                        .export = ls(envir = globalenv()), 
                        .packages = c("mvtnorm", "ismev","purrr"), 
                        .combine = rbind, 
                        .errorhandling = "pass") %dopar% {
                          est = EVT_est(dat = cbind(PA_scale[,2:4], PA_scale$PnL),
                                        k = 350, p = p_seq[i])[4:6]
                        }
stopCluster(cl)
PA_ind = cbind(PA_ind, rep(emp_argmax(PA_scale$HKD), length(p_seq)))
colnames(PA_ind) = colnames(PA_scale)[-1]


####### Treat HKD as dependent and tail dependent
#cl = parallel::makeCluster(getOption('cl.cores', 5))
#PA_all = foreach(i=1:length(p_seq), 
#                  .export = ls(envir = globalenv()), 
#                  .packages = c("mvtnorm", "ismev","purrr"), 
#                  .combine = rbind, 
#                  .errorhandling = "pass") %dopar% {
#                    est = EVT_est(dat = cbind(PA_scale[,2:5], PA_scale$PnL),
#                                  k = 350, p = p_seq[i])[5:8]
#                  }
#stopCluster(cl)
#colnames(PA_all) = colnames(PA_scale)[-1]
#################################################


#########Confidence region#######################

############################################
## This function implement the bootstrap 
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
  d = ncol(rf)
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
                                if(ind <= ncol(rf)) 
                                  est[ind] = emp_argmax(sample[,ind])
                                return(est)}
  stopCluster(cl)
  names(point_est) = colnames(rf)
  colnames(est_mat) = colnames(rf)
  return(list(point = point_est, boot_est = est_mat))
}

###### Take removing strategy as example
###### for joint strategy, just change ind to NA

PA_boot_b_ind = RST_boot(L = PA_scale$PnL, rf = PA_scale[,-1], 
                         k = 350, ind = "HKD", level = 0.01, B = 1000)
PA_boot_m_ind = RST_boot(L = PA_scale$PnL, rf = PA_scale[,-1], 
                         k = 350, ind = "HKD", level = 0.005, B = 1000)
PA_boot_s_ind = RST_boot(L = PA_scale$PnL, rf = PA_scale[,-1], 
                         k = 350, ind = "HKD", level = 0.001, B = 1000)


############################################
## This function generates points of CR
## Inputs: boot: a list from RST_boot
##         len: length of x-seq/y-seq
##         ind: name of independent rf
##         plot1: index of first rf to plot
##         plot1: index of second rf to plot
###########################################
CR_EVT = function(boot = NULL, len = 200, ind = NA,
                   plot1, plot2){
  d = length(boot$point)
  point = boot$point[c(plot1,plot2)]
  boot_mat = boot$boot_est
  if(!is.na(ind)){
    ind = which(names(boot$point) == ind)
  }
  if(is.na(ind)){
    ind = d+2}
  
  S_est = cov(boot_mat)
  sigma11 = S_est[c(plot1,plot2), c(plot1,plot2)]
  S_con = sigma11
  x = seq(point[1]-15*sqrt(S_con[1,1]), point[1]+15*sqrt(S_con[1,1]), 
          length.out = len)
  y = seq(point[2]-15*sqrt(S_con[2,2]), point[2]+15*sqrt(S_con[2,2]), 
          length.out = len)
  
  mp = expand.grid(x,y)
  
  mp = as.matrix(mp, ncol = 2)
  
  test_stat = rep(0, nrow(mp))
  
  for(i in 1:nrow(mp)){
    
    test_stat[i] = sum(as.numeric(point - mp[i,])%*%solve(S_con)*(point - mp[i,]))
    
  }
  
  test_stat = matrix(test_stat, nrow = len, byrow = F)
  
  return(list(point = point, boot = boot_mat, 
              x = x, y = y, test_stat = test_stat))
}

############################################
## This function plots the CR
## Inputs: L: vector of Portfolio losses
##         rf: matrix of risk factors
##         boot_b: a list from RST_boot with
##                 p = 0.01
##         boot_m: a list from RST_boot with
##                 p = 0.005
##         boot_s: a list from RST_boot with
##                 p = 0.001
##         len: length of x-seq/y-seq
##         ind: name of independent rf
##         plot1: name of first rf
##         plot1: name of second rf
##         alpha: 1 - confidence level
##         legend: plot legend or not
##         loc: location of the legend
###########################################
plot_CR_EVT = function(L, rf, boot_b, boot_m, 
                        boot_s, len = 200, ind = NA, 
                        plot1, plot2, alpha = 0.05,
                        legend = FALSE, loc = "topleft"){
  plot1 = which(colnames(rf) == plot1)
  plot2 = which(colnames(rf) == plot2)
  
  CR_list_b = CR_EVT(boot_b, len, ind, plot1, plot2)
  CR_list_m = CR_EVT(boot_m, len, ind, plot1, plot2)
  CR_list_s= CR_EVT(boot_s, len, ind, plot1, plot2)
  
  
  plot(rf[,plot1], rf[,plot2], pch = 20, 
       xlim = c(min(rf[,plot1]), max(rf[,plot1])),
       ylim = c(min(rf[,plot2]), max(rf[,plot2])), 
       col = "grey", 
       xlab = colnames(rf)[plot1], 
       ylab = colnames(rf)[plot2], 
       cex.lab = 1.3)
  points(CR_list_b$point[1], CR_list_b$point[2], 
         pch = 3, cex = 1.3, lwd = 1.5)
  points(CR_list_m$point[1], CR_list_m$point[2], 
         pch = 5, cex = 1.3, lwd = 1.5)
  points(CR_list_s$point[1], CR_list_s$point[2], 
         pch = 17, cex = 1.3, lwd = 1.5)
  
  contour(CR_list_b$x,CR_list_b$y,CR_list_b$test_stat, 
          levels = qchisq(1-alpha,2), add = T,
          drawlabels = FALSE, lwd = 2, lty = "dashed")
  contour(CR_list_m$x,CR_list_m$y,CR_list_m$test_stat, 
          levels = qchisq(1-alpha,2), add = T,
          drawlabels = FALSE, lty = "solid", lwd = 2)
  contour(CR_list_s$x,CR_list_s$y,CR_list_s$test_stat, 
          levels = qchisq(1-alpha,2), add = T,
          drawlabels = FALSE, lty = "dotted", lwd = 2)              
  if(legend) {
    level_c = paste(as.character((1-alpha)*100), "% CR", sep = "")
    legend(loc, legend = c("losses", "estimate at p = 0.01", 
                           "estimate at p = 0.005", 
                           "estimate at p = 0.001 "),
           col = c("grey",1, 1, 1), lty = c(0,0,0,0),
           pch = c(20,3, 5, 17), lwd = 1.5, cex = 1.3)
  }
}


####### Figure 6
plot_CR_EVT(L = PA_scale$PnL, rf = PA_scale[,-1], 
            boot_b = PA_boot_b_ind, 
            boot_m = PA_boot_m_ind, 
            boot_s = PA_boot_s_ind, len = 200, 
            ind = "HKD", plot1 = "CAD", plot2 = "GBP",
            legend = TRUE)

plot_CR_EVT(L = PA_scale$PnL, rf = PA_scale[,-1], 
            boot_b = PA_boot_b_ind, 
            boot_m = PA_boot_m_ind, 
            boot_s = PA_boot_s_ind, len = 200, 
            ind = "HKD", plot1 = "CAD", plot2 = "AUD")

plot_CR_EVT(L = PA_scale$PnL, rf = PA_scale[,-1], 
            boot_b = PA_boot_b_ind, 
            boot_m = PA_boot_m_ind, 
            boot_s = PA_boot_s_ind, len = 200, 
            ind = "HKD", plot1 = "CAD", plot2 = "HKD")

plot_CR_EVT(L = PA_scale$PnL, rf = PA_scale[,-1], 
            boot_b = PA_boot_b_ind, 
            boot_m = PA_boot_m_ind, 
            boot_s = PA_boot_s_ind, len = 200, 
            ind = "HKD", plot1 = "GBP", plot2 = "AUD")

plot_CR_EVT(L = PA_scale$PnL, rf = PA_scale[,-1], 
            boot_b = PA_boot_b_ind, 
            boot_m = PA_boot_m_ind, 
            boot_s = PA_boot_s_ind, len = 200, 
            ind = "HKD", plot1 = "GBP", plot2 = "HKD")

plot_CR_EVT(L = PA_scale$PnL, rf = PA_scale[,-1], 
            boot_b = PA_boot_b_ind, 
            boot_m = PA_boot_m_ind, 
            boot_s = PA_boot_s_ind, len = 200, 
            ind = "HKD", plot1 = "AUD", plot2 = "HKD")
#################################################


#########Calibration analysis####################

############################################
## This function finds the top-r closest 
## observations to the estimate
## Inputs: dat: matrix of observations
##         ken: vector of Kendall's tau
##         coefficient between rf and L
##         r: number of observations to find
###########################################
test_topr_dist = function(dat, estimate, 
                           ken = NULL, 
                           r = 5){
  estimate = matrix(rep(estimate, nrow(dat)), 
                    nrow = nrow(dat), byrow = T)
  diff = dat - estimate
  if(is.null(ken)) dist = sqrt(rowSums(diff^2))
  if(!is.null(ken)){
    ## weighted distance
    weight = ken
    weight = matrix(rep(weight, nrow(dat)), 
                    nrow = nrow(dat), byrow = T)
    dist = sqrt(rowSums(diff^2*weight))
  }
  
  ind = which(rank(dist) <= r)
  re = cbind(ind, dist[ind])
  re = re[order(re[,2],decreasing=FALSE),]
  return(re)
}


############################################
## This function calculates the inverted 
## distance-weighted mean of y
## Inputs: y: a vector of values
##         dist: a vector of distances for 
##         each component in y
##         p: parameter in the distance-weight
###########################################
### Invert distance weighting
weighted_ave = function(y, dist, p = 4){
  weight = 1/dist
  weight = weight^p/sum(weight^p)
  return(sum(weight*y))
}



##### estimate the 0.99 and 0.999 quantiles pf L
est_up = matrix(NA, nrow = 5000, ncol = 2)
for(i in 1:5000){
  sample = block_boot(data = PA_scale, seed = i)
  est_up[i,1] = GPD_VaR(x = sample[,1], 
                          level = 0.01)
  est_up[i,2] = GPD_VaR(x = sample[,1], 
                          level = 0.001)
}


##### find the top-5 nearest observations

ken = abs(cor(PA_scale$PnL, PA_scale[,-1], 
              method = "kendall"))

A_near_b_ind = test_topr_dist(dat = as.matrix(PA_scale[,-1]), 
                              estimate = PA_boot_b_ind$point, 
                              ken = ken)
A_near_s_ind = test_topr_dist(dat = as.matrix(PA_scale[,-1]), 
                              estimate = PA_boot_s_ind$point,
                              ken = ken)

###### linear regression model
lm_model = lm(PnL~.+0, data =PA_scale)


###### Figure 7
for(i in 1:4){
  plot(PA_scale[,i+1], PA_scale$PnL, pch = 20, col = "gray",
       xlab = colnames(PA_scale)[i+1], 
       ylab = "Portfolio Losses", cex.lab = 1.3)
  points(PA_boot_b_ind$point[i], 
         weighted_ave(PA_scale$PnL[A_near_b_ind[,1]], A_near_b_ind[,2]), 
         pch = 15, cex = 1.3, lwd = 1.5)
  points(PA_boot_s_ind$point[i],
         sum(lm_model$coefficients*PA_boot_s_ind$point), 
         pch = 17, cex = 1.3, lwd = 1.5)
  x = c(rep(min(PA_scale[,i+1]),2), rep(max(PA_scale[,i+1]),2))*1.5

  CL = c(GPD_VaR(PA_scale$PnL, 0.01) - qnorm(0.975)*sd(est_up[,1]),
         GPD_VaR(PA_scale$PnL, 0.01) + qnorm(0.975)*sd(est_up[,1]))
  y = c(CL,CL[2:1])
  polygon(x,y, border = NA, col = adjustcolor("pink", alpha.f=0.2))
  abline(h = GPD_VaR(PA_scale$PnL, 0.01), lty = 1, lwd = 1.5)
  
  CL = c(GPD_VaR(PA_scale$PnL, 0.001) - qnorm(0.975)*sd(est_up[,2]),
         GPD_VaR(PA_scale$PnL, 0.001) + qnorm(0.975)*sd(est_up[,2]))
  y = c(CL,CL[2:1])
  polygon(x,y, border = NA, col = adjustcolor("skyblue", alpha.f=0.2))
  abline(h = GPD_VaR(PA_scale$PnL, 0.001), lty = 2, lwd = 1.5)
  if(i == 1){
    legend("bottomleft", legend = c("estimated scenario at p = 0.01", 
                                    "estimated scenario at p = 0.001  "),
           col = c(rep(1,2)), lty = c(0,0),
           pch = c(15, 17), cex = 1.3, lwd = 1.5)
  }
}
