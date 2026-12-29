##‘ FUNCTION FOR MLE OF 3-ARM NMA
##' @par data               Data with names "TE","seTE","design","narms","treat1","treat2","studlab"
##' @par common.tau         Whether to estimate a common tau (TRUE) or heterogeneous tau's (FALSE)
##' @par rho                The correlation coefficient in cov(y_{i,AC}, y_{i,BC}) in design A:B:C; 
##'                         Usually set 0; if NA, then it is estimated from data
##' @par init.value         Initial values for theta and tau, either NA or a a vector          
##

nma.3arm.nopb = function(
    data, 
    common.tau=T, 
    rho = NA,
    init.value = NA){
  
  loglik.nopb=function(par, indata){ 
    
    ## WHETHER THERE IS 3-ARM TRIAL
    data.data3 = indata[indata$narms==3,]
    if(nrow(data.data3)>0){
      
      theta = c(par[1],par[2], par[2]-par[1])
      if(common.tau) tau = rep(par[3],4) else tau = par[3:6]
      
    } else {
      
      theta = c(par[1],par[2], par[1]-par[2])
      if(common.tau) tau = rep(par[3],3) else tau = par[3:5]

      }
    
    result=0
    ## 2 ARM DATA FOR UNIVARIATE NORMAL MODEL
    data.data2 = indata[indata$narms==2,]
    for (i in 1:max(data.data2$design)){
      theta.hat=data.data2[data.data2$design==i,"TE"]
      s        =data.data2[data.data2$design==i,"seTE"]
      result = result + sum(dnorm(theta.hat, mean=theta[i], sd=(sqrt(tau[i]^2 + s^2)), log=TRUE))
    }
    
    ## 3 ARM DATA FOR BIVAIRATE NORMAL MODEL

    f=0
    if(nrow(data.data3)>0){
      data.data3$treat12 = paste0(data.data3$treat1,data.data3$treat2)
      data.data3 = data.data3 %>% dplyr::select(-"treat1", -"treat2")
      data.data3 = data.data3%>%
        pivot_wider(
          names_from = treat12, 
          values_from = c(TE, seTE)     
        )%>%as.data.frame()
      if(is.na(rho)) data.data3$cov = with(data.data3, (seTE_AB^2+seTE_AC^2-seTE_BC^2)/(seTE_AB*seTE_AC))%>% c() else data.data3$cov = with(data.data3, rho*seTE_AB*seTE_AC)%>% c()
      
      theta.hat=data.data3[,c("TE_AB","TE_AC")]
      s        =data.data3[,c("seTE_AB","seTE_AC","cov")]

      for ( i in 1:(nrow(theta.hat))){
        mu.sigma=matrix(c(tau[4]^2+s[i,1]^2, tau[4]^2/2+s[i,3],
                          tau[4]^2/2+s[i,3], tau[4]^2+s[i,2]^2),2,2)
        if(is.null(pd.solve(mu.sigma, silent = F))) f[i]= NA else f[i] = dmnorm(theta.hat[i,], mean=theta[1:2], mu.sigma, log=TRUE)  
      }
    }
    result=result+sum(f)
    return(-result)
}
  
  
  ## WHETHER THERE IS 3-ARM TRIAL
  data.data3 = data[data$narms==3,]
  if(nrow(data.data3)>0){
   
    if(common.tau) {
      if(sum(is.na(init.value))>0) init = rep(0.1,3) else init = init.value[1:3]
      lb = c(rep(-Inf,2),rep(0,1))
      ub = c(rep( Inf,2),rep(Inf,1))
    }
    else {
      if(sum(is.na(init.value))>0) init = rep(0.1,6) else init = init.value[1:6]
      lb = c(rep(-Inf,2),rep(0,4))
      ub = c(rep( Inf,2),rep(Inf,4))
    }
    
  } else {

    if(common.tau) {
      if(sum(is.na(init.value))>0) init = rep(0.1,3) else init = init.value[1:3]
      lb = c(rep(-Inf,2),rep(0,1))
      ub = c(rep( Inf,2),rep(Inf,1))
    }
    else {
      if(sum(is.na(init.value))>0) init = rep(0.1,5) else init = init.value[1:5]
      lb = c(rep(-Inf,2),rep(0,3))
      ub = c(rep( Inf,2),rep(Inf,3))
    }
    
  }

    opt = try(nlminb(init, 
               loglik.nopb, indata=data,
               lower = lb, 
               upper = ub))
    
    if(!inherits(opt, "try-error")) names(opt$par) = c("theta_AB", "theta_AC", paste0("tau",seq_len(length(opt$par)-2)))
  
  return(opt)
    
}


##‘ FUNCTION FOR MLE OF 3-ARM NMA
##' @par data               Data with names "TE","seTE","design","narms","treat1","treat2","studlab"
##' @par common.tau         Whether to estimate a common tau (TRUE) or heterogeneous tau's (FALSE)
##' @par rho                The correlation coefficient in cov(y_{i,AC}, y_{i,BC}) in design A:B:C; 
##'                         Usually set 0; if NA, then it is estimated from data
##' @par init.value         Initial values for theta and tau, either NA or a a vector          
##

nma.pairwise.nopb = function(
    data, 
    common.tau=T, 
    init.value = NA){
  
  loglik.nopb=function(par, indata){ 

    theta = c(par[1],par[2], par[2]-par[1])
    if(common.tau) tau = rep(par[3],3) else tau = par[3:5]
  
    result=0

    for (i in 1:max(indata$design)){
      theta.hat=indata[indata$design==i,"TE"]
      s        =indata[indata$design==i,"seTE"]
      result = result + sum(dnorm(theta.hat, mean=theta[i], sd=(sqrt(tau[i]^2 + s^2)), log=TRUE))
    }
    
    return(-result)
  }

  if(common.tau) {
    if(sum(is.na(init.value))>0) init = rep(0.1,3) else init = init.value[1:3]
    lb = c(rep(-Inf,2),rep(0,1))
    ub = c(rep( Inf,2),rep(Inf,1))
  }
  else {
    if(sum(is.na(init.value))>0) init = rep(0.1,5) else init = init.value[1:5]
    lb = c(rep(-Inf,2),rep(0,3))
    ub = c(rep( Inf,2),rep(Inf,3))
  }
    
  opt = nlminb(init, 
           loglik.nopb, indata=data,
           lower = lb, 
           upper = ub)
  
  if(!inherits(opt, "try-error")) names(opt$par) = c("theta_AB","theta_AC", paste0("tau", seq_len(length(opt$par)-2)))
  
  return(opt)
    
}

##' FUNCTION FOR MLE OF 3-ARM NMA
##' @par data               Data with names "TE","seTE","design","narms","treat1","treat2","studlab"
##' @par common.tau         Whether to estimate a common tau (TRUE) or heterogeneous tau's (FALSE)
##' @par rho                The correlation coefficient in cov(y_{i,AC}, y_{i,BC}) in design A:B:C; 
##'                         Usually set 0; if NA, then it is estimated from data
##' @par init.value         Initial values for theta and tau, either NA or a a vector          
##
nma.star.nopb = function(
    data=data,
    common.tau=T,
    init.value = NA){
  
  n = max(data$design)
  loglik.nopb=function(par, indata){ 
    # theta=rep(0.5, 12); tau=rep(0.1,12)
    theta = par[1:n]
    if(common.tau) tau = rep(par[n+1], n) else tau = rep(par[n+1:2*n])
    
    result=0
    ## 2 ARM DATA FOR UNIVARIATE NORMAL MODEL
    
    for (i in 1:n){
      theta.hat=indata[indata$design==i,"TE"]
      s        =indata[indata$design==i,"seTE"]
      result = result + sum(dnorm(theta.hat, mean=theta[i], sd=(sqrt(tau[i]^2 + s^2)), log=TRUE))
    }
    
    return(-result)
  }
  
  ## ONLY ESTIMATE THETA AND TAU USES ESTIMATE FROM NETMETA  
  if(common.tau) {
    if(is.na(init.value)) init = rep(0.3,n+1) else init = init.value  
    lb = c(rep(-Inf,n), rep(0,1))
    ub = c(rep( Inf,n), rep(Inf,1))
  } else {
    if(is.na(init.value)) init = rep(0.3,2*n) else init = init.value ##,net$tau2
    lb = c(rep(-Inf,n), rep(0,n))
    ub = c(rep( Inf,n), rep(Inf,n))
  }
  
  opt = nlminb(init, 
           loglik.nopb, indata=data,
           lower = lb, 
           upper = ub)
  
  if(!inherits(opt, "try-error")) names(opt$par) = c(paste0("theta_A", LETTERS[2:(n+1)]), paste0("tau",seq_len(length(opt$par)-n)))
  
  return(opt)
}