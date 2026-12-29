library(MASS)
library(mnormt)
library(numDeriv)

# Full network meta analysis #
#########################################################
###### functions ######


E.m3=function(para,data,rho_w=0.4){ # used for E step in EM
  #Calculates expected number of missing studies for each observed data point in E step
  #Returns list of values of E[m] for all 4 study designs
  #para=vector of parameter values
  #data=simulated dataset
  #rho_w= within-study correlation, assumed known and constant for multi-arm studies
  #aa is set as TRUE =indicator for assuming maximally flexible form of copas' model (i.e. two correlation parameters for 3-arm studies)
  
  theta=para[1:3] ; theta[3]=para[2]-para[1];  tao.trans=para[c(3,17,18,19)] ;   
  rho.trans=para[4:8]
  gamma0=para[c(8:11)+1];    gamma1=para[c(12:15)+1]
    
  
  tao=exp(tao.trans) #untransform
  rho=(exp(rho.trans)-1)/(exp(rho.trans)+1) #untransform
  
  m=list()
  data.data2 = data[data$narms==2,]
  for (i in 1:3){
    if (length(tao)>1){tao.i = tao[i]}else{tao.i = tao}
    theta.hat=data.data2[data.data2$design==i,"TE"]
    s        =data.data2[data.data2$design==i,"seTE"]
    junk1=gamma0[i] + gamma1[i]/s + rho[i]*s*(theta.hat-theta[i])/(tao.i^2+s^2)   
    junk2=sqrt(1-rho[i]^2*s^2/(tao.i^2+s^2))
    v=junk1/junk2
    v[v < -37] = -37
    v[v > 37] = 37
    p1=abs(pnorm(v) - 1e-20)
    p2=abs(pnorm(-v) - 1e-20)
    m[[i]]=p2/p1
    #m[[i]]= pmin(p2/p1, q.max)
  }
  
  data.data3 = data[data$narms==3,]
  data.data3$treat12 = paste0(data.data3$treat1,data.data3$treat2)
  data.data3 = data.data3 %>% dplyr::select(-"treat1", -"treat2")
  data.data3 = data.data3%>%
    pivot_wider(
      names_from = treat12, 
      values_from = c(TE, seTE)     
    )%>%as.data.frame()
  theta.hat=data.data3[,c("TE_AB","TE_AC")] #theta.hat=matrix(theta.hat,nc=2)
  s        =data.data3[,c("seTE_AB","seTE_AC")] #s=matrix(s,nc=2)
  
  if (length(tao)>=4){tao.4 = tao[4]}else{tao.4 = tao}
  p1=p2=NULL
  for ( j in 1:length(s[,1])){
    # temp1=c(rho[4]*s[j,1],rho[4]*s[j,2])
    temp1=c(rho[4]*s[j,1],rho[5]*s[j,2])
    temp2=matrix(c(tao.4^2+s[j,1]^2,              tao.4^2/2+rho_w*s[j,1]*s[j,2],
                   tao.4^2/2+rho_w*s[j,1]*s[j,2], tao.4^2+s[j,2]^2),nc=2,nr=2)
    temp3=c(theta.hat[j,1]-theta[1],theta.hat[j,2]-theta[2])
    
    junk1=gamma0[4] + gamma1[4]/apply(s,1,mean)[j] + temp1 %*% solve(temp2)%*% temp3
    junk2=1-temp1 %*% solve(temp2)%*% temp1
    v=ifelse(junk2<=0,37*sign(junk1),junk1/sqrt(junk2))
    v[v < -37] = -37
    v[v > 37] = 37
    p1[j]=abs(pnorm(v) - 1e-20)
    p2[j]=abs(pnorm(-v) - 1e-20)
  }
  m[[4]]=p2/p1
  #m[[4]] = pmin(p2/p1, q.max)

  return(m)
}

E.loglik3=function(para,data,myM,rho_w=0.4){ # used for M step in EM
  #computes negative complete data log-likelihood in M step
  #para=vector of parameter values
  #data=simulated dataset
  #myM=list of values for E[m] for all 4 study designs
  #rho_w= within-study correlation, assumed known and constant for multi-arm studies
  #aa=indicator for assuming maximally flexible form of copas' model (i.e. two correlation parameters for 3-arm studies)
  
  theta=para[1:3] ; theta[3]=para[2]-para[1];  tao.trans=para[c(3,17,18,19)] ;   
  rho.trans=para[4:8]
  gamma0=para[9:12];    gamma1=para[13:16]
  
  tao=exp(tao.trans) #untransform
  rho=(exp(rho.trans)-1)/(exp(rho.trans)+1) #untransform
  
  result=0
  logL = c()
  data.data2 = data[data$narms==2,]
  for ( i in 1:3){
    if (length(tao)>1){tao.i = tao[i]}else{tao.i = tao}
    theta.hat=data.data2[data.data2$design==i,"TE"]
    s        =data.data2[data.data2$design==i,"seTE"]
    junk1=gamma0[i] + gamma1[i]/s + rho[i]*s*(theta.hat-theta[i])/(tao.i^2+s^2)
    junk2=sqrt(1-rho[i]^2*s^2/(tao.i^2+s^2))
    v=junk1/junk2
    v[v < -37] = -37
    v[v > 37] = 37
    p1=abs(pnorm(v) - 1e-20)
    p2=abs(pnorm(-v) - 1e-20)
    logL = c(logL, log(p1)+myM[[i]]*log(p2)+(myM[[i]]+1)*dnorm(theta.hat, mean=theta[i], sd=(sqrt(tao.i^2 + s^2)), log=TRUE)) 
    # result=result+sum()
  }
  
  f=NULL

  data.data3 = data[data$narms==3,]
  data.data3$treat12 = paste0(data.data3$treat1,data.data3$treat2)
  data.data3 = data.data3 %>% dplyr::select(-"treat1", -"treat2")
  data.data3 = data.data3%>%
    pivot_wider(
      names_from = treat12, 
      values_from = c(TE, seTE)     
    )%>%as.data.frame()
  theta.hat=data.data3[,c("TE_AB","TE_AC")] #theta.hat=matrix(theta.hat,nc=2)
  s        =data.data3[,c("seTE_AB","seTE_AC")] #s=matrix(s,nc=2)

  if (length(tao)>=4){tao.4 = tao[4]}else{tao.4 = tao}
  for ( j in 1:length(s[,1])){
    # temp1=c(rho[4]*s[j,1],rho[4]*s[j,2])
    temp1=c(rho[4]*s[j,1],rho[5]*s[j,2])
    
    temp2=matrix(c(tao.4^2+s[j,1]^2,               tao.4^2/2+rho_w*s[j,1]*s[j,2],
                   tao.4^2/2+rho_w*s[j,1]*s[j,2]  ,tao.4^2+s[j,2]^2),nc=2,nr=2)
    temp3=c(theta.hat[j,1]-theta[1],theta.hat[j,2]-theta[2])
    
    if(det(temp2) <= 0) cat('tao_s1_s2_rho_w=', tao.4, s[j,1], s[j,2], rho_w, '\n')
    
    junk1=gamma0[4] + gamma1[4]/apply(s,1,mean)[j] + temp1 %*% solve(temp2)%*% temp3
    junk2=1-temp1 %*% solve(temp2)%*% temp1
    
    v=ifelse(junk2<=0,37*sign(junk1),junk1/sqrt(junk2))
    v[v < -37] = -37
    v[v > 37] = 37
    p1=abs(pnorm(v) - 1e-20)
    p2=abs(pnorm(-v) - 1e-20)
    mu=c(theta[1],theta[2])
    
    mu.sigma = temp2
    if(det(mu.sigma) < 0) cat('tao_s1_s2_rho_w=', tao.4, s[j,1], s[j,2], rho_w, '\n')
    f[j] = log(p1)+myM[[4]][j]*log(p2)+(myM[[4]][j]+1)*dmnorm(cbind(theta.hat[j,1],theta.hat[j,2]), mu, mu.sigma,log=TRUE)
  }
  
  logL = c(logL, f)
  result = sum(logL)
  return(-result) #negative complete-data log-likelihood
}

myEM3 = function(init,data,tol=1e-6, maxit=100,rho_w=0.4, verbose=FALSE){
  #performs iterative EM algorithm, with maximization using optim function
  #returns converged parameter values, hessian matrix and final negative complete-data log-likelihood
  #init=vector of parameter values
  #data=simulated dataset
  #tol=convergence criteria
  #maxit=max number of iterations
  #rho_w= within-study correlation, assumed known and constant for multi-arm studies
  #aa=indicator for assuming maximally flexible form of copas' model (i.e. two correlation parameters for 3-arm studies)
  
  
  counter = 0
  
  myM= E.m3(init,data,rho_w) 
  par.old=init
  if(verbose) cat("iter = ", counter, "par = ", par.old, "\n")
  
  
  lower = c(rep(-Inf, 8), rep(-Inf, 11))
  upper = c(rep( Inf, 8), rep( Inf, 11))
  
  
  while (counter <= maxit) {
    counter = counter + 1
    #output = optim(par.old,E.loglik3,data=data,m=myM,method="Nelder-Mead", control = list(maxit = 1000))
    output = optim(par.old,E.loglik3,data=data,myM=myM,rho_w=rho_w,
                   method="L-BFGS-B", lower = lower, upper = upper,
                   control = list(maxit = 100))    # rho_w=rho_w,
    par.new=output$par
    names(par.new)[1:2] = c("theta_AB","theta_AC")
    names(par.new)[c(3,17,18,19)] = paste0("tau",1:4)
    names(par.new)[c(4:8)] = c(paste0("rho",1:3),"rho41","rho42")
    names(par.new)[c(9:12)] = paste0("gamma0",1:4)
    names(par.new)[c(13:16)] = paste0("gamma1",1:4)
    
    if(verbose) cat("iter = ", counter, "P = ", round(par.new,2), "\n")
    
    if (max(abs(par.new-par.old)) < tol){  
      if(verbose) cat("Successfully Converged \n iter = ", counter, "par = ", par.new, "\n")
      par.new[c(3,17,18,19)] = exp(par.new[c(3,17,18,19)])
      par.new[c(4:8)] = (exp(par.new[c(4:8)])-1)/(exp(par.new[c(4:8)])+1)
      return(list(par = par.new, H = output$hessian, conv=1, value=output$value, counter=counter,
                  M = E.m3(par.new,data,rho_w=rho_w)))
    } else {
      par.old = par.new
      myM = E.m3(par.new,data,rho_w=rho_w)    # ,rho_w=rho_w
    }
  }
  cat("Convergence Failed \n")
  par.new[c(3,17,18,19)] = exp(par.new[c(3,17,18,19)])
  par.new[c(4:8)] = (exp(par.new[c(4:8)])-1)/(exp(par.new[c(4:8)])+1)
  return(list(par = par.new, H = output$hessian, conv=0, value=output$value, counter=counter))
}  



