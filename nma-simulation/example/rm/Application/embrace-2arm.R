library(MASS)
library(mnormt)
library(numDeriv)

# Full network meta analysis #
#########################################################
###### functions ######


E.m2=function(para,data){ # used for E step in EM
  #Calculates expected number of missing studies for each observed data point in E step
  #Returns list of values of E[m] for all 4 study designs
  #para=vector of parameter values
  #data=simulated dataset
  #rho_w= within-study correlation, assumed known and constant for multi-arm studies
  #aa=indicator for assuming maximally flexible form of copas' model (i.e. two correlation parameters for 3-arm studies)
  
  theta=para[1:3] ; theta[3]=para[2]-para[1];  tao.trans=para[c(3,13,14)] ;   
  rho.trans=para[4:6]
  gamma0=para[7:9];    gamma1=para[10:12]
  
  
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
  
  return(m)
}

E.loglik2=function(para,data,myM){ # used for M step in EM
  #computes negative complete data log-likelihood in M step
  #para=vector of parameter values
  #data=simulated dataset
  #myM=list of values for E[m] for all 4 study designs
  #rho_w= within-study correlation, assumed known and constant for multi-arm studies
  #aa=indicator for assuming maximally flexible form of copas' model (i.e. two correlation parameters for 3-arm studies)
  
  theta=para[1:3] ; theta[3]=para[2]-para[1];  tao.trans=para[c(3,13,14)] ;   
  rho.trans=para[4:6]
  gamma0=para[7:9];    gamma1=para[10:12]
  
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
  
  result = sum(logL)
  return(-result) #negative complete-data log-likelihood
}

myEM2 = function(init,data,tol=1e-6, maxit=100, verbose=FALSE){
  #performs iterative EM algorithm, with maximization using optim function
  #returns converged parameter values, hessian matrix and final negative complete-data log-likelihood
  #init=vector of parameter values
  #data=simulated dataset
  #tol=convergence criteria
  #maxit=max number of iterations
  #rho_w= within-study correlation, assumed known and constant for multi-arm studies
  #aa=indicator for assuming maximally flexible form of copas' model (i.e. two correlation parameters for 3-arm studies)
  
  
  counter = 0
  
  myM= E.m2(init,data) 
  par.old=init
  if(verbose) cat("iter = ", counter, "par = ", par.old, "\n")

  lower = rep(-Inf, 14)
  upper = rep( Inf, 14)
  
  while (counter <= maxit) {
    counter = counter + 1
    #output = optim(par.old,E.loglik2,data=data,m=myM,method="Nelder-Mead", control = list(maxit = 1000))
    output = optim(par.old,E.loglik2,data=data,myM=myM,
                   method="L-BFGS-B", lower = lower, upper = upper,
                   control = list(maxit = 100))    # rho_w=rho_w,
    par.new=output$par
    names(par.new)[1:2] = c("theta_AB","theta_AC")
    names(par.new)[c(3,13,14)] = paste0("tau",1:3)
    names(par.new)[4:6] = paste0("rho",1:3)
    names(par.new)[7:9] = paste0("gamma0",1:3)
    names(par.new)[10:12] = paste0("gamma1",1:3)
    
    if(verbose) cat("iter = ", counter, "P = ", round(par.new,2), "\n")
    
    if (max(abs(par.new-par.old)) < tol){  
      if(verbose) cat("Successfully Converged \n iter = ", counter, "par = ", par.new, "\n")
      par.new[c(3,13,14)] = exp(par.new[c(3,13,14)])
      par.new[c(4:6)] = (exp(par.new[c(4:6)])-1)/(exp(par.new[c(4:6)])+1)
      return(list(par = par.new, H = output$hessian,conv=1, value=output$value, counter=counter,
                  E.m2(par.new,data)))
    } else {
      par.old = par.new
      myM = E.m2(par.new,data)    # ,rho_w=rho_w
    }
  }
  cat("Convergence Failed \n")
  par.new[c(3,13,14)] = exp(par.new[c(3,13,14)])
  par.new[c(4:6)] = (exp(par.new[c(4:6)])-1)/(exp(par.new[c(4:6)])+1)
  return(list(par = par.new, H = output$hessian, conv=0, value=output$value, counter=counter))
}  



