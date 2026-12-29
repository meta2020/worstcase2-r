rm(list = ls())
library(netmeta)
library(tidyr)
library(dplyr)
library(mnormt)
source("nma.mle.nopb.R")


## 1. TRIANGLE META
## EXAMPLE DATA 1, UNKNOWN RATE
rdata = read.csv("example-data/eg1-antiplatlet.csv")
net.pw = pairwise(
  treat = list(t1, t2, t3),
  event = list(r1, r2, r3),
  n = list(n1, n2, n3),
  data = rdata,
  sm = "OR"
)
data = net.pw[,c("TE","seTE","design","narms","treat1","treat2","studlab")]
data1 = data[!(data$design==4&data$treat1=="B"&data$treat2=="C"),]
write.csv(data1, "anadata/eg1.csv", row.names = F, na="")

## ESTIMATE WITHOUT PB
nma.mle1.1 = nma.3arm.nopb(
  data=data1, common.tau=T, rho = 0, init.value = NA) 
nma.mle1.2 = nma.3arm.nopb(
  data=data1, common.tau=F, rho = 0, init.value = NA) 

par.est = round(rbind(nma.mle1.2$par, c(nma.mle1.1$par, rep(nma.mle1.1$par[3],3))),6)%>% as.data.frame()
write.csv(par.est, "anadata/eg1-par.csv", row.names = F)


## 2. PAIRWISE META
## EXAMPLE DATA 2, KNOWN RATE
rdata = read.csv("example-data/eg2-cipriani.csv")
rdata = rdata[(rdata$z==1),]
net.pw = pairwise(
  treat = list(t1, t2),
  event = list(r1, r2),
  n = list(n1, n2),
  data = rdata,
  sm = "OR"
)
data2 = net.pw[,c("TE","seTE","design","narms","treat1","treat2","studlab","z","rate")]
write.csv(data2, "anadata/eg2.csv", row.names = F, na="")

## ESTIMATES WITHOUT PB
nma.mle2.1 = nma.pairwise.nopb(
  data=data2, common.tau=T, init.value = NA) 
nma.mle2.2 = nma.pairwise.nopb(
  data=data2, common.tau=F, init.value = NA) 

par.est = round(rbind(nma.mle2.2$par, c(nma.mle2.1$par, rep(nma.mle2.1$par[3],2))),6)%>% as.data.frame()
write.csv(par.est, "anadata/eg2-par.csv", row.names = F)


## 3. STAR META
## EXAMPLE DATA 3, KNOWN RATE
rdata = read.csv("example-data/eg3-turner.csv")
data3 = rdata[rdata$z==1,c("TE","seTE","design","narms","treat1","treat2","studlab","z","rate")]
write.csv(data3, "anadata/eg3.csv", row.names = F)

## ESTIMATES WITHOUT PB
nma.mle3.1 = nma.star.nopb(
  data=data3, common.tau = T, init.value = NA)

par.est = round(nma.mle3.1$par,6)%>%t()%>% as.data.frame()
write.csv(par.est, "anadata/eg3-par.csv", row.names = F)
