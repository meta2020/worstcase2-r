rm(list = ls())
library(netmeta)
library(tidyr)
library(dplyr)
library(mnormt)

source("embrace-3arm.R")
source("embrace-2arm.R")
source("Ning2017.R")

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


## EMBRACE
embrace1 = myEM3(rep(0.1, 19),data1, rho_w=0, tol=1e-4, maxit=50)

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

## EMBRACE
embrace2 = myEM2(rep(0.1, 14),data2, tol=1e-4, maxit=50)  ## REVISED MYEM

## 3. STAR META
## EXAMPLE DATA 3, KNOWN RATE
rdata = read.csv("example-data/eg3-turner.csv")
data3 = rdata[rdata$z==1,c("TE","seTE","design","narms","treat1","treat2","studlab","z","rate")]
write.csv(data3, "anadata/eg3.csv", row.names = F)


## NING2017
data3.I = data3[data3$treat2=="I",]
embrace3 = CopasLikeSelection(y=data3.I$TE, s=data3.I$seTE, tol=1e-4, maxit=50)  ## REVISED MYEM

save(embrace1,embrace2, embrace3, file = "embrace.Rdata")