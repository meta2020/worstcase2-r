##
## TRANSFORAMING BINARY DATA
##
rm(list = ls())
library(netmeta)
library(tidyr)
library(dplyr)
library(mnormt)
source("nma.mle.nopb.R")
source("embrace-3arm.R")
source("embrace-2arm-cm.tau.rho.R")
source("embrace-2arm.R")

## TRIANGLE META
## EXAMPLE DATA 1, UNKNOWN RATE----
rdata = read.csv("example-data/eg1-antiplatlet-3arm.csv")
net.pw = pairwise(
  treat = list(t1, t2, t3),
  event = list(r1, r2, r3),
  n = list(n1, n2, n3),
  data = rdata,
  sm = "OR"
)
data = net.pw[,c("TE","seTE","design","narms","treat1","treat2","studlab")]
data = data[!(data$design==4&data$treat1=="B"&data$treat2=="C"),]
write.csv(data, "anadata/eg1.csv", row.names = F, na="")


## ESTIMATES WITHOUT PB
# nma.3arm.nopb(data=data, 
#               common.tau=T, 
#               rho = 0,
#               init.value = NA)  

nma.mle = nma.3arm.nopb(data=data, 
              common.tau=F, 
              rho = 0.4,
              init.value = NA) 
nma.mle
par.est = round(nma.mle$par,6)
par.est=par.est %>% t() %>% as.data.frame()
write.csv(par.est, "anadata/eg1-par.csv", row.names = F)

## EMBRACE
myEM3(rep(0.1, 19),data, rho_w=0.4, tol=1e-4, maxit=50)  ## REVISED MYEM

##  ESTIMATE BY NETMETA
net = netmeta(TE=TE, seTE=seTE, treat1=treat1, treat2=treat2, studlab=studlab, reference.group = "A",
              data=net.pw, common = F, random = T, method.tau="ML", backtransf =F)
netgraph(net, points = T, 
         plastic = F,
         scale =1.1,cex=1,
         adj = NULL,
         offset =-0.01,
         number.of.studies = T,
         col.number.of.studies = "black",
         bg.number.of.studies = "#66c2a5",
         start.layout= "circle",
         cex.points = as.vector(table(c(net$treat1, net$treat2))),
         thickness = "number.of.studies",col.points = "#8da0cb",
         col  = "#66c2a5",
         multiarm =T)

ord <- c("A", "B", "C")
funnel(net, order = ord,
       method.bias = c("Egger", "Begg", "Thompson"), digits.pval = 2)



## PAIRWISE META
## EXAMPLE DATA 2, KNOWN RATE
rdata = read.csv("example-data/eg2-cipriani-3arm.csv")
rdata = rdata[(rdata$narms!=3)&(rdata$z==1),]
net.pw = pairwise(
  treat = list(t1, t2),
  event = list(r1, r2),
  n = list(n1, n2),
  data = rdata,
  sm = "OR"
)
data = net.pw[,c("TE","seTE","design","narms","treat1","treat2","studlab","z","rate")]
write.csv(data, "anadata/eg2.csv", row.names = F, na="")

## ESTIMATES WITHOUT PB
nma.mle = nma.pairwise.nopb(data=data, 
                            common.tau=F, 
                            init.value = NA) 
nma.mle
par.est = round(nma.mle$par,6)
par.est=par.est %>% t() %>% as.data.frame()
write.csv(par.est, "anadata/eg2-par.csv", row.names = F)

## EMBRACE
myEM2(rep(0.1, 14),data, tol=1e-4, maxit=50)  ## REVISED MYEM
myEM2.com(rep(0.1, 10),data, tol=1e-4, maxit=50)  ## REVISED MYEM

##  ESTIMATE BY NETMETA
net = netmeta(TE=TE, seTE=seTE, treat1=treat1, treat2=treat2, studlab=studlab, reference.group = "A",
              data=net.pw, common = F, random = T, method.tau="ML", backtransf =F)
netgraph(net, points = T, 
         plastic = F,
         scale =1.1,cex=1,
         adj = NULL,
         offset =-0.01,
         number.of.studies = T,
         col.number.of.studies = "black",
         bg.number.of.studies = "#66c2a5",
         start.layout= "circle",
         cex.points = as.vector(table(c(net$treat1, net$treat2))),
         thickness = "number.of.studies",col.points = "#8da0cb",
         col  = "#66c2a5")

ord <- c("A", "B", "C")
funnel(net, order = ord,
       method.bias = c("Egger", "Begg", "Thompson"), digits.pval = 2)

## STAR META
## EXAMPLE DATA 3, KNOWN RATE
rdata = read.csv("example-data/eg3-turner-star.csv")
data = rdata[rdata$z==1,c("TE","seTE","design","narms","treat1","treat2","studlab","z","rate")]
write.csv(data, "anadata/eg3.csv", row.names = F)

## ESTIMATES WITHOUT PB
nma.mle = nma.star.nopb(data=data, 
                        common.tau = T,
                        init.value = NA)
nma.mle
par.est = round(nma.mle$par,6)
par.est=par.est %>% t() %>% as.data.frame()
write.csv(par.est, "anadata/eg3-par.csv", row.names = F)

## SAME WITH NETMETA
net = netmeta(TE=TE, seTE=seTE, treat1=treat1, treat2=treat2, studlab=studlab, data=data,
              reference.group = "A", sm="MD", common = F, random = T)
netgraph(net, points = T, 
         plastic = F,
         scale =1.1,cex=1,
         adj = NULL,
         offset =-0.01,
         number.of.studies = T,
         col.number.of.studies = "black",
         bg.number.of.studies = "#66c2a5",
         start.layout= "circle",
         cex.points = as.vector(table(c(net$treat1, net$treat2))),
         thickness = "number.of.studies",col.points = "#8da0cb",
         col  = "#66c2a5")

ord = LETTERS[1:13]
funnel(net, order = ord,
       method.bias = c("Egger", "Begg", "Thompson"), digits.pval = 2)


