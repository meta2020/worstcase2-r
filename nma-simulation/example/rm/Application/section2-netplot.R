##
## Section 2
##

rm(list = ls())
library(netmeta)

## EXAMPLE DATA 1 -------
rdata = read.csv("example-data/eg1-antiplatlet.csv")
net.pw = pairwise(
  treat = list(t1, t2, t3),
  event = list(r1, r2, r3),
  n = list(n1, n2, n3),
  data = rdata,
  sm = "OR"
)
net1 = netmeta(TE=TE, seTE=seTE, treat1=treat1, treat2=treat2, studlab=studlab, reference.group = "A",
              data=net.pw, common = F, random = T, method.tau="ML", backtransf =F)

## EXAMPLE DATA 2 -------
rdata = read.csv("example-data/eg2-cipriani.csv")
rdata = rdata[(rdata$z==1),]
net.pw = pairwise(
  treat = list(t1, t2),
  event = list(r1, r2),
  n = list(n1, n2),
  data = rdata,
  sm = "OR"
)
net2 = netmeta(TE=TE, seTE=seTE, treat1=treat1, treat2=treat2, studlab=studlab, reference.group = "A",
              data=net.pw, common = F, random = T, method.tau="ML", backtransf =F)

## EXAMPLE DATA 3 -------
rdata = read.csv("example-data/eg3-turner.csv")
data = rdata[rdata$z==1,c("TE","seTE","design","narms","treat1","treat2","studlab","z","rate")]
net3 = netmeta(TE=TE, seTE=seTE, treat1=treat1, treat2=treat2, studlab=studlab, data=data,
              reference.group = "A", sm="MD", common = F, random = T)

save(net1,net2,net3, file = "net-for-plot.Rdata")


##
## GENRATE PLOTS
##


rm(list = ls())
setEPS(width = 12, height = 4); postscript("netplot.eps")
par(mfrow=c(1,3), mar = c(0.1, 0.1, 2, 0.1))
load("net-for-plot.Rdata")
netgraph(net1, 
         labels = c("Control\n(A)", "Aspirin\n(B)", "Aspirin+\nDipyridamole\n(C)"), 
         points = T, 
         plastic = F,
         scale =1.2,cex=1.5,
         adj = NULL,
         offset = -0.09,
         number.of.studies = T,
         col.number.of.studies = "black",
         bg.number.of.studies = "#8dd3c7",
         start.layout= "circle",
         cex.points = as.vector(table(c(net1$treat1, net1$treat2))),
         thickness = "number.of.studies",col.points = "#bebada",
         col  = "#8dd3c7",
         multiarm =T, col.multiarm = "#ffffb3")
title("A", adj = 0, cex.main=2)

netgraph(net2,
         labels = c("Placebo\n(A)", "Paroxetine\n(B)", "Fluoxetine\n(C)"), 
         points = T, 
         plastic = F,
         scale =1.2,cex=1.5,
         adj = NULL,
         offset =-0.09,
         number.of.studies = T,
         col.number.of.studies = "black",
         bg.number.of.studies = "#8dd3c7",
         start.layout= "circle",
         cex.points = as.vector(table(c(net2$treat1, net2$treat2))),
         thickness = "number.of.studies",col.points = "#bebada",
         col  = "#8dd3c7",
         multiarm =T)
title("B", adj = 0, cex.main=2)

netgraph(net3, 
         labels = c("Placebo\n(A)", "Bupropion SR\n(B)", "Citalopram\n(C)", "Duloxetine\n(D)",
                    "Escitalopram\n(E)", "Fluoxetine\n(F)", "Mirtazapine (G)", "Nefazodone (H)",
                    "Paroxetine\n(I)", "Paroxetine CR\n(J)", "Sertraline (K)", "Venlafaxine\n(L)", "Venlafaxine\nXR (M)"), 
         points = T, 
         plastic = F,
         scale =1.4,cex=1.2,
         adj = NULL,
         offset =0,
         number.of.studies = T,
         col.number.of.studies = "black",
         bg.number.of.studies = "#8dd3c7",
         start.layout= "circle",
         cex.points = as.vector(table(c(net3$treat1, net3$treat2))),
         thickness = "number.of.studies",col.points = "#bebada",
         col  = "#8dd3c7")
title("C", adj = 0, cex.main=2)
par(mfrow=c(1,1))
dev.off()
