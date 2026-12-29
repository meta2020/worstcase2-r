##
## Section 2
##

rm(list = ls())
library(kableExtra)
library(dplyr)

## EXAMPLE DATA 1 -------
rdata = read.csv("example-data/eg1-antiplatlet.csv")%>%
  arrange(design)

data = data.frame(
  A = sprintf("%0.0f / %0.0f", rdata$r1,rdata$n1),
  B = sprintf("%0.0f / %0.0f", rdata$r2,rdata$n2),
  C = sprintf("%0.0f / %0.0f", rdata$r3,rdata$n3)
  )
data$C[8:25]=data$B[8:25]
data$B[8:25]=""
data$B[8:25]=data$A[22:25]
data$A[22:25]=""
data$C[1:7]=""
data$Design = rdata$design

data%>%kbl(
  caption = "Data of Example 1",
  # format = ifelse(save.tex, "latex", "html"),
  format = "latex",
  longtable = F, 
  booktabs = T,
  align = "r",
  position = "!htb",
  # linesep = c("", "", "", "", "\\addlinespace"),
  escape = FALSE,
  label = "eg1")%>%
  footnote(general = "
			ABC", 
           escape = FALSE, 
           threeparttable = TRUE,  
           general_title = "") %>%
  kable_styling("striped")

## EXAMPLE DATA 2 -------
rdata = read.csv("example-data/eg2-cipriani.csv")%>%
  arrange(design)
data = data.frame(
  y1 = sprintf("%0.0f / %0.0f", rdata$r1,rdata$n1),
  y2 = sprintf("%0.0f / %0.0f", rdata$r2,rdata$n2),
  t1 = rdata$t1,
  t2 = rdata$t2
)

A = ifelse(data$t2=="A", data$y2, "")
C = ifelse(data$t1=="C", data$y1, "")
B = ifelse(data$t1=="B", data$y1, "")
B[86:95]=data$y2[86:95]
data1 = data.frame(A=A,B=B,C=C)
data1$Design = rdata$design
data1$select = rdata$z
data1%>%kbl(
  caption = "Data of Example 2",
  # format = ifelse(save.tex, "latex", "html"),
  format = "latex",
  longtable = T, 
  booktabs = T,
  align = "r",
  position = "!htb",
  linesep = c(""),
  escape = FALSE,
  label = "eg2")%>%
  kable_styling("striped", font_size = 9)

## EXAMPLE DATA 3-------
rdata = read.csv("example-data/eg3-turner.csv")%>%
  arrange(design)
t1 = paste0(rdata$TRT1," ($",rdata$treat1,"$)")
t2 = paste0(rdata$TRT2," ($",rdata$treat2,"$)")
data = data.frame(TE=round(rdata$TE,3),seTE=round(rdata$seTE,3),t1,t2,Design=rdata$design,Selected=rdata$z)
data%>%kbl(
  caption = "Data of Example 3",
  # format = ifelse(save.tex, "latex", "html"),
  format = "latex",
  longtable = T, 
  booktabs = T,
  align = "r",
  position = "!htb",
  linesep = c(""),
  escape = FALSE,
  label = "eg3")%>%
  kable_styling("striped", font_size = 9)
