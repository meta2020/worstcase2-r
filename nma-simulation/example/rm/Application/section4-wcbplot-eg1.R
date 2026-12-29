##
## PLOTS TO SHOW THE RESULTS OF WORST-CASE BOUNDS
##
rm(list=ls())
library(ggplot2)
library(gridExtra)
library(dplyr)


## EXAMPLE 1

mle.est1 = read.csv("anadata/eg1-par.csv")
mle.est1$theta_BC = mle.est1$theta_AC-mle.est1$theta_AB

data1 = na.omit(read.csv("SAS/result-full-nma.csv"))%>%
  pivot_longer(
  cols = starts_with("m"),  # Columns to stack
  names_to = "theta",            # New column for variable names
  values_to = "value") %>% as.data.frame()

## A
data.ab = data1%>%
  filter(p1 == p2, p2 == p3, p3 == p4, theta%in%c("maxb_AB","minb_AB")) %>% 
  dplyr::select(p1,theta,value)%>%
  arrange(theta, desc(p1))

p1=ggplot(data.ab, aes(x = p1, y = mle.est1$theta_AB[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = "Worst-case bounds on the lnOR") +
  scale_x_reverse(n.breaks = 10, name="p") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("A. theta_AB")

## B
data.ac = data1%>%
  filter(p1 == p2, p2 == p3, p3 == p4, theta%in%c("maxb_AC","minb_AC")) %>% 
  dplyr::select(p1,theta,value)%>%
  arrange(theta, desc(p1))
p2=ggplot(data.ac, aes(x = p1, y = mle.est1$theta_AC[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("B. theta_AC")

## C
data.bc = data1%>%
  filter(p1 == p2, p2 == p3, p3 == p4, theta%in%c("maxb_BC","minb_BC")) %>% 
  dplyr::select(p1,theta,value)%>%
  arrange(theta, desc(p1))
p3=ggplot(data.bc, aes(x = p1, y = mle.est1$theta_BC[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("C. theta_BC")

p.eg1 = grid.arrange(p1,p2,p3, ncol=3)
ggsave(filename = "eg1.eps", plot = p.eg1, device = cairo_ps, width = 12, height = 4)


##
## SUPP
##
## CHANGE ON P1
## A
data.ab = data1%>%
  filter(p2 == 1, p3==1, p4 == 1, theta%in%c("maxb_AB","minb_AB")) %>% 
  dplyr::select(p1,theta,value)%>%
  arrange(theta, desc(p1))

p11=ggplot(data.ab, aes(x = p1, y = mle.est1$theta_AB[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = "Worst-case bounds on the lnOR") +
  scale_x_reverse(n.breaks = 10, name="p1") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("A. theta_AB")
## B
data.ac = data1%>%
  filter(p2 == 1, p3==1, p4 == 1, theta%in%c("maxb_AC","minb_AC")) %>% 
  dplyr::select(p1,theta,value)%>%
  arrange(theta, desc(p1))
p21=ggplot(data.ac, aes(x = p1, y = mle.est1$theta_AC[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p1") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("B. theta_AC")

## C
data.bc = data1%>%
  filter(p2 == 1, p3==1, p4 == 1, theta%in%c("maxb_BC","minb_BC")) %>% 
  dplyr::select(p1,theta,value)%>%
  arrange(theta, desc(p1))
p31=ggplot(data.bc, aes(x = p1, y = mle.est1$theta_BC[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p1") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("C. theta_BC")
## D
data.ab = data1%>%
  filter(p1 == 1, p3==1, p4 == 1, theta%in%c("maxb_AB","minb_AB")) %>% 
  dplyr::select(p2,theta,value)%>%
  arrange(theta, desc(p2))

p12=ggplot(data.ab, aes(x = p2, y = mle.est1$theta_AB[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = "Worst-case bounds on the lnOR") +
  scale_x_reverse(n.breaks = 10, name="p2") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("D. theta_AB")
## E
data.ac = data1%>%
  filter(p1 == 1, p3==1, p4 == 1, theta%in%c("maxb_AC","minb_AC")) %>% 
  dplyr::select(p2,theta,value)%>%
  arrange(theta, desc(p2))
p22=ggplot(data.ac, aes(x = p2, y = mle.est1$theta_AC[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p2") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("E. theta_AC")
## F
data.bc = data1%>%
  filter(p1 == 1, p3==1, p4 == 1, theta%in%c("maxb_BC","minb_BC")) %>% 
  dplyr::select(p2,theta,value)%>%
  arrange(theta, desc(p2))
p32=ggplot(data.bc, aes(x = p2, y = mle.est1$theta_BC[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p2") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("F. theta_BC")
## G
data.ab = data1%>%
  filter(p1 == 1, p2==1, p4 == 1, theta%in%c("maxb_AB","minb_AB")) %>% 
  dplyr::select(p3,theta,value)%>%
  arrange(theta, desc(p3))

p13=ggplot(data.ab, aes(x = p3, y = mle.est1$theta_AB[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = "Worst-case bounds on the lnOR") +
  scale_x_reverse(n.breaks = 10, name="p3") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("G. theta_AB")
## H
data.ac = data1%>%
  filter(p1 == 1, p2==1, p4 == 1, theta%in%c("maxb_AC","minb_AC")) %>% 
  dplyr::select(p3,theta,value)%>%
  arrange(theta, desc(p3))
p23=ggplot(data.ac, aes(x = p3, y = mle.est1$theta_AC[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p3") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("H. theta_AC")
## I
data.bc = data1%>%
  filter(p1 == 1, p2==1, p4 == 1, theta%in%c("maxb_BC","minb_BC")) %>% 
  dplyr::select(p3,theta,value)%>%
  arrange(theta, desc(p3))
p33=ggplot(data.bc, aes(x = p3, y = mle.est1$theta_BC[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p3") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("I. theta_BC")
## J
data.ab = data1%>%
  filter(p1 == 1, p2==1, p3 == 1, theta%in%c("maxb_AB","minb_AB")) %>% 
  dplyr::select(p4,theta,value)%>%
  arrange(theta, desc(p4))

p14=ggplot(data.ab, aes(x = p4, y = mle.est1$theta_AB[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = "Worst-case bounds on the lnOR") +
  scale_x_reverse(n.breaks = 10, name="p4") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("J. theta_AB")
## K
data.ac = data1%>%
  filter(p1 == 1, p2==1, p3 == 1, theta%in%c("maxb_AC","minb_AC")) %>% 
  dplyr::select(p4,theta,value)%>%
  arrange(theta, desc(p4))
p24=ggplot(data.ac, aes(x = p4, y = mle.est1$theta_AC[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p4") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("K. theta_AC")
## L
data.bc = data1%>%
  filter(p1 == 1, p2==1, p3 == 1, theta%in%c("maxb_BC","minb_BC")) %>% 
  dplyr::select(p4,theta,value)%>%
  arrange(theta, desc(p4))
p34=ggplot(data.bc, aes(x = p4, y = mle.est1$theta_BC[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,2), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p4") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("L. theta_BC")

p.eg2 = grid.arrange(p11,p21,p31,p12,p22,p32,p13,p23,p33,p14,p24,p34, ncol=3)
ggsave(filename = "eg1-supp.eps", plot = p.eg2, device = cairo_ps, width = 12, height = 16)
