##
## PLOTS TO SHOW THE RESULTS OF WORST-CASE BOUNDS
##
library(ggplot2)
library(gridExtra)
library(dplyr)


## EXAMPLE 2

mle.est2 = read.csv("anadata/eg3-par.csv")
mle.est2$theta_GI = mle.est2$theta_AI-mle.est2$theta_AG

data2 = na.omit(read.csv("SAS/result-star-nma.csv"))%>%
  pivot_longer(
  cols = starts_with("m"),  # Columns to stack
  names_to = "theta",            # New column for variable names
  values_to = "value") %>% as.data.frame()

## A
data.ab = data2%>%
  filter(p6==p8, theta%in%c("maxb_AG","minb_AG")) %>% 
  dplyr::select(p6,theta,value)%>%
  arrange(theta, desc(p6))

p1=ggplot(data.ab, aes(x = p6, y = mle.est2$theta_AG[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,1.5), name = "Worst-case bounds on the lnOR") +
  scale_x_reverse(n.breaks = 10, name="p") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("A. theta_AG")

## B
data.ac = data2%>%
  filter(p6==p8, theta%in%c("maxb_AI","minb_AI")) %>% 
  dplyr::select(p6,theta,value)%>%
  arrange(theta, desc(p6))
p2=ggplot(data.ac, aes(x = p6, y = mle.est2$theta_AI[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,1.5), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("B. theta_AI")

## C
data.bc = data2%>%
  filter(p6==p8, theta%in%c("maxb_GI","minb_GI")) %>% 
  dplyr::select(p6,theta,value)%>%
  arrange(theta, desc(p6))
p3=ggplot(data.bc, aes(x = p6, y = mle.est2$theta_GI[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,1.5), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("C. theta_GI")

p.eg2 = grid.arrange(p1,p2,p3, ncol=3)
ggsave(filename = "eg3.eps", plot = p.eg2, device = cairo_ps, width = 12, height = 4)


##
## SUPP
##
## CHANGE ON p6
## A
data.ab = data2%>%
  filter(p8 == 1, theta%in%c("maxb_AG","minb_AG")) %>% 
  dplyr::select(p6,theta,value)%>%
  arrange(theta, desc(p6))

p11=ggplot(data.ab, aes(x = p6, y = mle.est2$theta_AG[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,1.5), name = "Worst-case bounds on the lnOR") +
  scale_x_reverse(n.breaks = 10, name="p6") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("A. theta_AG")
## B
data.ac = data2%>%
  filter(p8==1, theta%in%c("maxb_AI","minb_AI")) %>% 
  dplyr::select(p6,theta,value)%>%
  arrange(theta, desc(p6))
p21=ggplot(data.ac, aes(x = p6, y = mle.est2$theta_AI[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,1.5), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p6") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("B. theta_AI")

## C
data.bc = data2%>%
  filter(p8==1, theta%in%c("maxb_GI","minb_GI")) %>% 
  dplyr::select(p6,theta,value)%>%
  arrange(theta, desc(p6))
p31=ggplot(data.bc, aes(x = p6, y = mle.est2$theta_GI[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,1.5), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p6") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("C. theta_GI")
## D
data.ab = data2%>%
  filter(p6 == 1, theta%in%c("maxb_AG","minb_AG")) %>% 
  dplyr::select(p8,theta,value)%>%
  arrange(theta, desc(p8))

p12=ggplot(data.ab, aes(x = p8, y = mle.est2$theta_AG[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,1.5), name = "Worst-case bounds on the lnOR") +
  scale_x_reverse(n.breaks = 10, name="p8") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("D. theta_AG")
## E
data.ac = data2%>%
  filter(p6 == 1, theta%in%c("maxb_AI","minb_AI")) %>% 
  dplyr::select(p8,theta,value)%>%
  arrange(theta, desc(p8))
p22=ggplot(data.ac, aes(x = p8, y = mle.est2$theta_AI[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,1.5), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p8") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("E. theta_AI")
## F
data.bc = data2%>%
  filter(p6 == 1, , theta%in%c("maxb_GI","minb_GI")) %>% 
  dplyr::select(p8,theta,value)%>%
  arrange(theta, desc(p8))
p32=ggplot(data.bc, aes(x = p8, y = mle.est2$theta_GI[1]+value, group = theta)) +
  geom_point(size=2) + geom_line(size=1) +
  scale_y_continuous(limits = c(-1.5,1.5), name = " ") +
  scale_x_reverse(n.breaks = 10, name="p8") + 
  theme(panel.background = element_rect(fill = "white", colour = "grey50"),
        panel.grid.major = element_line(colour = "grey87"),
        legend.key = element_rect (fill = "white"),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank())+
  ggtitle("F. theta_GI")



p.eg3 = grid.arrange(p11,p21,p31,p12,p22,p32,ncol=3)
ggsave(filename = "eg3-supp.eps", plot = p.eg3, device = cairo_ps, width = 12, height = 8)
