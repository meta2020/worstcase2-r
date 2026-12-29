data1 = read.csv("eg3.csv")
summary(data1[,c("TE","seTE")])
sd(data1$seTE)
hist(data1$seTE)
