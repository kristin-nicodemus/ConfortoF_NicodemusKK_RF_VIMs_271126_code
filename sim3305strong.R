library(mvtnorm) 
  
 #generate variables with correct correlation structure 

sigma<-matrix(rep(0.05,1089),nrow=33)
sigma[row(sigma)==col(sigma)]<-1
#means are all 0 
  
mean<-rep(0,33) 
  
i1<-NULL 

finalbias1<-NULL
finalcover1<-NULL  
for(i in 1:500){ 
x1<-rmvnorm(n=2000,mean=mean,sigma=sigma) 
n<-2000
v<-67
dist<-rnorm(n*v)
x2<-matrix(data=dist,nrow=n,ncol=v)
x<-cbind(x1,x2)
  
#generate error and set coefficients 
e = rnorm(2000,0,1) 
  
b1 = 1.25 
y = b1*x[,1] + e 
  
data<-cbind(y,x) 
  
write.table(data,paste("strong3305.txt.",i,sep=""),row.names=F, col.names=T, quote=F, append=F) 
  
a1<-summary(glm(y~x[,1])) 
infx1<-c(a1$coef[2], a1$coef[2]-(1.96*a1$coef[4]),a1$coef[2]+(1.96*a1$coef[4]), a1$coef[8]) 
#computing the bias: 
bias1<-1.25-a1$coef[2]  
finalbias1<-rbind(finalbias1,bias1)

cover1<-as.numeric(infx1[2]<b1 & infx1[3]>b1)
finalcover1<-rbind(finalcover1,cover1)

i1<-rbind(i1,infx1)

}

table<-cbind(i1,finalbias1,finalcover1)

write.table(table,"strong3305desc.txt",row.names=F,col.names=F,append=F,quote=F)

 
q()
 
