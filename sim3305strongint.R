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
  
b1 = 0.06 
b2 = 0.06
b3 = 0.14
y = b1*x[,1] + b2*x[,100] + b3*x[,1]*x[,100] + e 
  
data<-cbind(y,x) 
colnames(data)<-c("y","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31","v32","v33","v34","v35","v36","v37","v38","v39","v40","v41","v42","v43","v44","v45","v46","v47","v48","v49","v50","v51","v52","v53","v54","v55","v56","v57","v58","v59","v60","v61","v62","v63","v64","v65","v66","v67","v68","v69","v70","v71","v72","v73","v74","v75","v76","v77","v78","v79","v80","v81","v82","v83","v84","v85","v86","v87","v88","v89","v90","v91","v92","v93","v94","v95","v96","v97","v98","v99","v100")  
write.table(data,paste("strongint3305.txt.",i,sep=""),row.names=F, col.names=T, quote=F, append=F) 
  
a1<-summary(glm(y[1:1000]~x[1:1000,1]+x[1:1000,100]+x[1:1000,1]:x[1:1000,100]))
lrt1<-glm(y[1:1000]~x[1:1000,1]+x[1:1000,100]+x[1:1000,1]:x[1:1000,100])
lrt0<-glm(y[1:1000]~x[1:1000,1]+x[1:1000,100])
varsum<-sqrt(vcov(a1)[2,2]+vcov(a1)[3,3]+vcov(a1)[4,4]+(2*vcov(a1)[2,3])+(2*vcov(a1)[2,4])+(2*vcov(a1)[3,4])) 
sumcoef<-a1$coef[2,1]+a1$coef[3,1]+a1$coef[4,1]
lrttest<-anova(lrt0,lrt1,test="LRT")
lower<-sumcoef-(1.96*varsum)
upper<-sumcoef+(1.96*varsum)

infx1<-c(sumcoef, lower,upper,a1$coef[2,4],a1$coef[3,4],a1$coef[4,4], lrttest$P[2]) 

#computing the bias: 
bias1<-1.3-sumcoef  
finalbias1<-rbind(finalbias1,bias1)

cover1<-as.numeric(lower<(b1+b2+b3) & upper>(b1+b2+b3))
finalcover1<-rbind(finalcover1,cover1)

i1<-rbind(i1,infx1) 
  
} 

table<-cbind(i1,finalbias1,finalcover1)  
colnames(table)<-c("sumcoef","lower","upper","me1p","me2p","intp","lrtp","bias","cover")

write.table(table,"strong3305intdesc.txt",row.names=F,col.names=T,append=F,quote=F)
 
q()
 
