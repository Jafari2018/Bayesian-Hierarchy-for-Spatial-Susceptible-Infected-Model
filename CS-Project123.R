rm(list=ls()) 
library (mvtnorm)
library(tmvtnorm)
library(truncnorm)
library(MASS)
library(scatterplot3d)
library(fitdistrplus)


#calculating likelihood for Randomwalk MH and Importance sampler
L<-function(alpha1,beta1,thetaalpha,thetabeta)
{
testprob<-c(rep(0,100)) 
  it<-1
  st<-1
  for (j in 1:100)
  {
    testprob[j]<-(1-exp(-alpha1*(d[j]^-beta1)))
    
    if(infect[j]==0)
    {
      st<-((1-testprob[j])*st)
    }
    else
    {
      it<-(testprob[j]*it)
    }
  }
  f.joint<-st*it
  post.joint<-f.joint*dtruncnorm(alpha1,0,Inf,thetaalpha,1)*dtruncnorm(beta1,0,Inf,thetabeta,1)
  
  post.joint
}



############# Random-walk MH 
random.walk<-function()
{
  n<-1000
  theta1<-c(rep(0,n))
  theta2<-c(rep(0,n))
  theta1[1]<-1
  theta2[1]<-1
  alpha<-array(0, c(n,100))
  beta<-array(0, c(n,100))
  posterior.joint<-array(0,c(n,100))
  iteration<-c(seq(1,n,1))
  sigma.alpha<-1
  sigma.beta<-1
  a<-array(0,c(100))
  alphabeta.array=array(0, c(n,100,2))
  alphabeta.array[1,,]=rtmvnorm(100,mean=c(theta1[1],theta2[1]),sigma=diag(c(sigma.alpha,sigma.beta)),
                               lower = c(0,0),
                               upper = c(Inf,Inf))
  

  alpha[1,]=alphabeta.array[1,,1]

  beta[1,]=alphabeta.array[1,,2]
for(k in 1:100)
{
  posterior.joint[1,k]<-L(alpha[1,k],beta[1,k],theta1[1],theta2[1])
}



      for(i in 2:n)
      {
        theta1[i]<-rexp(1)
        theta2[i]<-rexp(1)
        
        alphabeta.array[i,,]=rtmvnorm(100,mean=c(theta1[i],theta2[i]),sigma=diag(c(sigma.alpha,sigma.beta)),
                                   lower = c(0,0),
                                   upper = c(Inf,Inf))
        
        for(k in 1:100)
        {
          posterior.joint[i,k]<-L(alphabeta.array[i,k,1],alphabeta.array[i,k,2],theta1[i],theta2[i])
          a[k]<-min(1,posterior.joint[i,k]/L(alpha[i-1,k],beta[i-1,k],theta1[i-1],theta2[i-1]))
          u=runif(1)
          if (u<a[k]){
            alpha[i,k]=alphabeta.array[i,k,1]
            beta[i,k]=alphabeta.array[i,k,2]
                     }	
          else {
            alpha[i,k]=alpha[i-1,k]
            beta[i,k]=beta[i-1,k]
               }
          posterior.joint[i,k]<-L(alpha[i,k],beta[i,k],theta1[i],theta2[i])
        }
      
      }
  
 meanalpha<-array(0,c(100))
 meanbeta<-array(0,c(100))
  for(k in 1:100)
  {
  #plot(alpha[,k],beta[,k], xlab = "(alpha)", ylab ="(beta)",type = "p", main="plot of (alpha) vs (beta)")      
  #hist(alpha[,k],xlab = "(alpha)",ylab = "Frequency", main = "Histogram of (alpha)",col = "pink")
  #fit.gamma <- fitdist(alpha[,k], distr = "gamma", method = "mle")
  #fit.gamma$estimate
  #hist(beta[,k],xlab = "(beta)",ylab = "Frequency", main = "Histogram of (beta)",col = "orange")
  #plot(iteration,alpha[,k], xlab = "iteration", ylab ="(alpha)",type = "l", main=" trace plot of (alpha)")
  #plot(iteration,beta[,k], xlab = "iteration", ylab ="(beta)",type = "l", main=" trace plot of (beta)")
  #plot(iteration,posterior.joint[,k], xlab = "iteration", ylab ="(joint posterior)",type = "l", main=" trace plot of (joint posterior)")
  #meanalpha[k]<-mean(alpha[,k])
  #meanbeta[k]<-mean(beta[,k])
  
  
  }
  
  plot(meanalpha,meanbeta, xlab = "mean(alpha)", ylab ="mean(beta)",type = "p", main="plot of mean(alpha) vs mean(beta)")  
  plot(meanalpha,meanposterior, xlab = "mean(alpha)", ylab ="mean(posterior)",type = "p", main="plot of mean(posterior) vs mean(alpha)")
  plot(meanalphabeta[,2],meanposterior, xlab = "mean(beta)", ylab ="mean(posterior)",type = "p", main="plot of mean(posterior) vs mean(beta)")
  plot(itteration,meanalphabeta[,1], xlab = "iteration", ylab ="mean(alpha)",type = "l", main=" trace plot of mean(alpha)")
  hist(meanalphabeta[,1],xlab = "mean(alpha)",ylab = "Frequency", main = "Histogram of mean(alpha)",col = "pink")
  plot(itteration,meanalphabeta[,2], xlab = "iteration", ylab ="mean(beta)",type = "l", main=" trace plot of mean(beta)")
  hist(meanalphabeta[,2],xlab = "mean(beta)",ylab = "Frequency", main = "Histogram of mean(beta)",col = "pink")
  plot(itteration,meanposterior, xlab = "iteration", ylab ="mean(posterior)",type = "l", main=" trace plot of mean(posterior)")
  
  meanalphabeta
}



############# Independence sampler
independence.sampler<-function()
{
  n<-1000
  theta1<-c(rep(0,n))
  theta2<-c(rep(0,n))
  alpha<-array(0, c(100))
  beta<-array(0, c(100))
  posterior.joint<-c(rep(0,n))
  alpha[1]=3
  beta[1]=2
  itteration<-c(seq(1,n,1))
  sigma.alpha<-1
  sigma.beta<-1
  theta1[1]<-1
  theta2[1]<-1
  posterior.joint[1]<-L(alpha[1],beta[1],theta1[1],theta2[1])
  alphabeta.array=array(0, c(100,2))
  alphabeta.array[1,1]=alpha[1]
  alphabeta.array[1,2]=beta[1]
  meanalphabeta=array(0, c(n,2))
  meanposterior=c(rep(0,n))
  for(i in 2:n)
    
  {
    theta1[i]<-rexp(1)
    theta2[i]<-rexp(1)
    for(t in 2:100)
    {
      alphabeta.array[t,]=rtmvnorm(1,mean=c(theta1[i],theta2[i]),sigma=diag(c(sigma.alpha,sigma.beta)),
                                   lower = c(0,0),
                                   upper = c(Inf,Inf))
      #cat(theta1[i],theta2[i],alphabeta.array[t,1],alphabeta.array[t,2],alpha[t-1],beta[t-1],"\n")
      #cat(L(alphabeta.array[t,1],alphabeta.array[t,2],theta1[i],theta2[i]),
      #L(alpha[t-1],beta[t-1],theta1[i-1],theta2[i-1]), posterior.joint[t],"\n")   
      a=min(1,((L(alphabeta.array[t,1],alphabeta.array[t,2],theta1[i],theta2[i])*dexp(alpha[t-1])*dexp(beta[t-1]))/
                 (L(alpha[t-1],beta[t-1],theta1[i-1],theta2[i-1])*dexp(alphabeta.array[t,1])*dexp(alphabeta.array[t,2]))))
      u=runif(1)
      if (u<a){
        alpha[t]=alphabeta.array[t-1,1]
        beta[t]=alphabeta.array[t-1,2]
      }	
      else {
        alpha[t]=alpha[t-1]
        beta[t]=beta[t-1]
      }
      posterior.joint[t]<-L(alpha[t],beta[t],theta1[i],theta2[i])
    }
    meanalphabeta[i,1]<-mean(alphabeta.array[,1])
    meanalphabeta[i,2]<-mean(alphabeta.array[,2])
    meanposterior[i]<-mean(posterior.joint)
    #plot(itteration,alphabeta.array[,1], xlab = "itteration", ylab ="alpha",type = "l", main=" trace plot of alpha")
    #plot(itteration,alphabeta.array[,2], xlab = "itteration", ylab ="beta",type = "l", main=" trace plot of beta")
    #plot(itteration,posterior.joint, xlab = "itteration", ylab ="posterior",type = "l", main=" trace plot of posterior")
    #plot(alphabeta.array[,1],posterior.joint, xlab = "alpha", ylab ="posterior",type = "p", main="plot of posterior vs alpha")
    #plot(alphabeta.array[,2],posterior.joint, xlab = "beta", ylab ="posterior",type = "p", main="plot of posterior vs beta")
    #plot(alphabeta.array[,1],alphabeta.array[,2], xlab = "alpha", ylab ="beta",type = "p", main="plot of alpha vs beta")
    
  }
  
  plot(meanalphabeta[,1],meanalphabeta[,2], xlab = "mean(alpha)", ylab ="mean(beta)",type = "p", main="plot of mean(alpha) vs mean(beta)")  
  plot(meanalphabeta[,1],meanposterior, xlab = "mean(alpha)", ylab ="mean(posterior)",type = "p", main="plot of mean(posterior) vs mean(alpha)")
  plot(meanalphabeta[,2],meanposterior, xlab = "mean(beta)", ylab ="mean(posterior)",type = "p", main="plot of mean(posterior) vs mean(beta)")
  plot(itteration,meanalphabeta[,1], xlab = "iteration", ylab ="mean(alpha)",type = "l", main=" trace plot of mean(alpha)")
  hist(meanalphabeta[,1],xlab = "mean(alpha)",ylab = "Frequency", main = "Histogram of mean(alpha)",col = "orange")
  plot(itteration,meanalphabeta[,2], xlab = "iteration", ylab ="mean(beta)",type = "l", main=" trace plot of mean(beta)")
  hist(meanalphabeta[,2],xlab = "mean(beta)",ylab = "Frequency", main = "Histogram of mean(beta)",col = "orange")
  plot(itteration,meanposterior, xlab = "iteration", ylab ="mean(posterior)",type = "l", main=" trace plot of mean(posterior)")
  
  meanalphabeta
}


#Gelman-Rubin method function for cheking the convergence
gelman.diag <- function (psia)
{
  
  psia <- as.matrix(psia)
  numcol <- ncol(psia)
  #print(numcol)
  numrow <- nrow(psia)
  itteration<-c(seq(1,numrow,1))
  #print(numrow)
  R<-c(rep(0,numrow))
  for (kk in 1:numrow){
    B<-0
    W<-0
    avgpsi<-c(rep(0,numcol))
    si2<-c(rep(0,numcol))
    avgps<-0
    varpsi<-0
    for(i in 1:numcol){
      
      avgpsi[i]<-1/kk*sum(psia[1:kk,i])
      avgps<-1/(kk*numcol)*sum(psia[1:kk,])
      B<-B+(kk/(numcol-1))*(avgpsi[i]-avgps)^2
      for (j in 1:kk){
        si2[i]<-si2[i]+(1/kk)*(psia[j,i]-avgpsi[i])^2
      }
      W<-W+(1/numcol)*si2[i]
    }
    varpsi=((kk-1)/kk)*W+(1/kk)*B
    R[kk]=varpsi/W
  }   
  print(R)
  plot(itteration,R,xlab = "iteration", ylab ="R",type = "l", main="plot of R vs iteration number")
  
}








########## calcuating distances from data in epidemic.txt file
setwd("~/Desktop/Statistics/Computational Statistics/Project")
ab<-read.table("epidemic.txt",sep=" ",header=TRUE)
print(ab)
IDr<-ab[,2]
x<-ab[,3]
y<-ab[,4]
infect<-ab[,5]
d<-c(rep(0,100))
X<-c(rep(0,100))
Y<-c(rep(0,100))
for(i in 1:100)
{
  if(infect[i]==1)
  {
    x1<-x[i]
    y1<-y[i]
  }
}

for(i in 1:100)
{
  X[i]<-abs(x[i]-x1)
  Y[i]<-abs(y[i]-y1)
  d[i]<-sqrt((X[i]^2)+(Y[i]^2))
}

ab["d"] <- d

for(i in 1:100)
{
  if(infect[i]==1)
  {
    x1<-x[i]
    y1<-y[i]
  }
}

for(i in 1:100)
{
  X[i]<-abs(x[i]-x1)
  Y[i]<-abs(y[i]-y1)
  d[i]<-sqrt((X[i]^2)+(Y[i]^2))
}

ab["d"] <- d
options(max.print=100000000)
random.walk.alphabata1<-random.walk()
random.walk.alphabata2<-random.walk()
random.walk.alpha1<-random.walk.alphabata1[,1]
random.walk.alpha2<-random.walk.alphabata2[,1]
random.walk.beta1<-random.walk.alphabata1[,2]
random.walk.beta2<-random.walk.alphabata2[,2]
rw.alpha<-cbind(random.walk.alpha1,random.walk.alpha2)
rw.beta<-cbind(random.walk.beta1,random.walk.beta2)
independence.sampler.alphabeta1<-independence.sampler()
independence.sampler.alphabeta2<-independence.sampler()
independence.sampler.alpha1<-independence.sampler.alphabeta1[,1]
independence.sampler.alpha2<-independence.sampler.alphabeta2[,1]
independence.sampler.beta1<-independence.sampler.alphabeta1[,2]
independence.sampler.beta2<-independence.sampler.alphabeta2[,2]
in.alpha<-cbind(independence.sampler.alpha1,independence.sampler.alpha2)
in.beta<-cbind(independence.sampler.beta1,independence.sampler.beta2)
gelman.diag(rw.alpha)
gelman.diag(rw.beta)
gelman.diag(in.alpha)
gelman.diag(in.beta)