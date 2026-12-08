# STAT 631- Project report
# Bayesian Hierarchy for Spatial Susceptible-Infected Model

rm(list=ls()) 
library (mvtnorm)
library(tmvtnorm)
library(truncnorm)
library(MASS)
library(scatterplot3d)
library(fitdistrplus)


#calculating likelihood for Randomwalk MH and Importance sampler
L<-function(alpha1,thetaalpha)
{
testprob<-c(rep(0,100)) 
  it<-1
  st<-1
  for (j in 1:100)
  {
    testprob[j]<-(1-exp(-alpha1*(d[j]^-2)))
    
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
  post.joint<-f.joint*dtruncnorm(alpha1,0,Inf,thetaalpha,1)*exp(thetaalpha)
  
  post.joint
}



############# Random-walk MH 
random.walk<-function()
{
  n<-1000
  theta1<-c(rep(0,n))
  theta1[1]<-1
  alpha<-array(0, c(n,100))
  posterior.joint<-array(0,c(n,100))
  iteration<-c(seq(1,n,1))
  sigma.alpha<-1
  a<-array(0,c(100))
  alpha.array=array(0, c(n,100))
  alpha.array[1,]=rtruncnorm(100,0,Inf,theta1[1],sigma.alpha)
  alpha[1,]=alpha.array[1,]

for(k in 1:100)
{
  posterior.joint[1,k]<-L(alpha[1,k],theta1[1])
  
}
newtheta<-rexp(1)


      for(i in 2:n)
      {
        theta1[i]<-newtheta
        
        
          alpha.array[i,]=rtruncnorm(100,0,Inf,theta1[i],sigma.alpha)
        
        for(k in 1:100)
        {
          posterior.joint[i,k]<-L(alpha.array[i,k],theta1[i])
          a[k]<-min(1,(posterior.joint[i,k])/(L(alpha[i-1,k],theta1[i-1])))
          u=runif(1)
          if (u<a[k]){
            alpha[i,k]=alpha.array[i,k]
            newtheta<-rexp(1)
                     }	
          else {
            alpha[i,k]=alpha[i-1,k]
            newtheta<-theta1[i-1]
               }
          posterior.joint[i,k]<-L(alpha[i,k],theta1[i])
        }
      
      }
  
for(k in 1:100)
{
  
  hist(alpha[,k],xlab = "(alpha)",ylab = "Frequency", main = "Histogram of alpha (random walk)",col = "pink")
  plot(iteration,alpha[,k], xlab = "iteration", ylab ="(alpha)",type = "l", main=" trace plot of alpha (random walk)")
  plot(iteration,posterior.joint[,k], xlab = "iteration", ylab ="(joint posterior)",type = "l", main=" trace plot of joint posterior (random walk)")
  
}
hist(theta1,xlab = "(theta)",ylab = "Frequency", main = "Histogram of theta (random walk)",col = "pink")
plot(iteration,theta1, xlab = "iteration", ylab ="(theta)",type = "l", main=" trace plot of theta (random walk)")
meanalpha<-array(0,c(100))
meantheta<-array(0,c(100))
for(k in 1:100)
{
  
  cat("means of alpha",k,":",meanalpha[k]<-mean(alpha[,k]),"\n")

  
}
cat("means of theta",meantheta<-mean(theta1) ,"\n")

 
}


############# Independence sampler
independence.sampler<-function()
{
    n<-1000
    theta1<-c(rep(0,n))
    theta1[1]<-1
    alpha<-array(0, c(n,100))
    posterior.joint<-array(0,c(n,100))
    iteration<-c(seq(1,n,1))
    sigma.alpha<-1
    a<-array(0,c(100))
    alpha.array=array(0, c(n,100))
    
    alpha.array[1,]=rtruncnorm(100,0,Inf,theta1[1],sigma.alpha)
    alpha[1,]=alpha.array[1,]
    
    for(k in 1:100)
    {
      posterior.joint[1,k]<-L(alpha[1,k],theta1[1])
      
    }

    
    
    for(i in 2:n)
    {
      theta1[i]<-rexp(1)
      
      alpha.array[i,]=rtruncnorm(100,0,Inf,theta1[i],sigma.alpha)
      
      for(k in 1:100)
      {
        posterior.joint[i,k]<-L(alpha.array[i,k],theta1[i])
        a[k]<-min(1,(posterior.joint[i,k]*dgamma(alpha[i-1,k],5,1))/(L(alpha[i-1,k],theta1[i-1])*dgamma(alpha.array[i,k],5,1)))
        u=runif(1)
        if (u<a[k]){
          alpha[i,k]=alpha.array[i,k]
        }	
        else {
          alpha[i,k]=alpha[i-1,k]
        }
        posterior.joint[i,k]<-L(alpha[i,k],theta1[i])
      }
      
    }
    
    for(k in 1:100)
    {
      
      hist(alpha[,k],xlab = "(alpha)",ylab = "Frequency", main = "Histogram of alpha (independence sampler)",col = "blue")
      plot(iteration,alpha[,k], xlab = "iteration", ylab ="(alpha)",type = "l", main=" trace plot of alpha (independence sampler)")
      plot(iteration,posterior.joint[,k], xlab = "iteration", ylab ="(joint posterior)",type = "l", main=" trace plot of joint posterior (independence sampler)")
      
    }
    hist(theta1,xlab = "(theta)",ylab = "Frequency", main = "Histogram of theta (independence sampler)",col = "blue")
    plot(iteration,theta1, xlab = "iteration", ylab ="(theta)",type = "l", main=" trace plot of theta (independence sampler)")
    meanalpha<-array(0,c(100))
    meantheta<-array(0,c(100))
    for(k in 1:100)
    {
      
      cat("means of alpha",k,":",meanalpha[k]<-mean(alpha[,k]),"\n")
    }
    
    cat("means of theta",meantheta<-mean(theta1) ,"\n")
    
  }




# main prrogram 
setwd("~/Desktop/Statistics/Computational Statistics/Project")
ab<-read.table("epidemic.txt",sep=" ",header=TRUE)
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

random.walk()
independence.sampler()
  
  
  
  
  
  
  
  
  