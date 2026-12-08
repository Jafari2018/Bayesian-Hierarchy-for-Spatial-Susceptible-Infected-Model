####### Spatial model- Continuous time ILM- SI model for n=9,16,49 and 81
library("coda")
installed.packages("EpiILM")
installed.packages("EpiILMCT")

library("EpiILM")
library("EpiILMCT")
library("ggplot2")
library("rmarkdown")
library("ggsn")
library("gridExtra")
set.seed(66)
#### Undirected binary contact network model
# the XY coordinates of individuals (location)
num<-c(9)
k<-1
al.start=0.15
al.end=0.2
al.step=0.05
bet.start=0.5
bet.end=2.5
bet.step=0.5
epidemics<-50
iterations<-100000
mean.num.ilmc<-matrix(rep(0,(length(num)*epidemics)*11*20), nrow =(length(num)*epidemics*20),ncol = 11)
#pdf("myfileC.pdf")
setwd("~/Desktop/Test")
for(al in seq(al.start, al.end, by = al.step) )
{
  for(bet in seq(bet.start, bet.end, by = bet.step))
  {
    for(j in 1:length(num))
    {
      for(i in 1:epidemics)
      {
        
        x<-c(rep(1:num[j],each=num[j]))
        y<-c(rep(1:num[j],num[j]))
        loc <- matrix(cbind(x, y), ncol = 2, nrow = num[j]^2)
        
        #### We use a generalized version of the power-law contact network model with parameter values as
        # alpha=0.1, beta=1
        #### function (contactnet) is included to generate undirected binary contact networks
        # Red dots represent nodes with diferent sizes that are corresponding to their degree (number of edges connected)
        net1 <- contactnet(type = "powerlaw", location = loc, beta = bet, alpha = al, plot = FALSE)
        
        #### function datagen generates epidemics from the continuous-time ILMs
        # Euclidean distance matrix
        dis<-as.matrix(dist(loc,method = "euclidean"))
        
        epi1<-datagen(type="SIR", kerneltype = "distance", kernelmatrix = dis ,
                      distancekernel = "powerlaw",suspar = al, kernel.par = bet,
                      delta = c(10000,1),tmax = 150)
        
        #epiplot(type="SIR", kerneltype = "distance",epidat = epi1,location = loc, plottype = "propagation")
        
        t_end<-max(epi1[,4])
        #cat("maximum time is: ",t_end,"\n")
        epi.ilmc.mcmc<- epictmcmc(epidat = epi1, type = "SIR",
                                  kerneltype = "distance", kernelmatrix = dis,
                                  distancekernel = "powerlaw", datatype = "known epidemic",
                                  nsim = iterations, sus.par = c(0.02, "gamma", 1, 0.01, 0.01)
                                  ,kernel.par = c(2, "gamma", 1, 0.01, 0.1), delta = c(10000,1)
                                  ,seedval = 524837)
        
        
        #plot(epi.ilmc.mcmc, epidat = epi1, start = iterations*0.2, thin = 10,density = FALSE)
        
        #    cat("mean for alpha for n=",num[j]," and epidemics ",i,"is",mean(epi.ilmc.mcmc$parameter.samples[,1]),"\n")
        #    cat("mean for beta for n=",num[j]," and epidemics ",i," :",mean(epi.ilmc.mcmc$parameter.samples[,2]),"\n")
        mean.num.ilmc[k,]<-c(num[j],mean(epi.ilmc.mcmc$parameter.samples[,1]),var(epi.ilmc.mcmc$parameter.samples[,1]),
                             t_end,al,al-mean(epi.ilmc.mcmc$parameter.samples[,1]),
                             mean(epi.ilmc.mcmc$parameter.samples[,2]),var(epi.ilmc.mcmc$parameter.samples[,2]),
                             bet,bet-mean(epi.ilmc.mcmc$parameter.samples[,1]),t_end)
        write.table(mean.num.ilmc, file = "Spatial-9-015-02-CT.csv", append = F,col.names=TRUE,row.names = FALSE,sep=",")
        k<-k+1
        
      }
    }
  }
}