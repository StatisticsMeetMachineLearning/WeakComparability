


# SPDX-License-Identifier: Apache-2.0
# Copyright (c) 2017 Peng Liu
# Code for: Liu P., Huang Y., Chan K.C.G., Chen Y.Q. (2023). Semiparametric Trend Analysis for Stratified
# Recurrent Gap Times Under Weak Comparability Constraint. Statistics in Biosciences 15(2): 455-474.
# https://doi.org/10.1007/s12561-023-09376-8



##We want to generate data follows $logT_{ij}=\alpha_i+Z_{ij}\beta+e_{ij}$.

###INPUT:###
#rep: Repeat times to obtain estimate. (Line 27, default value: 500)
#BOOT: Bootstrap times. (Line 28, default value: 200)
#clusters (Line 58)
#subjects.assume (Line 59)
#Ci: Censoring time. (Line 62)

#Usage: Rscript R/main.R [rep] [BOOT] [seed]   (defaults 10 10 2026; the paper uses 500 200)

rm(list=ls()) #clear all the variables

#Command-line arguments: number of simulated data sets, number of bootstrap resamples, random seed
cmd.args<-commandArgs(trailingOnly=TRUE)
rep<-if (length(cmd.args)>=1) as.integer(cmd.args[1]) else 10
BOOT<-if (length(cmd.args)>=2) as.integer(cmd.args[2]) else 10
seed<-if (length(cmd.args)>=3) as.integer(cmd.args[3]) else 2026
set.seed(seed)
#Folder that holds this file, so that the other R files can be found from any working directory
file.arg<-sub("^--file=","",grep("^--file=",commandArgs(trailingOnly=FALSE),value=TRUE))
code.dir<-if (length(file.arg)>0) dirname(normalizePath(file.arg[1])) else "R"

beta0<-as.matrix(0)


###For estimate
hatbeta.2000.matrix<-as.matrix(0)
hatbeta.M.matrix<-as.matrix(0)
###For estimate

###For SD vector
Stand.Deviation.hatbeta.2000.vec<-as.matrix(0)
Stand.Deviation.hatbeta.M.vec<-as.matrix(0)
###For SD vector

###For confidence interval
Indicator.hatbeta.2000<-as.matrix(0)
Indicator.hatbeta.M<-as.matrix(0)
###For confidence interval



ptm <- proc.time()#Counting time elapse
for (repii in 1:rep){
  ####################             ####################
  ####################GENERATE DATA####################
  ####################             ####################
  TOTALIndex.Zij.epsilonij.Tij.Ci<-matrix(0,1,6)#[i,j,Z_ij,epsilon_ij,T_ij,Ci]
  ComparableIndex.Zij.epsilonij.Tij.Ci<-matrix(0,1,7)#[i,j,Z_ij,epsilon_ij,T_ij,Ci,subjecti]
  
  clusters<-30#The total number of assumed clusters, we will delete some of them through Ci below
  subjects.assume<-10#The total number of subjects
  
  for (i in 1:clusters){
    Ci<-9#Censoring time
    Censori.modular.assume<-as.matrix(Ci*matrix(1,subjects.assume,1))#subjects.assume*1
    alphai.assume<-matrix(1,subjects.assume,1)#subjects.assume*1
    Zij.modular.assume<-as.matrix((1:1:subjects.assume))#for a given i, Z_ij=j  #subjects.assume*1
    epsilonij.modular.assume<-as.matrix(rnorm(subjects.assume, mean = 0, sd = 1/4))#normal dist. with mean=0 and sd=1/4 #subjects.assume*1
    #Censori.modular<-as.matrix(rexp(1, 1/15 )*matrix(1,subjects.assume,1)) #exponential dist. from 0 to 5
    Tij.modular.assume<-exp(alphai.assume+Zij.modular.assume%*%beta0+epsilonij.modular.assume) #subjects.assume*1
    TOTAL.Zij.epsilonij.Tij.Ci.temp<-cbind(Zij.modular.assume,epsilonij.modular.assume,Tij.modular.assume,Censori.modular.assume)#[Zij,epsilonij,Tij,Ci]
    subjecti=1
    while(sum(Tij.modular.assume[1:subjecti,])<Ci){
      subjecti=subjecti+1
    }
    TOTAL.Zij.epsilonij.Tij.Ci.modular<-as.matrix(TOTAL.Zij.epsilonij.Tij.Ci.temp[1:subjecti,])###THIS STEP determines final cluster size in ith subject
    Comparable.Zij.epsilonij.Tij.Ci.modular<-cbind(TOTAL.Zij.epsilonij.Tij.Ci.modular,matrix(subjecti,subjecti,1))###THIS STEP add 'subjecti', because we want to substract those clusters that are smaller than 2
    Index.modular<-cbind(matrix(i,subjecti,1),as.matrix(1:1:subjecti))#Only index, 1st col.=i, 2nd col.=j
    TOTALIndex.Zij.epsilonij.Tij.Ci.modular<-cbind(Index.modular,TOTAL.Zij.epsilonij.Tij.Ci.modular)#[i,j,Zij,epsilonij,Ci]
    ComparableIndex.Zij.epsilonij.Tij.Ci.modular<-cbind(Index.modular,Comparable.Zij.epsilonij.Tij.Ci.modular)
    TOTALIndex.Zij.epsilonij.Tij.Ci<-rbind(TOTALIndex.Zij.epsilonij.Tij.Ci,TOTALIndex.Zij.epsilonij.Tij.Ci.modular)##contain 6 columns//[i,j,Zij,epsilonij,Tij,Ci]  #THIS STEP merges each cluster's observation into a whole sample, but the first column is not desired
    ComparableIndex.Zij.epsilonij.Tij.Ci<-rbind(ComparableIndex.Zij.epsilonij.Tij.Ci,ComparableIndex.Zij.epsilonij.Tij.Ci.modular)
  }
  TOTALobserveddata.matrix<-TOTALIndex.Zij.epsilonij.Tij.Ci[-1,]#Delete first line,observed data
  Comparable.matrix<-ComparableIndex.Zij.epsilonij.Tij.Ci[-1,]
  Comparable.useful.matrix.temp<-Comparable.matrix[Comparable.matrix[,7]>=3,]
  Comparable.useful.matrix<-Comparable.useful.matrix.temp[,-7]
  ####################             ####################
  ####################GENERATE DATA####################
  ####################             ####################
  clusters.Comparable<-length(unique(Comparable.useful.matrix[,1]))#cluster size,comparable clusters
  objsum.matrix<-matrix(0,clusters.Comparable,1)
  
  
  source(file.path(code.dir,"2000zeroinitial.R"))#Chen & Wang (2000) as initial estimator
  source(file.path(code.dir,"ImproveMiterative.R"))#Improved method, iterative estimator
  source(file.path(code.dir,"2000Miterative.R"))#Chen & Wang (2000)'s object function, iterative estimator

  
  
  aa.search<-1
  #2000's method, solve 0 equation
  hatbeta.2000.root.vec<-uniroot(object.function.2000.solve.zero , interval = c(beta0-aa.search,beta0+aa.search), tol = 0.0001, observeddata=Comparable.useful.matrix)
  hatbeta.2000.root<-as.numeric(hatbeta.2000.root.vec$root)
  #2000's method, solve 0 equation
  #This one is the original 2000's method, we need this as initial value.
  
  
  hatbeta.old.M<-hatbeta.2000.root
  max.iter=20
  iter=1
  abs.hatbeta.M=1
  while((abs.hatbeta.M>0.001) && (iter<=max.iter)){
    hatbeta.M.vec<-optimize(object.function, c(beta0-aa.search,beta0+aa.search), maximum = FALSE, tol = 0.0001, observeddata=Comparable.useful.matrix, beta.obj.initial=hatbeta.old.M)
    hatbeta.new.M<-as.numeric(hatbeta.M.vec$minimum)
    hatbeta.old.M<-hatbeta.new.M
    abs.hatbeta.M<-hatbeta.new.M-hatbeta.old.M
    iter<-iter+1
    cat("Repeat time is:", repii, "At iteration", iter, "value of hatbeta(M) is:", hatbeta.new.M, "\n")
  }
  hatbeta.M<-hatbeta.new.M
  hatbeta.M.matrix<-as.matrix(rbind(hatbeta.M.matrix,hatbeta.M))
  ##Improved method, iterative method
  
  hatbeta.old.2000<-hatbeta.2000.root
  max.iter=20
  iter=1
  abs.hatbeta.2000=1
  while((abs.hatbeta.2000>0.001) && (iter<=max.iter)){
    hatbeta.2000.vec<-optimize(object.function.2000, c(beta0-aa.search,beta0+aa.search), maximum = FALSE, tol = 0.0001, observeddata=Comparable.useful.matrix, beta.obj.initial=hatbeta.old.2000)
    hatbeta.new.2000<-as.numeric(hatbeta.2000.vec$minimum)
    hatbeta.old.2000<-hatbeta.new.2000
    abs.hatbeta.2000<-hatbeta.new.2000-hatbeta.old.2000
    iter<-iter+1
    cat("Repeat time is:", repii, "At iteration", iter, "value of hatbeta(2000) is:", hatbeta.new.2000, "\n")
  }
  hatbeta.2000<-hatbeta.new.2000
  hatbeta.2000.matrix<-as.matrix(rbind(hatbeta.2000.matrix,hatbeta.2000))
  ##Chen & Wang (2000) iterative method
  
####################                          ####################
####################HERE IS THE BOOTSTRAP PART####################
####################                          ####################
#In this part, we use the method in Y.-G. WANG & M. ZHU (2006). Rank-based regression for analysis of repeated measures, Biometrika, 93, 459-64.
##The key idea is to generate independent random numbers \{w_i,i=1,2,\cdots,N\} follows binomial distribution Bi(N,1/N), then calculate following equation:\frac{1}{N}\sum_{i=1}\sum_{k\neq k}\sum{l}w_i|e_{ik}(\beta)-e_{il}(\beta)|.
hatbeta.2000.boot.matrix<-as.matrix(0)
hatbeta.M.boot.matrix<-as.matrix(0)
for (bootii in 1:BOOT){
  #Generate w_i's
  weight.wi.vec<-rbinom(clusters.Comparable,clusters.Comparable,1/clusters.Comparable)
  #Generate w_i's
  
  source(file.path(code.dir,"ImproveMiterativeBootstrap.R"))
  source(file.path(code.dir,"2000MiterativeBootstrap.R"))

  
  aa.search<-1
  hatbeta.old.boot.M<-hatbeta.2000.root
  max.iter.boot=20
  iter.boot=1
  abs.hatbeta.boot.M=1
  while((abs.hatbeta.boot.M>0.001) && (iter.boot<=max.iter.boot)){
    hatbeta.M.vec.boot<-optimize(object.function.boot.weight, c(beta0-aa.search,beta0+aa.search), maximum = FALSE, tol = 0.0001, observeddata=Comparable.useful.matrix, beta.obj.initial=hatbeta.old.boot.M, weight.wi.vec=weight.wi.vec)
    hatbeta.new.boot.M<-as.numeric(hatbeta.M.vec.boot$minimum)
    hatbeta.old.boot.M<-hatbeta.new.boot.M
    abs.hatbeta.boot.M<-hatbeta.new.boot.M-hatbeta.old.boot.M
    iter.boot<-iter.boot+1
    cat("Repeat time is:", repii,bootii, "At iteration", iter, "value of hatbeta.new.boot.M is:", hatbeta.new.boot.M, "\n")
  }
  hatbeta.M.boot<-hatbeta.new.boot.M
  hatbeta.M.boot.matrix<-as.matrix(rbind(hatbeta.M.boot.matrix,hatbeta.M.boot))
  
  hatbeta.old.boot.2000<-hatbeta.2000.root
  max.iter.boot=20
  iter.boot=1
  abs.hatbeta.boot.2000=1
  while((abs.hatbeta.boot.2000>0.001) && (iter.boot<=max.iter.boot)){
    hatbeta.2000.vec.boot<-optimize(object.function.2000.boot.weight, c(beta0-aa.search,beta0+aa.search), maximum = FALSE, tol = 0.0001, observeddata=Comparable.useful.matrix, beta.obj.initial=hatbeta.old.boot.2000, weight.wi.vec=weight.wi.vec)
    hatbeta.new.boot.2000<-as.numeric(hatbeta.2000.vec.boot$minimum)
    hatbeta.old.boot.2000<-hatbeta.new.boot.2000
    abs.hatbeta.boot.2000<-hatbeta.new.boot.2000-hatbeta.old.boot.2000
    iter.boot<-iter.boot+1
    cat("Repeat time is:", repii,bootii, "At iteration", iter, "value of hatbeta.new.boot.2000 is:", hatbeta.new.boot.2000, "\n")
  }
  hatbeta.2000.boot<-hatbeta.new.boot.2000
  hatbeta.2000.boot.matrix<-as.matrix(rbind(hatbeta.2000.boot.matrix,hatbeta.2000.boot))
}#bootii
####################                          ####################
####################HERE IS THE BOOTSTRAP PART####################
####################                          ####################

hatbeta.2000.boot.matrix<-as.matrix(hatbeta.2000.boot.matrix[-1])
hatbeta.M.boot.matrix<-as.matrix(hatbeta.M.boot.matrix[-1])

Stand.Deviation.hatbeta.2000.vec<-as.matrix(rbind(Stand.Deviation.hatbeta.2000.vec,sd(hatbeta.2000.boot.matrix)))
Stand.Deviation.hatbeta.M.vec<-as.matrix(rbind(Stand.Deviation.hatbeta.M.vec,sd(hatbeta.M.boot.matrix)))

Stand.Deviation.hatbeta.2000.vec
Stand.Deviation.hatbeta.M.vec


Indicator.hatbeta.2000<-as.matrix(rbind(Indicator.hatbeta.2000,(hatbeta.2000-1.96*sd(hatbeta.2000.boot.matrix)<=as.numeric(beta0))+(as.numeric(beta0)<=hatbeta.2000+1.96*sd(hatbeta.2000.boot.matrix))))
Indicator.hatbeta.M<-as.matrix(rbind(Indicator.hatbeta.M,(hatbeta.M-1.96*sd(hatbeta.M.boot.matrix)<=as.numeric(beta0))+(as.numeric(beta0)<=hatbeta.M+1.96*sd(hatbeta.M.boot.matrix))))
}#repii
proc.time() - ptm#Counting time elapse

hatbeta.2000<-mean(hatbeta.2000.matrix[-1,])
bias.2000<-hatbeta.2000-beta0
se.2000<-sd(hatbeta.2000.matrix[-1,])
sd.2000<-mean(Stand.Deviation.hatbeta.2000.vec)
cov.2000<-length(Indicator.hatbeta.2000[Indicator.hatbeta.2000==2])/length(Indicator.hatbeta.2000)
hatbeta.2000
bias.2000
se.2000
sd.2000
cov.2000

hatbeta.M<-mean(hatbeta.M.matrix[-1,])
bias.M<-hatbeta.M-beta0
se.M<-sd(hatbeta.M.matrix[-1,])
sd.M<-mean(Stand.Deviation.hatbeta.M.vec)
cov.M<-length(Indicator.hatbeta.M[Indicator.hatbeta.M==2])/length(Indicator.hatbeta.M)
hatbeta.M
bias.M
se.M
sd.M
cov.M

#Summary table (weak comparability = proposed method, strong comparability = Wang & Chen 2000)
summary.table<-data.frame(
  method=c("strong comparability (Wang and Chen 2000)","weak comparability (proposed)"),
  mean.estimate=c(hatbeta.2000,hatbeta.M), bias=c(bias.2000,bias.M),
  SD.of.estimates=c(se.2000,se.M), mean.bootstrap.SE=c(sd.2000,sd.M),
  coverage=c(cov.2000,cov.M), rep=rep, BOOT=BOOT, seed=seed)
print(summary.table)
dir.create("results",showWarnings=FALSE)
write.csv(summary.table,file.path("results","summary.csv"),row.names=FALSE)
