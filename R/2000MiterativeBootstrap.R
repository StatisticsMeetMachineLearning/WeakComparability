
# SPDX-License-Identifier: Apache-2.0
# Copyright (c) 2017 Peng Liu
# Code for: Liu P., Huang Y., Chan K.C.G., Chen Y.Q. (2023). Semiparametric Trend Analysis for Stratified
# Recurrent Gap Times Under Weak Comparability Constraint. Statistics in Biosciences 15(2): 455-474.
# https://doi.org/10.1007/s12561-023-09376-8

#This function is the object function for 2000's method, M estimator.

#This estimator is the bootstrapped version.

#In this part, we use the method in Y.-G. WANG & M. ZHU (2006). Rank-based regression for analysis of repeated measures, Biometrika, 93, 459-64.

##The key idea is to generate independent random numbers \{w_i,i=1,2,\cdots,N\} follows binomial distribution Bi(N,1/N), then calculate following equation:\frac{1}{N}\sum_{i=1}\sum_{k\neq k}\sum{l}w_i|e_{ik}(\beta)-e_{il}(\beta)|.




object.function.2000.boot.weight<-function(observeddata,beta.obj.initial,beta.obj,weight.wi.vec){
  indicators.for.which.cluster<-unique(observeddata[,1])#comparable clusters
  for (ii in 1:length(indicators.for.which.cluster))
  {  Data.in.clusterii<-observeddata[observeddata[,1]==indicators.for.which.cluster[ii],]#contain 6 columns//[i,j,Zij,epsilonij,Tij,Ci]
     subjectii.pseudo<-length(Data.in.clusterii[,5])#Adaptive size
     Data.in.clusterii<-Data.in.clusterii[-subjectii.pseudo,]
     Tij.clusterii<-as.matrix(Data.in.clusterii[,5])
     Zij.clusterii<-as.matrix(Data.in.clusterii[,3])
     Ci.clusterii<-as.matrix(Data.in.clusterii[,6])
     subjectii<-length(Tij.clusterii)#Adaptive size
     
     
     #Creat a matrix for 'Tij+Tik (j<k)'
     matrixTij.plus.Tik<-matrix(0,1,subjectii)
     for (jj in 1:(subjectii-1)){
       matrixjj<-cbind(matrix(0,subjectii-jj,jj-1),matrix(1,subjectii-jj,1),diag(subjectii-jj))
       matrixTij.plus.Tik<-rbind(matrixTij.plus.Tik,matrixjj)
     }
     matrixTij.plus.Tik<-matrixTij.plus.Tik[-1,]##This is the matrix for 'Tij+Tik(j<k)'
     #Creat a matrix for 'Tij+Tik (j<k)'
     Tij.plus.Tik.jlittlethank<-matrixTij.plus.Tik%*%Tij.clusterii##We obtain the sequence 'Tij+Tik(j<k)'
     ##We still further want to obtain '[Tij,Tik](j<k)', so that can simplify further calculation
     #Creat a matrix for 'Tij-Tik (j<k)'
     matrixTij.minus.Tik<-matrix(0,1,subjectii)
     for (jjj in 1:(subjectii-1)){
       matrixjjj<-cbind(matrix(0,subjectii-jjj,jjj-1),matrix(1,subjectii-jjj,1),(-1)*diag(subjectii-jjj))
       matrixTij.minus.Tik<-rbind(matrixTij.minus.Tik,matrixjjj)
     }
     matrixTij.minus.Tik<-matrixTij.minus.Tik[-1,]##This is the matrix for 'Tij-Tik(j<k)'
     #Creat a matrix for 'Tij-Tik (j<k)'
     Tij.minus.Tik.jlittlethank<-matrixTij.minus.Tik%*%Tij.clusterii##We obtain the sequence 'Tij-Tik(j<k)'
     
     
     #Seperate Tij, Tik, dimension of the matrix is (subjectii*(subjectii-1))*2
     Tij.Tik.jlittlethank.matrix<-cbind(1/2*(Tij.plus.Tik.jlittlethank+Tij.minus.Tik.jlittlethank),1/2*(Tij.plus.Tik.jlittlethank-Tij.minus.Tik.jlittlethank))#dimension (subjectii*(subjectii-1))*2 ##[Tij,Tik]
     #Seperate Tij, Tik, dimension of the matrix is (subjectii*(subjectii-1))*2
     Tij.jlittlethank<-as.matrix(Tij.Tik.jlittlethank.matrix[,1])
     Tik.jlittlethank<-as.matrix(Tij.Tik.jlittlethank.matrix[,2])
     
     
     
     Zij.minus.Zik.jlittlethank<-matrixTij.minus.Tik%*%as.matrix(Zij.clusterii)
     Zij.plus.Zik.jlittlethank<-matrixTij.plus.Tik%*%as.matrix(Zij.clusterii)
     Zij.Zik.jlittlethank.matrix<-cbind(1/2*(Zij.plus.Zik.jlittlethank+Zij.minus.Zik.jlittlethank),1/2*(Zij.plus.Zik.jlittlethank-Zij.minus.Zik.jlittlethank))
     #// 2 colums//[Zij,Zik]
     
     
     
     
     
     Zij.jlittlethank<-as.matrix(Zij.Zik.jlittlethank.matrix[,1])#separate Zij
     Zik.jlittlethank<-as.matrix(Zij.Zik.jlittlethank.matrix[,2]) #separate Zik
     
     
     deltaijk.clusterii<-(Tij.jlittlethank+Tij.jlittlethank*exp((Zik.jlittlethank-Zij.jlittlethank)%*%beta.obj.initial)<=matrix(Ci.clusterii[1],length(Tij.plus.Tik.jlittlethank),1))*(Tik.jlittlethank+Tik.jlittlethank*exp((Zij.jlittlethank-Zik.jlittlethank)%*%beta.obj.initial)<=matrix(Ci.clusterii[1],length(Tij.plus.Tik.jlittlethank),1))
     
     
     eik.eij.beta.clusterii<-abs((log(as.matrix(Tij.Tik.jlittlethank.matrix[,2]))
                                  -log(as.matrix(Tij.Tik.jlittlethank.matrix[,1])))
                                 -(Zik.jlittlethank-Zij.jlittlethank)%*%beta.obj)
     objsum.clusterii<-weight.wi.vec[ii]*sum(deltaijk.clusterii*eik.eij.beta.clusterii)
     #objsum.clusterii<-sum(eik.eij.beta.clusterii)
     objsum.matrix[ii,1]<-objsum.clusterii
  }
  objsum<-1/clusters*sum(objsum.matrix)
  
}
