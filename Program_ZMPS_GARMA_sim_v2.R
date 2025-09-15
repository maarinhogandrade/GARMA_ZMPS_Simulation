
###############  ZMPS-GARMA-Simulation Programm #####################

rm(list=ls(all=TRUE))
setwd('C:\\Marinho\\Trabalho\\Orientacoes\\Paper-01-ZMPS_GARMA\\Programa')
source('Funcoes_ZMPS_GARMA.R')
source('Funcoes_kMPS_FMP_FDA_NumAleatorio.R')
source('HMC.r')
source('NUTS.r')
source('SGLD.r')

#install.packages(tseries)
#install.packages("COMPoissonReg")
#install.packages("mpcmp")
#install.packages("compoisson")

library(tseries)
library(forecast)
library(MASS)
library(coda)
#library(COMPoissonReg)
#library(mpcmp)


#---------  ZMP-GARMA(p,q) --------#
model_name=c("Poisson", "Geometric", "Binomial", "Neg.Binomial", "COM.Poisson","COM.Poisson2", "Gen.Poisson") 
Lista=c("Poisson", "Binomial", "Geometric")   # uniparametric
ps_name=model_name[4]

if (ps_name=="Poisson"){
# Poisson
a= function(y) 1/gamma(y+1)
da_phi=function(y) 0
da_phiphi=function(y) 0

f= function(mu) exp(mu)
df_mu=function(mu) exp(mu)
df_mumu=function(mu) exp(mu)
df_phi=function(mu) 0
df_phiphi=function(mu) 0
df_muphi=function(mu) 0

g= function(mu) mu
dg_mu=function(mu) 1
dg_mumu=function(mu)0 
dg_phi=function(mu) 0
dg_phiphi=function(mu) 0
dg_muphi=function(mu) 0
}

if (ps_name=="COM.Poisson"){
# COM-Poisson

a= function(y,phi) (1/gamma(y+1))^phi
da=function(y,phi) ((1/gamma(y+1))^phi)*log(1/gamma(y+1))

f= function(mu,phi){
       ff=c()
       for (i in 1:length(mu)){ 
       ff[i]= exp(logZ_c(log(mu[i]), phi, summax=100))
       }
       return(ff)
}
df_mu=function(mu,phi){
      dfmu=c()
      for (i in 1:length(mu)){ 
      logZ=logZ_c(log(mu[i]), phi, summax=100)
      dfmu[i]=(exp(logZ_c(log(mu[i]), phi, summax=100))/mu[i])*comp_means(mu[i], phi, logZ, summax = 100)
      }
      return(dfmu)
}
df_phi=function(mu,phi){
       s=1:101
       dfphi=c()
       for (i in 1:length(mu)){ 
       dfphi[i]=-sum((((mu[i]^s)/(gamma(s))^phi))*log(gamma(s)))
       }
       return(dfphi)
}

g= function(mu,phi) mu
dg_mu=function(mu,phi) 1
dg_phi=function(mu,phi) 0
}

if (ps_name=="COM.Poisson2"){
# COM-Poisson2

a= function(y,phi) (1/gamma(y+1))^phi
da_phi=function(y,phi) -((1/gamma(y+1))^phi)*log(gamma(y+1))
da_phiphi=function(y,phi) ((1/gamma(y+1))^phi)*(log(gamma(y+1)))^2

f= function(mu,phi) Sc0(mu,phi,summax=100)
df_mu=function(mu,phi) (phi/mu)*Sc2(mu,phi,summax=100)
df_mumu=function(mu,phi) ((phi/mu)^2)*Sc2(mu,phi,summax=100)-(phi/mu^2)*Sc0(mu,phi,summax=100)
df_phi=function(mu,phi) Sc1(mu,phi,summax=100)
df_phiphi=function(mu,phi) Sc3(mu,phi,summax=100)
df_muphi=function(mu,phi) Sc4(mu,phi,summax=100)
 
g= function(mu,phi) mu^phi
dg_mu=function(mu,phi) phi*mu^(phi-1)
dg_mumu=function(mu,phi) (phi*(phi-1))*mu^(phi-2)
dg_phi=function(mu,phi) mu^phi*log(mu)
dg_phiphi=function(mu,phi) mu^phi*(log(mu))^2
dg_muphi=function(mu,phi) g(mu,phi)*((1+phi*log(mu))/mu)
}

if (ps_name=="Binomial"){
# Binomial
a= function(y) choose(M,y)
da_phi= function(y) 0
da_phiphi= function(y) 0

f= function(mu) (M/(M-mu))^M
df_mu= function(mu) f(mu)*(M/(M-mu))
df_mumu= function(mu) f(mu)*(M*(M+1))/(M-mu)^2
df_phi=function(mu) 0
df_phiphi=function(mu) 0
df_muphi=function(mu) 0

g= function (mu) mu/(M-mu)
dg_mu=function(mu) M/(M-mu)^2
dg_mumu=function(mu) (2*M)/(M-mu)^3
dg_phi=function(mu) 0
dg_phiphi=function(mu) 0
dg_muphi=function(mu) 0
}

if (ps_name=="Geometric"){
# Geometric
a= function(y) 1
da_phi= function(y) 0
da_phiphi= function(y) 0

f= function(mu) mu+1                        
df_mu=function(mu) 1
df_mumu=function(mu) 0
df_phi=function(mu) 0
df_phiphi=function(mu) 0
df_muphi=function(mu) 0

g= function(mu) mu/(mu+1)
dg_mu=function(mu) 1/(1+mu)^2
dg_mumu=function(mu) -2/(1+mu)^3
dg_phi=function(mu) 0
dg_phiphi=function(mu) 0
dg_muphi=function(mu) 0
}

if (ps_name=="Neg.Binomial"){
# Negative Binomial

a= function(y,phi) (gamma(phi+y))/(gamma(y+1)*gamma(phi))
da_phi=function(y,phi) (digamma(y+phi)-digamma(phi))*gamma(y+phi)/(gamma(1+y)*gamma(phi))
da_phiphi=function(y,phi) a(y,phi)*(trigamma(y+phi)-trigamma(phi)+(digamma(y+phi)-digamma(phi))^2)

f= function(mu,phi) (phi/(mu+phi))^(-phi)
df_mu=function(mu,phi)(phi*f(mu,phi))/(mu+phi)
df_mumu=function(mu,phi)(phi*(phi-1)*f(mu,phi))/(mu+phi)^2
df_phi=function(mu,phi) f(mu,phi)*(-log(phi/(mu+phi))-(mu/(mu+phi)))
df_phiphi=function(mu,phi) f(mu,phi)*((- log(phi/(mu+phi))-mu/(mu+phi))^2-((mu/(mu+phi))^2)*(1/phi)) 
df_muphi=function(mu,phi) (f(mu,phi))*(-(phi/(mu+phi))*log(phi/(mu+phi))+mu*(1-phi)/(mu+phi)^2)

g= function(mu,phi) mu/(mu+phi)
dg_mu=function(mu,phi) phi/(mu+phi)^2
dg_mumu=function(mu,phi) -(2*phi)/((mu+phi)^3)
dg_phi=function(mu,phi) -mu/(mu+phi)^2
dg_phiphi=function(mu,phi) (2*mu)/((mu+phi)^3)
dg_muphi=function(mu,phi) (mu-phi)/((mu+phi)^3)
}

if (ps_name=="Gen.Poisson"){
# Generalized Poisson
a= function(y,phi) ((1+y*phi)^(y-1))/gamma(y+1)
da_phi=function(y,phi)((y-1)*y*(1+y*phi)^(y-2))/gamma(y+1)
da_phiphi=function(y,phi) ((y^2)*(y-1)*(y-2)*(1+phi*y)^(y-3))/gamma(y+1)

f= function(mu,phi) exp(mu/(1+mu*phi))
df_mu=function(mu,phi) f(mu,phi)/((1+mu*phi)^2)
df_mumu=function(mu,phi) f(mu,phi)/((1+mu*phi)^4)-(2*phi*f(mu,phi)/(1+mu*phi))^3
df_phi=function(mu,phi) -f(mu,phi)*(mu/(1+mu*phi))^2
df_phiphi=function(mu,phi) (mu^3)*f(mu,phi)*(mu+2*(1+mu*phi))/((1+mu*phi)^4)
df_muphi=function(mu,phi) -mu*f(mu,phi)*(mu+2*(1+mu*phi))/((1+mu*phi)^4)

g= function(mu,phi) (mu*exp((-mu*phi)/(1+mu*phi)))/(1+mu*phi)
dg_mu=function(mu,phi) g(mu,phi)/(mu*(1+mu*phi)^2)
dg_mumu=function(mu,phi) -phi*g(mu,phi)*(3*phi+4)/(mu*(1+mu*phi)^4)
dg_phi=function(mu,phi) -mu*g(mu,phi)*(2+mu*phi)/((1+mu*phi)^2)
dg_phiphi=function(mu,phi) (mu^2)*g(mu,phi)*(2*((mu*phi)^2)+8*mu*phi+7)/((1+mu*phi)^4)
dg_muphi=function(mu,phi) -g(mu,phi)*(4+3*mu*phi)/((1+mu*phi)^4)
}

##############################################################################

# Choosing the model to be simulated

if (ps_name=="Poisson"){
    model_type=c("M1","M2")
    model=model_type[2]
}
if (ps_name=="Neg.Binomial"){
    model_type=c("M3","M4")
    model=model_type[1]
}


# Number of simulations (NS)

  NS=2
  if (NS<100){
     cat("NS=",NS, " Run more than 100 simulations to obtain estimator evaluation results ")
  }
 
# Sample size
  n=200
  const=0.5 #(if y==0)

# Model="ZMPS-GARMA(p,q)"
# GARMA Model(beta(m),ar_phi(p),ma_theta(q))

#Model #1 (***)
# ZDP-GARMA(1,1)* Deflated-Poisson
if (model=="M1"){
    m=1
    p=1
    q=1
    el=0
    h=1
    r=max(p,q)
    beta=c(-1.8,0.5)
    ar_phi=c(-0.5)
    ma_theta=c(-0.3)
    gamma_w=matrix(c(4.0, -0.3), nrow=el+h+1)
}

#Model #2 (***)
#ZIP-GARMA(2,0) * Inflated-Poisson 
if (model=="M2"){
    m=1
    p=2
    q=0
    el=0
    h=1
    r=max(p,q)
    beta=c(-1.2,0.5)                            # beta=c(-0.3)                              # c(0.5)
    ar_phi=c(-0.5,-0.3)                         # ar_phi=c(0.50, 0.10)                      # c(-0.5,-0.3)
    ma_theta=c(0)                               # ma_theta=c(0)                             # c(0)
    gamma_w=matrix(c(-1.5, -0.3), nrow=el+h+1)   # gamma_w=matrix(c(1.8, 0.5), nrow=el+h+1)  # matrix(c(-1.0, -0.3), nrow=el+h+1)
}

#Model #2.1 ZIP-GARMA(1,1)* Inflated Poisson
# beta=c(-0.3) 
# ar_phi=c(0.25)
# ma_theta=c(0.5)
# gamma_w=matrix(c(-1.6, 0.3), nrow=el+h+1)

#Model #3 (***)
#ZINB-GARMA(1,1) * Inflated negative binomial
if (model=="M3"){
   m=0
   p=1
   q=1
   el=0
   h=1
   r=max(p,q)
   beta=c(-0.5)
   ar_phi=c(0.3) 
   ma_theta=c(0.5) 
   gamma_w=matrix(c(-2.0, 0.3), nrow=el+h+1)
   phi=c(3.0)
}

#Model #4 (***)
# ZDNB-GARMA(2,0) * Deflated negative binomial 
if (model=="M4"){
   m=1
   p=2
   q=0
   el=0
   h=1
   r=max(p,q)
   beta=c(-2.0,0.5)
   ar_phi=c(-0.5,-0.3)
   ma_theta=c(0) 
   gamma_w=matrix(c(1.0, -0.3), nrow=el+h+1)
   phi=c(3.0) 
}

#################################################################
 

#-------------  Bayesian estimates -------------#
if(any(ps_name==Lista)==T){
   theta_ch_bayes=matrix(c(0), nrow=NS,ncol=(m+p+q+1+el+h+1))
   sd_theta_bayes=matrix(c(0), nrow=NS,ncol=(m+p+q+1+el+h+1))
   med_theta_bayes=matrix(c(0), nrow=NS,ncol=(m+p+q+1+el+h+1))
   IC_theta_bayes25=matrix(c(0), nrow=NS,ncol=(m+p+q+1+el+h+1))
   IC_theta_bayes975=matrix(c(0), nrow=NS,ncol=(m+p+q+1+el+h+1))
   Bias=matrix(0, nrow=NS, ncol=(m+p+q+1+el+h+1))
   MSE=matrix(0, nrow=NS, ncol=(m+p+q+1+el+h+1))
   MAAPE=matrix(0, nrow=NS, ncol=(m+p+q+1+el+h+1))
   PC=matrix(0, nrow=NS, ncol=(m+p+q+1+el+h+1))
}else{
   theta_ch_bayes=matrix(c(0), nrow=NS,ncol=(m+p+q+1+el+h+1+1))
   sd_theta_bayes=matrix(c(0), nrow=NS,ncol=(m+p+q+1+el+h+1+1))
   med_theta_bayes=matrix(c(0), nrow=NS,ncol=(m+p+q+1+el+h+1+1))
   IC_theta_bayes25=matrix(c(0), nrow=NS,ncol=(m+p+q+1+el+h+1+1))
   IC_theta_bayes975=matrix(c(0), nrow=NS,ncol=(m+p+q+1+el+h+1+1))
   Bias=matrix(0, nrow=NS, ncol=(m+p+q+1+el+h+1+1))
   MSE=matrix(0, nrow=NS, ncol=(m+p+q+1+el+h+1+1))
   MAAPE=matrix(0, nrow=NS, ncol=(m+p+q+1+el+h+1+1))
   PC=matrix(0, nrow=NS, ncol=(m+p+q+1+el+h+1+1))
}

#####################################################################

### GARMA parameter ###

# model: beta*x=beta_0+beta_1*x_1+...+beta_m*x_m  

theta=matrix(c(beta), nrow=m+1)

# GAR parameter 
if (p>0){
   theta=matrix(c(theta, ar_phi), nrow=m+p+1)
}

# GMA parameter 
if (q>0){ 
   theta=matrix(c(theta, ma_theta), nrow=m+p+q+1)
}
 
if(any(ps_name==Lista)==T){
   theta_true=matrix(c(theta,gamma_w), ncol=(m+p+q+1+el+h+1), nrow=1)
}else{
   theta_true=matrix(c(theta,gamma_w,phi), ncol=(m+p+q+1+el+h+1+1), nrow=1)
}

####################################
# Simulation start
####################################

set.seed(041255) 

for (isim in 1:NS){

   print(isim)

####################################
# Generating a time series
####################################


if (p>0) {
    yp=matrix(0,nrow=p,ncol=1)
}

if (q>0) {
    Resq=matrix(0,nrow=q,ncol=1)
}

W0=matrix(c(0),nrow=1,ncol=m+1)
W1=matrix(c(0),nrow=1,ncol=p)
W2=matrix(c(0),nrow=1,ncol=q)
dataset=matrix(0,nrow=r,ncol=1)
Res=matrix(0,nrow=r,ncol=1)
mu_t=matrix(c(0),nrow=n,ncol=1)
mu_GARMA=matrix(0,nrow=n,ncol=1)
wt=matrix(c(0),nrow=n,ncol=1)
modified=matrix(c(0),nrow=n,ncol=1)


#mu_t=c()
#mu_GARMA=c()
#mu_y=c()
#wt=c()
#modified=c()
#y=c()
#res=c()


for (i in (r+1):n){
   
    if (m>0) {
       tempo=log(i)
       W0=matrix(c(1,tempo), nrow=1,ncol=m+1)
    } else{
       W0=matrix(c(1), nrow=1,ncol=1)
    }
    X=W0
    if (p>0){
       W1=matrix(c(yp), nrow=1,ncol=p)
       X=cbind(X,W1)
    }
    if (q>0){
       W2=matrix(c(Resq), nrow=1,ncol=q)
       X=cbind(X,W2)
    }

    mu_GARMA[i,1]=X%*%theta
 
    mu_t[i,1]=exp(mu_GARMA[i,1])

    yw=mu_GARMA[i-1,1]  #mu_t[i-1]   #dataset[i-1,1]
    #if(yw==0){yw=const}

    wt[i,1]=exp(gamma_w[1]+gamma_w[2]*(yw))/(1+exp(gamma_w[1]+gamma_w[2]*(yw)))

    if (any(ps_name==Lista)){
        k=0
        modified[i,1]=wt[i,1]/(1-dkMPS(0,k,1,mu_t[i,1]))
        yg=rkMPS(1,k,modified[i,1],mu_t[i,1]) 
        }
    if (any(ps_name==Lista)==F){
        k=0
        modified[i]=wt[i,1]/(1-dkMPS(0,k,1,mu_t[i,1],phi))
        yg=rkMPS(1,k,modified[i,1],mu_t[i,1],phi) 
     }

    dataset =rbind(dataset,yg)
    if(p>0){
       yp=matrix(c(yg,yp[-p]),1,p)
    }
    y_star=yg
    if (yg==0){y_star=const}
    resg=log(y_star)-mu_GARMA[i,1]
    Res=rbind(Res,resg)
    if (q>0){
        Resq=matrix(c(resg,Resq[-q]),1,q)
    }
}

dataset=matrix(dataset,nrow=n, ncol=1)
Res=matrix(Res,nrow=n,ncol=1)
tempo=log(seq(1:length(dataset))) 
modified=matrix(modified[-(1:r)],nrow=(n-r),ncol=1)
wt=matrix(wt[-(1:r)],nrow=(n-r),ncol=1)
mu_t=matrix(mu_t[-(1:r)],nrow=(n-r),ncol=1)

if(isim==1){
#---------------------------------------------------
 x11()
 plot(modified,ylim=c(0,max(modified,1)))
 abline(h =  1, col="red" )

#---------------------------------------------------
 x11()
 par(mfrow = c(2,1))
 plot(dataset,type="b",pch=8)
 plot(mu_t,type="b",pch=8)
#---------------------------------------------------

#---------------------------------------------------
 x11()
 par(mfrow = c(2,1))
 acf(dataset)
 pacf(dataset)
#----------------------------------------------------
}

#############################################################
#############################################################
#############################################################
#--------------------------------------------------------

#---- FIT GARMA(p,q) Model ------#
r=max(p,q)
y=matrix(0,nrow=(length(dataset)-r), ncol=1)
y=matrix(dataset[(r+1):length(dataset),1],nrow=(length(dataset)-r), ncol=1)

y_tmp=y
y_tmp[y_tmp==0]=const

Iy=rep(0,length(y))
Iy[y==0]=1
w_est=(length(y)-sum(Iy))/length(y)

#-----------  Matrix f(t) -----------------------------#
W0=matrix(c(rep(0,length(y))), nrow=length(y),ncol=m+1)
if(m>0){
       tempo=log(seq(1:length(y)))
       W0=matrix(c(rep(1,length(y)),tempo), nrow=length(y),ncol=m+1)
       W=W0
} else{
       W0=matrix(c(rep(1,length(y))), nrow=length(y),ncol=1)
       W=W0
}

#param0=solve(t(W)%*%W)%*%t(W)%*%log(mu_t) #log(y_tmp)  
#param_mu= param0

#------------ Matrix GAR(p) ----------------------------
if (p>0){
    W1=matrix(0,nrow=length(y),ncol=p)
    for (i in 1:length(y)){
        for (j in 1:p){
            W1[i,j]=dataset[(r+i-j)]
        }
    }

    W=cbind(W,W1)

   # z_tmp=log(y_tmp)-W0%*%param0
   # z_tmp=log(mu_t)-W0%*%param0
   # param1= solve(t(W1)%*%W1)%*%t(W1)%*%z_tmp  #phi#  
   # param_mu= rbind(param_mu,param1)

}

#------------- Matrix GMA(q) ----------------------------

if (q>0){
   #mu_GAR=W%*%param_mu
   #Res=rbind(matrix(c(rep(0,q)),nrow=q,ncol=1),log(mu_t)-mu_GAR)
   ZRes=matrix(Res[(r+1):length(Res),1],nrow=(length(Res)-r), ncol=1)
    
   W2=matrix(0, nrow=(length(Res)-r), ncol=q)

   for (i in 1:length(ZRes)){
       for (j in 1:q){
           W2[i,j]=Res[(r+i-j)]
       }
   }    

   W=cbind(W,W2)

#   param2= solve(t(W2)%*%W2)%*%t(W2)%*%ZRes
#   param_mu= rbind(param_mu,param2)

}

#------------ Model GARMA(p,q) ---------------------------
X=W

param_mu= solve(t(X)%*%X)%*%t(X)%*%log(mu_t) 

#mu_GARMA=GARMA_mu(param_mu)
#mu_t=exp(mu_GARMA)

#----------------------------------------------------------

#----------  w(t) model -----------------------------------
wt=matrix(c(rep(0,length(mu_t))), nrow=length(mu_t),ncol=1)
vt=matrix(c(rep(1,length(mu_t))), nrow=length(mu_t),ncol=el+1)
mu_w=mu_GARMA


yw=c()
for (iw in 1:length(y)){
#   wt[iw]=exp(gamma_w[1]+gamma_w[2]* dataset[iw+r-1])/(1+exp(gamma_w[1]+gamma_w[2]* dataset[iw+r-1]))
    wt[iw]=exp(gamma_w[1]+gamma_w[2]*mu_w[iw+r-1])/(1+exp(gamma_w[1]+gamma_w[2]*mu_w[iw+r-1]))
    yw[iw]=log(wt[iw]/(1-wt[iw]))
}

Xw=cbind(vt,mu_w[r:(length(mu_GARMA)-1)])
param_w=solve(t(Xw)%*%Xw)%*%t(Xw)%*%yw


#----------------------------------------------------#

if (any(ps_name==Lista)){
    epsilon=0.01
    L=10
    theta0=rbind(theta,gamma_w)
    sigma=rep(1,m+p+q+1+el+h+1)
    mean.hiper.par=matrix(rbind(theta,gamma_w), nrow=m+p+q+1+el+h+1) 
    sd.hiper.par=matrix(rep(1e-1,m+p+q+1+el+h+1), nrow=m+p+q+1+el+h+1)
    }
if(any(ps_name==Lista)==F){
    epsilon=0.01
    L=10
    phi0=phi
    theta0=rbind(theta,gamma_w,phi0)
    sigma=rep(1,m+p+q+1+el+h+1+1)
    mean.hiper.par=matrix(rbind(theta,gamma_w,phi0), nrow=m+p+q+1+el+h+1+1) 
    sd.hiper.par=matrix(rep(1e-1,m+p+q+1+el+h+1+1), nrow=m+p+q+1+el+h+1+1)
    }


# ------  Hamiltonian-MCMC -------------#

n.chain=20000
chain=matrix(0,nrow=n.chain,ncol=length(theta0))
startvalue = theta0
for(i in 1:n.chain){
   print(i)

   # eps=epsilon
   # epsilon=find_reasonable_epsilon(theta0, Logposterior, GradLogposterior, M_diag=sigma, eps, verbose = TRUE)

   chain[i,]= HMC(Logposterior, GradLogposterior, epsilon, L, sigma, startvalue)
   startvalue = matrix(chain[i,], nrow=length(theta0))
}


#for(i in 1:n.chain){
#   print(i)
#   chain[i,]=SGLD(Logposterior, GradLogposterior, epsilon, L, sigma, startvalue)
#   startvalue = matrix(chain[i,], nrow=length(theta0))
#}

#if (Method=='NUTS'){
#   n.chain=100
#   startvalue = theta0
#   chain=matrix(0,nrow=n.chain,ncol=length(theta0))
#   mass=sigma
#   #find_reasonable_epsilon(theta0, Logposterior, GradLogposterior, M_diag=mass, eps, verbose = TRUE)
#   #eps=0.125 #0.05
#   start.time <- Sys.time()
#   chain=NUTS(startvalue, Logposterior, GradLogposterior, n.chain,
#              M_diag = NULL, M_adapt = 50, delta = 0.65, max_treedepth = 10, eps = epsilon, verbose = TRUE)
#   end.time <- Sys.time()
#   time_in_sec <- as.numeric(difftime(end.time, start.time, units = "secs"))
#}



jump=1
r_burnIn=0.50

burnIn = r_burnIn*n.chain
acceptance = 1-mean(duplicated(chain[-(1:burnIn),]))
acceptance

sel_chain=chain[-(1:burnIn),]
theta_bayes=sel_chain[seq(1,nrow(sel_chain),by=jump),]

# Save Chain
# write.table(theta_bayes, file = paste('Theta_',ps_name,'_',p,q,'_',NS,'.txt'), sep = " ",row.names=F,col.names=F)


#-------------  Bayesian estimates -------------#
theta_ch_bayes[isim,]=apply(theta_bayes,2,mean)
sd_theta_bayes[isim,]=apply(theta_bayes,2,sd)
med_theta_bayes[isim,]=apply(theta_bayes,2,median)
IC_theta_bayes25[isim,]=apply(theta_bayes,2,quantile,prob=c(0.025))
IC_theta_bayes975[isim,]=apply(theta_bayes,2,quantile,prob=c(0.975))

#Est_bayes=cbind(t(theta_true), t(theta_ch_bayes),t(med_theta_bayes),t(sd_theta_bayes),t(IC_theta_bayes25),t(IC_theta_bayes975))
#Est_bayes

}


if(isim==NS){

#----- Geweke --------#
 gw=apply(theta_bayes,2,geweke.diag) 
 GW=cbind(gw[[1]][1])
 for (igw in 2:length(theta0)){
     GW=cbind(GW,gw[[igw]][1])
 }
 GW


#------ Gelaman-Rubin
    ncol.chain=3
    nrow.chain= trunc(nrow(theta_bayes)/ncol.chain)
    gr.chain1=theta_bayes[1:nrow.chain,]
    gr.chain2=theta_bayes[(nrow.chain+1):(2*nrow.chain),]
    gr.chain3=theta_bayes[(2*nrow.chain+1):(3*nrow.chain),]
    combinedchains = mcmc.list(as.mcmc(gr.chain1), as.mcmc(gr.chain2), as.mcmc(gr.chain3)) 
    GR=gelman.diag(combinedchains,confidence=0.95,transform=FALSE,autoburnin=FALSE, multivariate=TRUE)
GR

#------------ Grapic: Histogram Chain --------------#

 if (any(ps_name==Lista)){
 for (im in 1:(m+p+q+1+el+h+1)){
       x11()
       plot(theta_bayes[,im])
       abline(h =  mean(theta_bayes[,im]), col="red" )
       abline(h =theta_true[im], col="blue" )
       x11()
       hist(theta_bayes[,im],nclass=30, main=" ", xlab=expression(theta[1]) )
       abline(v = mean(theta_bayes[,im]),col=1,lwd=2,lty=2 )
       abline(v =  theta_true[im], col="blue" )
     }
 }

 if(any(ps_name==Lista)==F){
 for (im in 1:(m+p+q+1+el+h+1+1)){
       x11()
       plot(theta_bayes[,im])
       abline(h =  theta_true[im], col="blue" )
       abline(h =  mean(theta_bayes[,im]), col="red" )
       x11()
       hist(theta_bayes[,im],nclass=30, main=" ", xlab=expression(theta[1]) )
       abline(v =  theta_true[im], col="blue" )
       abline(v = mean(theta_bayes[,im]),col=1,lwd=2,lty=2 )
     }
 }

}
#---------------------------------------------------#


########################################
####   evaluating estimates        #####
########################################


for (isim in 1:NS){


#param=read.table(paste('Theta_ Neg.Binomial _ 2 0 _',isim,'.txt'))
#theta_bayes =param

Bias[isim,]=abs(theta_ch_bayes[isim,]-theta_true)
MSE[isim,]=(theta_ch_bayes[isim,]-theta_true)^2
MAAPE[isim,]=(atan(abs((theta_ch_bayes[isim,]-theta_true)/theta_true)))

 for (iparam in 1:length(theta_true)){ 
      if ((IC_theta_bayes25[isim,iparam] <= theta_true[iparam]) | (theta_true[iparam] <= IC_theta_bayes975[isim,iparam])){
      PC[isim,iparam]=1
      }
  }

}

MABias_med=apply(Bias,2,mean)
RMSE_med=sqrt(apply(MSE,2,mean))
MAAPE_med=100*apply(MAAPE,2,mean)
Pcobert=100*apply(PC,2,sum)/NS


Simul_Results=cbind(MABias_med,RMSE_med,MAAPE_med,Pcobert)
Simul_Results


theta_bar_bayes=t(apply(theta_ch_bayes,2,mean))
sd_theta_bar_bayes=t(apply(theta_ch_bayes,2,sd))
med_theta__bar_bayes=t(apply(theta_ch_bayes,2,median))
IC_theta_bayes=t(apply(theta_ch_bayes,2,quantile,prob=c(0.025,0.975)))


Simul_Est=cbind(t(theta_true),t(theta_bar_bayes), t(sd_theta_bayes), t(med_theta_bayes), IC_theta_bayes )
Simul_Est



#-------------  Bayesian estimates -------------#
theta_ch_bayes[isim,]=cbind(apply(theta_bayes,2,mean))
sd_theta_bayes[isim,]=apply(theta_bayes,2,sd)
med_theta_bayes[isim,]=apply(theta_bayes,2,median)
IC_theta_bayes25[isim,]=apply(theta_bayes,2,quantile,prob=c(0.025))
IC_theta_bayes975[isim,]=apply(theta_bayes,2,quantile,prob=c(0.975))

Est_bayes=cbind(t(theta_true), t(theta_ch_bayes),t(med_theta_bayes),t(sd_theta_bayes),t(IC_theta_bayes25),t(IC_theta_bayes975))
Est_bayes


#save.image(file = paste('M2_ZIP-GARMA20_NS_1000.Rdata'))



