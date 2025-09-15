
###############  ZMPS-GARMA-Programm #####################

rm(list=ls(all=TRUE))
setwd('C:\\Marinho\\Trabalho\\Orientacoes\\Paper-01-ZMPS_GARMA\\Programa')
source('Funcoes_ZMPS_GARMA.R')
source('Funcoes_kMPS_FMP_FDA_NumAleatorio.R')
source('HMC.r')
source('NUTS.r')
source('SGLD.r')
source('archtest.r')

#install.packages(tseries)
#install.packages('TMB') 
library(tseries)
library(forecast)
library(MASS)
library(coda)
library(aTSA)
library(readxl)
#library(COMPoissonReg)
#library(mpcmp)
#library(hmclearn)
#library(TMB)
#library(tfprobability)

######### fiting model ZMPS-GARMA(p,q) #########
set.seed(041255)

#---------  ZMP-GARMA(p,q) --------#
model_name=c("Poisson", "Geometric", "Binomial", "Neg.Binomial", "COM.Poisson","COM.Poisson2", "Gen.Poisson") 
Lista=c("Poisson", "Binomial", "Geometric")   # uniparametric
ps_name=model_name[1]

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


#-------------- phi0: initial condition ---------------------
phi0=0
if(any(ps_name==Lista)==F){
   # phi0= 0.1  #(sd(y)-sqrt(mean(y)))/(mean(y)*sqrt(mean(y))) ## PG
   # phi0= 2.0  #(sum(abs(y-mean(y))/sqrt(mean(y))-1))/(mean(y)*(length(y)-4)) ##PG
     phi0= 5.0  ## BN
   # phi0= 0.1  ## COM-Poisson 2
                # mean(y)/(var(y)/mean(y)-1)
                #((mean(y))^2/w_est)/(var(y)-mean(y)-((1-w_est)/w_est)*mean(y)^2)
}


# GARMA Model(m,p,q)
m=2
p=2
q=0

# Hurdle model
el=0
h=2

const=0.5 #(if y==0)

mu_t=c()
mu_y=c()
var_y=c()
wt=c()
y=c()
res=c()

Model="ZMP-GARMA(p,q)"

phi=c()
modified=c() 
beta=matrix(0, nrow=m+1)         
theta=matrix(0, nrow=p+q) 
gamma_w=matrix(0, nrow=el+h+1) 

#------------------- Reading Data Set --------------------
#DATA_SET <- read.table('Atlantic_Storm.txt', header = T)
#data=DATA_SET[,3]
#yobs= DATA_SET[,3]

#----------------------------------------------------------

#DATA_SET <- read.table('Monthly filings 8-2008 to 5-2020.txt', header = T)
#hprev=5
#data=DATA_SET[1:(145-hprev),1]
#yobs= DATA_SET[,1]

#----------------------------------------------------------

#DATA_SET <- read.table('Malaria_Bahia.txt', header = T)
#hprev=12
#data=DATA_SET[1:144,1]
#yobs= DATA_SET[1:(144+hprev),1]

#----------------------------------------------------------

#DATA_SET <- read.table('HANTAVIROSES_SP.txt', header = T)
# m=0, p=2, q=0
#hprev=12
#data=DATA_SET[1:132,1]
#yobs= DATA_SET[1:(132+hprev),1]
#----------------------------------------------------------

#DATA_SET <- read.table('Crimes_Arma_Fogo_SF_USA.txt', header = T)
#hprev=30
#data=DATA_SET[1:516,2]
#yobs= DATA_SET[1:(516+hprev),2]
#----------------------------------------------------------

#DATA_SET <- read.table('Annual_number_fatalities_Finnish_railways.txt', header = T)
#data=DATA_SET[,3]
#yobs= data
#---------------------------------------------------------

#DATA_SET <- read.table('Mortes_Infuenza-Brazil-2009-2020.txt', header = T)
#hprev=52
#data=DATA_SET[1:521,3]
#yobs= DATA_SET[1:(521+hprev),3]
# 20012-2019 - 8 semanas 156 573 (ano=52 semanas hepidemol�gica)
#----------------------------------------------------------

DATA_SET <- read.table('Obitos_Influenza_SP_2009-2021.txt', header = T)
hprev=52
data=DATA_SET[1:573,4] #DATA_SET[1:573,4] #DATA_SET[157:573,4]
yobs= DATA_SET[1:(573+hprev),4]
# 20012-2019 - 8 weeks 156 573 (year=52 epidemiologic weeks)
#----------------------------------------------------------

#DATA_SET <- read.table('Obitos_Influenza_SP_2009-2022.txt', header = T)
#hprev=52 #105 #626(2020) #573 (2019)
#data_2021=DATA_SET[1:678,4]
#yobs = DATA_SET[1:573,4]        #[1:573,4](2019) #[1:626,4](2020) # [1:678,4] (2021)
#data = yobs[1:(length(yobs)-hprev)] #DATA_SET[1:573,4] #DATA_SET[157:573,4]
# 20012-2019 - 8 weeks 156 573 (year=52 52 epidemiologic weeks )
#----------------------------------------------------------

#DATA_SET <- read.table('Dados_Gripe_Covid19_ICMC.txt', header = T)
#hprev=5
#yobs= DATA_SET[1:256,2]
#data=yobs[1:(length(yobs)-hprev)]
#---------------------------------------------------------

#DATA_SET <- read.table('Denge-SP-1975-2012-Semanal.txt', header = T)
#hprev=52
#data=DATA_SET[1196:1922,1]
#yobs= DATA_SET[1196:(1922+hprev),1]
# 15 yers, week 52/year, 1997-2012

#---------------------------------------------------------

#------------- DADOS Esquistossomose Salvador 2008-2024 --------------------#
#Dados.ESQUISTOSSOMOSE.BA_2008_2024=read_excel('BA_ESQUISTOSSOMOSE-Messal_2008_2024.xlsx')
#names(Dados.ESQUISTOSSOMOSE.BA_2008_2024)
#hprev=12
#data = Dados.ESQUISTOSSOMOSE.BA_2008_2024$Casos
#yobs = Dados.ESQUISTOSSOMOSE.BA_2008_2024$Casos
#data = Dados.ESQUISTOSSOMOSE.BA_2008_2024$Casos[1:(length(yobs)-hprev)]
#----------------------------------------------------------


#---- FIT GARMA(p,q) Model ------#
r=max(p,q,h)
y=matrix(c(rep(0,length(y))),nrow=(length(data)-r), ncol=1)
y=matrix(data[(r+1):length(data)],nrow=(length(data)-r), ncol=1)


Iy=rep(0,length(y))
Iy[y==0]=1
w_est=(length(y)-sum(Iy))/length(y)

y_tmp=y
y_tmp[y_tmp==0]=const


#fit_y<-auto.arima(y, d=0,max.p=10, max.q=10, allowdrift=F, allowmean=T, trace=T,ic = c("bic"))
#Res_y<-fit_y$residuals
#theta0_y=fit_y$coef
# ARCH Test 
#archtest(ts=c(y), lag=1)

#------------Graphic data set ----------------------
x11()
par(mfrow = c(1,2))
#plot(y,type="b",pch=8)
acfy=acf(log(y_tmp),lag=156)
pacfy=pacf(log(y_tmp),lag=156)

x11()
par(mfrow = c(1,2))

plot(acfy, ci = 0.95, type = "h", xlab = "Lag", ylab =NULL,
     ylim = NULL, main = " ",
     ci.col = "blue", ci.type = c("white", "ma"),
     max.mfrow = 6, ask = Npgs > 1 && dev.interactive(),
     mar = if(nser > 2) c(3,2,2,0.8) else par("mar"),
     oma = if(nser > 2) c(1,1.2,1,1) else par("oma"),
     mgp = if(nser > 2) c(1.5,0.6,0) else par("mgp"),
     xpd = par("xpd"),
     cex.main = if(nser > 2) 1 else par("cex.main"),
     verbose = getOption("verbose"))

plot(pacfy, ci = 0.95, type = "h", xlab = "Lag", ylab =NULL,
     ylim = NULL, main = " ",
     ci.col = "blue", ci.type = c("white", "ma"),
     max.mfrow = 6, ask = Npgs > 1 && dev.interactive(),
     mar = if(nser > 2) c(3,2,2,0.8) else par("mar"),
     oma = if(nser > 2) c(1,1.2,1,1) else par("oma"),
     mgp = if(nser > 2) c(1.5,0.6,0) else par("mgp"),
     xpd = par("xpd"),
     cex.main = if(nser > 2) 1 else par("cex.main"),
     verbose = getOption("verbose"))

#----------------------------------------------------


#-----------  Matrix f(t) -----------------------------#
W0=matrix(c(rep(0,length(y))), nrow=length(y),ncol=m+1)
tempo=(seq(1:length(y)))
if(m>0){
#      just trend: beta0+beta1*t
#      W0=matrix(c(rep(1,length(y)),tempo), nrow=length(y),ncol=m+1)
#      s=52
       W0=matrix(c(rep(1,length(y)),cos(2*pi*tempo/52),sin(2*pi*tempo/52)), nrow=length(y),ncol=(m+1))
#      s=12
#      W0=matrix(c(rep(1,length(y)),cos(2*pi*tempo/12),sin(2*pi*tempo/12)), nrow=length(y),ncol=(m+1))

#      alternative models
#      W0=matrix(c(cos(2*pi*tempo/52),sin(2*pi*tempo/52)), nrow=length(y),ncol=(m+1))
#      W0=matrix(c(rep(1,length(y)),cos(2*pi*tempo/52)), nrow=length(y),ncol=(m+1))
#      W0=matrix(c(rep(1,length(y)),cos(2*pi*tempo/12)), nrow=length(y),ncol=(m+1))

       W=W0

} else{
#      W0=matrix(cos(2*pi*tempo/52), nrow=length(y),ncol=1)
       W0=matrix(1, nrow=length(y),ncol=1)
       W=W0
}
param0=solve(t(W)%*%W)%*%t(W)%*%log(y_tmp)

param_mu= param0


zt=log(y_tmp)-W%*%param0

# for testing only
#fit_zt<-auto.arima(zt, d=0,max.p=10, max.q=10, allowdrift=F, allowmean=T, trace=T,ic = c("bic"))
#Res_y<-fit_zt$residuals
#theta0_zt=t(t(fit_zt$coef))
#p=fit_zt$arma[1]
#q=fit_zt$arma[2]

#------------Graphic zt data set ----------------------

#par(mfrow = c(1,2))
acfzt=acf(zt,lag=156)
pacfzt=pacf(zt,lag=156)
plot(y,type="b",pch=8)


x11()
par(mfrow = c(1,2))

plot(acfzt, ci = 0.95, type = "h", xlab = "Lag", ylab =NULL,
     ylim = NULL, main = " ",
     ci.col = "blue", ci.type = c("white", "ma"),
     max.mfrow = 6, ask = Npgs > 1 && dev.interactive(),
     mar = if(nser > 2) c(3,2,2,0.8) else par("mar"),
     oma = if(nser > 2) c(1,1.2,1,1) else par("oma"),
     mgp = if(nser > 2) c(1.5,0.6,0) else par("mgp"),
     xpd = par("xpd"),
     cex.main = if(nser > 2) 1 else par("cex.main"),
     verbose = getOption("verbose"))

plot(pacfzt, ci = 0.95, type = "h", xlab = "Lag", ylab =NULL,
     ylim = NULL, main = " ",
     ci.col = "blue", ci.type = c("white", "ma"),
     max.mfrow = 6, ask = Npgs > 1 && dev.interactive(),
     mar = if(nser > 2) c(3,2,2,0.8) else par("mar"),
     oma = if(nser > 2) c(1,1.2,1,1) else par("oma"),
     mgp = if(nser > 2) c(1.5,0.6,0) else par("mgp"),
     xpd = par("xpd"),
     cex.main = if(nser > 2) 1 else par("cex.main"),
     verbose = getOption("verbose"))

#----------------------------------------------------


#------------ Matrix: GAR(p) ----------------------------
data_tmp=data
data_tmp[data_tmp==0]=const
if (p>0){
    W1=matrix(c(rep(0,length(y))),nrow=length(y),ncol=p)
    for (i in 1:length(y)){
        for (j in 1:p){
           W1[i,j]=log(data_tmp[(r+i-j)])
        }
 
     }
W=cbind(W,W1)

z_tmp=log(y_tmp)-W0%*%param0

param1= solve(t(W1)%*%W1)%*%t(W1)%*%z_tmp  #theta #  

param_mu= rbind(param_mu,param1)

}

#------------- Matrix: GMA(q) ----------------------------

if (q>0){
   mu_GAR=W%*%param_mu
   Res=rbind(matrix(c(rep(0,r)),nrow=r,ncol=1),log(y_tmp)-mu_GAR)
   ZRes=matrix(Res[(r+1):length(Res),1],nrow=(length(Res)-r), ncol=1)
    
   W2=matrix(c(rep(0,length(ZRes))),ncol=q,nrow=length(ZRes))

   for (i in 1:length(ZRes)){
       for (j in 1:q){
           W2[i,j]=Res[(r+i-j)]
       }
    }    

W=cbind(W,W2)

param2= solve(t(W2)%*%W2)%*%t(W2)%*%ZRes

param_mu= rbind(param_mu,param2)

}

#------------ GARMA(p,q) Model ---------------------------
X=W

#param_mu= solve(t(X)%*%X)%*%t(X)%*%log(y_tmp) 

#-------------- phi0: initial condition ---------------------
#phi0=0
#if(any(ps_name==Lista)==F){
#    phi0= 9.5  ## (sd(y)-sqrt(mean(y)))/(mean(y)*sqrt(mean(y))) ## PG
#    phi0= 2    ## (sum(abs(y-mean(y))/sqrt(mean(y))-1))/(mean(y)*(length(y)-4)) ##PG
#    phi0= 3.5  ## BN
#    phi0= 5.5  ## COM-Poisson 2
                ## mean(y)/(var(y)/mean(y)-1)
                ## ((mean(y))^2/w_est)/(var(y)-mean(y)-((1-w_est)/w_est)*mean(y)^2)
#}

param3=rbind(param_mu,gamma_w,phi0)

eta_t=GARMA_mu(param3)
mu_t= exp(eta_t)

#----------------------------------------------------------

#----------  w(t) model -----------------------------------
wt=matrix(c(rep(0,length(y))), nrow=length(y),ncol=1)
vt=matrix(c(rep(1,length(y))), nrow=length(y),ncol=el+1)
yw=c()
for (iw in 1:length(y)){
     if(any(ps_name==Lista)==T){
        wt[iw]=w_est*(1-dkmPS(0,0,1,mu_t[iw],1))
     }
     if(any(ps_name==Lista)==F){
        wt[iw]=w_est*(1-dkmPS(0,0,1,mu_t[iw],phi0))
     }
     # wt[iw]=exp(gamma_w[1]+gamma_w[2]* data[iw+r-1])/(1+exp(gamma_w[1]+gamma_w[2]* data[iw+r-1]))
     yw[iw]=log(wt[iw]/(1-wt[iw]))
}
# 
# ----- Xw Matrix for w(t) model-----
# h=2
if(h>0){
  data_w=matrix(c(rep(0,length(y))),nrow=length(y), ncol=h)
  eta_w=rbind(matrix(c(rep(log(const),r)),nrow=r,ncol=1),eta_t)

  for (iw in 1:length(y)){
      for (jw in 1:h){
          data_w[iw,jw]=eta_w[(r+iw-jw)]  #Res[(r+iw-jw)] #data[(r+iw-jw)]
      }
  }
  Xw=cbind(vt,data_w)
} else { Xw=vt }
    
param_w=solve(t(Xw)%*%Xw)%*%t(Xw)%*%yw
gamma_w=param_w

p_est=c()
for (iw in 1:length(y)){
    # wt[iw]=exp(gamma_w[1]+gamma_w[2]* data[iw+r-1])/(1+exp(gamma_w[1]+gamma_w[2]* data[iw+r-1]))
    wt=exp(Xw%*%gamma_w)/(1+exp(Xw%*%gamma_w))

    if(any(ps_name==Lista)==T){
       p_est[iw]=wt[iw]/((1-dkmPS(0,0,1,mu_t[iw],1)))
    }
    if(any(ps_name==Lista)==F){
       p_est[iw]=wt[iw]/((1-dkmPS(0,0,1,mu_t[iw],phi0)))
    }
}


#------ p(t)- Model preview - Initial condition ---------------------#
x11()
plot(p_est,type="b",pch=8)
lines(p_est,col=2,lwd=2)
#--------------------------------------------------------------------#

mu_y=GARMA_mean(param3)

#------- y(t) and mu(t) - Model Preview - Initial conditions ---------#
x11()
plot(y,type="b",pch=8, ylim=c(0, max(y,mu_y)))
lines(mu_y,col=2,lwd=2)
#--------------------------------------------------------------------#

if (any(ps_name==Lista)){
    epsilon=0.001
#    epsilon= matrix(c(rep(0.001,m+1),rep(0.001,p+q), rep(0.001,el+h+1)),nrow=(m+p+q+1+el+h+1),ncol=1)
    L=10
    theta0=rbind(param_mu,param_w)
    sigma=rep(1,(m+p+q+1+el+h+1))
    mean.hiper.par=matrix(rbind(param_mu,param_w), nrow=(m+p+q+1+el+h+1),ncol=1) 
    sd.hiper.par=matrix(rep(1e-1,m+p+q+1+el+h+1), nrow=(m+p+q+1+el+h+1),ncol=1)
    }
if(any(ps_name==Lista)==F){
    epsilon=0.01
#    epsilon= matrix(c(rep(0.001,m+1),rep(0.001,p+q), rep(0.001,el+h+1),0.01),nrow=(m+p+q+1+el+h+1+1),ncol=1)
    L=10
    theta0=rbind(param_mu,param_w,phi0)
    sigma=rep(1,(m+p+q+1+el+h+1+1))
    mean.hiper.par=matrix(rbind(param_mu,param_w,phi0), nrow=(m+p+q+1+el+h+1+1),ncol=1) 
    sd.hiper.par=matrix(c(rep(1e-1,m+p+q+1+el+h+1),1), nrow=(m+p+q+1+el+h+1+1),ncol=1)
 #   sd.hiper.par=matrix(c(rep(5,m+p+q+1), rep(1,el+h+1),1), nrow=(m+p+q+1+el+h+1+1),ncol=1)
   }
#---------------------------------------------------------------------#

# ------  Hamiltonian-MCMC -------------#

n.chain=30000

chain=matrix(0,nrow=n.chain,ncol=length(theta0))
startvalue = theta0

for(i in 1:n.chain){
print(i)
#L=sample(10:20,1)
chain[i,]=HMC(Logposterior, GradLogposterior, epsilon, L, sigma, startvalue)

startvalue = matrix(chain[i,], nrow=length(theta0))
}


jump=1

r_burnIn=0.5

burnIn=r_burnIn*n.chain

sel_chain=matrix(0,nrow=(n.chain-burnIn),ncol=length(theta0))

sel_chain=chain[-(1:burnIn),]

acceptance = 1-mean(duplicated(sel_chain))
acceptance

theta_bayes=sel_chain[seq(1,nrow(sel_chain),by=jump),]


#n_row_sel_chain=nrow(sel_chain)
#n_col_sel_chain=ncol(sel_chain)
#sample_sel_chain=matrix(nrow=n_row_sel_chain, ncol=n_col_sel_chain)
#for (j in 1:n_col_sel_chain){
#    sample_sel_chain[,j]=sample(sel_chain[,j], n_sel_chain, replace =T)
#}
#theta_bayes=sample_sel_chain[seq(1,nrow(sample_sel_chain),by=jump),]

# Save Chain
# NS=n.chain
# write.table(theta_bayes, file = paste('Theta_',ps_name,'_',p,q,'_',NS,'.txt'), sep = " ",row.names=F,col.names=F)


#----- Geweke --------#
#gw=apply(theta_bayes,2,geweke.diag) 
#GW=cbind(gw[[1]][1])
#for (igw in 2:length(theta0)){
#    GW=cbind(GW,gw[[igw]][1])
#    }

GW=geweke.diag(as.mcmc(theta_bayes), frac1=0.10,frac2=0.50)
GW

#geweke.plot(as.mcmc(theta_bayes), frac1=0.10,frac2=0.50,nbins=20,pvalue=0.05,auto.layout=T)


#------------ Grapic: Histogram Chains --------------#

if (any(ps_name==Lista)){
for (im in 1:(m+p+q+1+el+h+1)){
       x11()
       plot(theta_bayes[,im])
       abline(h =  mean(theta_bayes[,im]), col="red" )
       x11()
       hist(theta_bayes[,im],nclass=30, main=" ", xlab=expression(theta[1]) )
       abline(v = mean(theta_bayes[,im]),col=1,lwd=2,lty=2 )
     }
}

if(any(ps_name==Lista)==F){
for (im in 1:(m+p+q+1+el+h+1+1)){
       x11()
       plot(theta_bayes[,im])
       abline(h =  mean(theta_bayes[,im]), col="red" )
       x11()
       hist(theta_bayes[,im],nclass=30, main=" ", xlab=expression(theta[1]) )
       abline(v = mean(theta_bayes[,im]),col=1,lwd=2,lty=2 )
     }
}

#-------------  Bayesian estimates -------------#
theta_ch_bayes=cbind(apply(theta_bayes,2,mean))
sd_theta_bayes=apply(theta_bayes,2,sd)
med_theta_bayes=apply(theta_bayes,2,median)
HPDint095=HPDinterval(as.mcmc(theta_bayes))
IC_theta_bayes=apply(theta_bayes,2,quantile,prob=c(0.025,0.975))
IC_HPD_theta_bayes=HPDint095[1:length(theta_ch_bayes),]

Est_bayes=cbind(theta_ch_bayes,med_theta_bayes,sd_theta_bayes,IC_HPD_theta_bayes)
Est_bayes

##### Criteria ##############

DIC=Criterion_DIC(theta_bayes)

LogL= Log_L(theta_ch_bayes)
LogDIV= Criterion_LogCPO(theta_bayes)

LogCPO=LogDIV[1]
WAIC=LogDIV[2]

BIC=Bay_Inf_Criterion(theta_ch_bayes)
EBIC=E_Bay_Inf_Criterion(theta_bayes)
 
#CRA1=cbind(LogL, BIC)
#CRA1

CRA2=cbind(LogL, LogCPO, DIC, BIC, EBIC,WAIC)
CRA2
#---------------------------------------------------#


#--------- Graphic: Y and Fitted Mean  ----------------#

mu_t=exp(GARMA_mu(theta_ch_bayes))

wt=hurdle_wt(theta_ch_bayes)

yc=rbind(t(t(c(rep(0,r)))),mu_t)


p_ch_bayes=c()

if(any(ps_name==Lista)==T){
	for (iw in 1:length(mu_y)){
          # wt[iw]=exp(param_w[1]+param_w[2]* yc[iw+r-1])/(1+exp(param_w[1]+param_w[2]* yc[iw+r-1))
          p_ch_bayes[iw]=wt[iw]/(1-dkmPS(0,0,1,mu_t[iw],1))
      }
}

if(any(ps_name==Lista)==F){
      nu_ch_bayes=theta_ch_bayes[(m+p+q+1+el+h+1+1)]
	for (iw in 1:length(mu_y)){
          # wt[iw]=exp(param_w[1]+param_w[2]* yc[iw+r-1)/(1+exp(param_w[1]+param_w[2]* yc[iw+r-1))
          p_ch_bayes[iw]=wt[iw]/(1-dkmPS(0,0,1,mu_t[iw],nu_ch_bayes))
      }
}

Ipch=rep(0,length(p_ch_bayes))
Ipch[p_ch_bayes>1]=1
p_est=(length(p_ch_bayes)-sum(Ipch))/length(p_ch_bayes)
p_est


mu_y = GARMA_mean(theta_ch_bayes)

var_y = GARMA_sig(theta_ch_bayes)

mu_zmps=p_ch_bayes*mu_y

var_zmps=p_ch_bayes*(var_y+(1-p_ch_bayes)*mu_y^2)

x11()
plot(wt,type="b",pch=8)
lines(wt,col=2,lwd=2)

infogripe=0
if (infogripe==1) {
#------- y(t) data 2009-2021 ---------#
x11()
plot(data_2021,type="b",pch=8, axes='FALSE',
xlab='Epidemiological weeks (years: 2009-2021)', ylab='Number of Deaths',
ylim=c(0,max(data_2021,mu_zmps)))
YEARS=c('2009','2010','2011','2012','2013','2014','2015','2016','2017','2018','2019','2020','2021')
axis(1,seq(26,(length(data_2021)-26), by=52), YEARS)
axis(2)
box()

#------- y(t) and mu(t) - Model fitted  ---------#
x11()
plot(y, pch=8, axes='FALSE', xlab='Epidemiological weeks (years: 2009-2018)',
     ylab='Number of Deaths',ylim=c(0,max(y,mu_zmps)))
YEARS=c('2009','2010','2011','2012','2013','2014','2015','2016','2017','2018')
axis(1,seq(26,(length(y)+r-26), by=52), YEARS[1:length(seq(26,(length(y)+r-26), by=52))])
axis(2)
box()
lines(mu_zmps,col=2,lwd=2)
legend('topright', legend = c("Data", "Model"),
        col=c("black","red"),cex=1,border=c(1,1,1,1,1),
        pch=c(8,NA),lty=c(NA,1),lwd=c(NA,2))

#---------- p_ch_bayes -----------------------------#
x11()
plot(p_ch_bayes,type="l",lwd=1.5, axes='FALSE',
     xlab='Epidemiological weeks (years: 2009-2018)', 
     ylab=expression(widehat('p')[t]),ylim=c(0,max(1.2,p_ch_bayes)))
YEARS=c('2009','2010','2011','2012','2013','2014','2015','2016','2017','2018')
axis(1,seq(26,(length(p_ch_bayes)+r-26), by=52), YEARS[1:length(seq(26,(length(y)+r-26), by=52))])
axis(2)
box()
#lines(p_ch_bayes,col='black',lwd=1)
abline(h =  1, col="red" )
} else {

x11()
plot(data,type="b",pch=8, axes='TRUE',xlab='time', ylab='Number',
ylim=c(0,max(data,mu_zmps)))

x11()
plot(y, pch=8, axes='TRUE', xlab='Time',
     ylab='Number',ylim=c(0,max(y,mu_zmps)))
lines(mu_zmps,col=2,lwd=2)
legend('topright', legend = c("Data", "Model"),
        col=c("black","red"),cex=1,border=c(1,1,1,1,1),
        pch=c(8,NA),lty=c(NA,1),lwd=c(NA,2))

x11()
plot(p_ch_bayes,type="l",lwd=1.5, axes='TRUE',
     xlab='Time', 
     ylab=expression(widehat('p')[t]),ylim=c(0,max(1.2,p_ch_bayes)))
#lines(p_ch_bayes,col='black',lwd=1)
abline(h =  1, col="red" )

}


#------------------ residue ----------------------------#

#res_y=log(y_tmp/p_ch_bayes)-log(mu_t)

res_y=log(y_tmp)-log(mu_y)
res=(res_y-mean(res_y))/sd(res_y)

x11()
par(mfrow = c(2,1))
acfres=acf(res,lag=52)
pacfres=pacf(res,lag=52)

x11()
par(mfrow = c(2,2))
#ts.plot(res,xlab="Days" ,ylab="Residue e(t)",main = " ",lwd=1,pch=8,cex=1)

plot(acfres, ci = 0.95, type = "h", xlab = "Lag", ylab =NULL,
     ylim = NULL, main = " ",
     ci.col = "blue", ci.type = c("white", "ma"),
     max.mfrow = 6, ask = Npgs > 1 && dev.interactive(),
     mar = if(nser > 2) c(3,2,2,0.8) else par("mar"),
     oma = if(nser > 2) c(1,1.2,1,1) else par("oma"),
     mgp = if(nser > 2) c(1.5,0.6,0) else par("mgp"),
     xpd = par("xpd"),
     cex.main = if(nser > 2) 1 else par("cex.main"),
     verbose = getOption("verbose"))

plot(pacfres, ci = 0.95, type = "h", xlab = "Lag", ylab =NULL,
     ylim = NULL, main = " ",
     ci.col = "blue", ci.type = c("white", "ma"),
     max.mfrow = 6, ask = Npgs > 1 && dev.interactive(),
     mar = if(nser > 2) c(3,2,2,0.8) else par("mar"),
     oma = if(nser > 2) c(1,1.2,1,1) else par("oma"),
     mgp = if(nser > 2) c(1.5,0.6,0) else par("mgp"),
     xpd = par("xpd"),
     cex.main = if(nser > 2) 1 else par("cex.main"),
     verbose = getOption("verbose"))
hist(res,nclass=30, main=" ", xlab="Residue" ,prob=T)
lines(seq(-1+min(res),max(res),len=1000),dnorm(seq(-1+min(res),max(res),len=1000)),
      lwd=2,col=2)
qqnorm(res, main = "Normal Q-Q Plot",
       xlab = "Theoretical Quantiles", ylab = "Residue Quantiles")
qqline(res, distribution = qnorm, probs = c(0.25, 0.75), qtype = 7)
# ---------------------------------------------------------------------#


#--------------- Forecast -----------------#
#hprev=52
tempo_prev=(length(data)+1):(length(data)+hprev)
#yobs= DATA_SET[1:(length(data)+hprev),4]
yobs[yobs==0]=const

yprev=c()
yprev=yobs

yprev_zmps=c()
yprev_zmps=yobs

res=log(y_tmp)-log(mu_y)
resprev=matrix(c(rep(0,r),res), nrow=(length(y)+r), ncol=1)
wt_prev=c()
p_prev=c()


beta_ch_bayes=theta_ch_bayes[1:(m+1)]

if (p>0){
   phi_ch_bayes=theta_ch_bayes[(m+2):(m+p+1)]
}

if (q>0){
   alpha_ch_bayes=theta_ch_bayes[(m+p+2):(m+p+q+1)]
}

gamma_ch_bayes=theta_ch_bayes[(m+1+p+q+1):(m+p+q+1+el+1+h)]

if(any(ps_name==Lista)==F){
   nu_ch_bayes=theta_ch_bayes[(m+1+p+q+el+1+h+1)]
}

eta0_prev=c()
eta1_prev=c()
eta2_prev=c()
eta_prev=c()
mu_prev=yobs

for(hz in 1:hprev){

    tprev=tempo_prev[hz]-1

    W0prev=matrix(0,nrow=1,ncol=(m+1))
    if(m>0){
       W0prev=matrix(c(1,cos(2*pi*(tprev+1)/52),sin(2*pi*(tprev+1)/52)), nrow=1,ncol=(m+1))
#      W0prev=matrix(c(cos(2*pi*(tprev+1)/52),sin(2*pi*(tprev+1)/52)), nrow=1,ncol=(m+1))

#       W0prev=matrix(c(1, cos(2*pi*(tprev+1)/52)), nrow=1,ncol=(m+1))
       eta0_prev[hz]=sum(W0prev*beta_ch_bayes)
       eta_prev[hz]=eta0_prev[hz]

    } else {
        #W0prev=matrix(cos(2*pi*(tprev+1)/52), nrow=1,ncol=1)
        W0prev=matrix(1, nrow=1,ncol=1)
        eta0_prev[hz]=sum(W0prev*beta_ch_bayes)
        eta_prev[hz]=eta0_prev[hz]
    }  #end if

    W1prev=matrix(0,nrow=1,ncol=p)
    if (p>0){
       for(iar in 1:p){
           if ((tprev-iar+1)>length(data)){
               W1prev[1,iar]=log(yobs[(tprev-iar+1)]) #log(yprev[(tprev-iar+1)]) #
           }
           else{
               W1prev[1,iar]=log(yobs[(tprev-iar+1)])
            }
        }  # end for

    eta1_prev[hz]=sum(W1prev*phi_ch_bayes)
    eta_prev[hz]=eta_prev[hz]+eta1_prev[hz]
    } # end if

    W2prev=matrix(0,nrow=1,ncol=q)
    if (q>0){
       for(ima in 1:q){
           W2prev[1,ima]=resprev[(tprev-ima+1)]
       }
       eta2_prev[hz]=sum(W2prev*alpha_ch_bayes)
       eta_prev[hz]=eta_prev[hz]+eta2_prev[hz]
    } # end if


   #### Mean forecast ######
 
   mu_prev[(tprev+1)]=exp(eta_prev[hz])
   yprev[(tprev+1)]=mu_prev[(tprev+1)]

   if (ps_name=="COM.Poisson") {
      logZ=logZ_c(log(mu_prev[(tprev+1)]), nu_ch_bayes, summax=100)
      yprev[(tprev+1)]= comp_means(mu_prev[(tprev+1)], nu_ch_bayes, logZ, summax = 100) 
   }

   if (ps_name=="COM.Poisson2") {
      yprev[(tprev+1)]= max(0,(mu_prev[(tprev+1)]+(1-nu_ch_bayes)/(2*nu_ch_bayes))) 
   }

 
   #wt_prev[hz]=exp(gamma_ch_bayes[1]+gamma_ch_bayes[2]*log(mu_prev[tprev]))/(1+exp(gamma_ch_bayes[1]+gamma_ch_bayes[2]*log(mu_prev[tprev])))

   if (h>0){
      y_w_prev=matrix(c(0),nrow=1, ncol=h)
      for (jw in 1:h){
          y_w_prev[1,jw]= log(mu_prev[tprev+1-jw])   #Res[(r+iw-jw)] #data[(r+iw-jw)]
      }
      Xw_prev=cbind(1,y_w_prev)
      } else {Xw_prev=matrix(c(1),nrow=1, ncol=1) }

   wt_prev[hz]=exp(Xw_prev%*%t(t(gamma_ch_bayes)))/(1+exp(Xw_prev%*%t(t(gamma_ch_bayes))))

   if(any(ps_name==Lista)==T){
     p_prev[hz]=wt_prev[hz]/(1-dkmPS(0,0,1,mu_prev[tprev+1],1))
   }
   if(any(ps_name==Lista)==F){
     nu_ch_bayes=theta_ch_bayes[(m+1+p+q+el+1+h+1)]
     p_prev[hz]=wt_prev[hz]/(1-dkmPS(0,0,1,mu_prev[tprev+1],nu_ch_bayes))
   }

   yprev_zmps[(tprev+1)]=p_prev[hz]*yprev[(tprev+1)]


   #if((tprev+1)>(length(y)+18)){
   #     yobs[(tprev+1)]=yprev_zmps[(tprev+1)]
   #     }
   resprev[(tprev+1)]=log(mu_prev[(tprev+1)])-eta_prev[hz]

} # end for

### IC forecast #####

Iy_prev=rep(0,length(yprev))
Iy_prev[yprev==0]=1
LB=c()
UB=c()
MD=c()

if(any(ps_name==Lista)==T){

   for (hz in 1:hprev){
        S=0
        MD[hz]=-1
        LB[hz]=-1
        UB[hz]=-1
        for(ICy in 0:(10*max(y))){
           S=S+dkmPS(ICy,0,p_prev[hz],mu_prev[tempo_prev[hz]],1)
           if ((S>0.500) && (MD[hz]==-1)){MD[hz]=ICy }
           if ((S>0.025) && (LB[hz]==-1)){LB[hz]=ICy } 
           if ((S>0.975) && (UB[hz]==-1)){UB[hz]=ICy }
        }
    }
}

if(any(ps_name==Lista)==F){

   nu_ch_bayes=theta_ch_bayes[(m+1+p+q+el+1+h+1)]
   for (hz in 1:hprev){
        S=0
        MD[hz]=-1
        LB[hz]=-1
        UB[hz]=-1
        for(ICy in 0:(10*max(y))){
           S=S+dkmPS(ICy,0,p_prev[hz],mu_prev[tempo_prev[hz]],nu_ch_bayes)
           if((S>0.500) && (MD[hz]==-1)){MD[hz]=ICy }
           if((S>0.025) && (LB[hz]==-1)){LB[hz]=ICy } 
           if((S>0.975) && (UB[hz]==-1)){UB[hz]=ICy }
        }
   }
}



t_prev_error=(length(data)+1):(length(data)+hprev)
yobs_prev=yobs
yobs[yobs==0.5]=0

# MSE
MSE=(yobs[t_prev_error]-yprev_zmps[t_prev_error])^2
RMSE=MSE

# MAE
MAE=abs(yobs[t_prev_error]-yprev_zmps[t_prev_error])


# MAEM
MAEM=abs(yobs[t_prev_error]-MD)


# MAPE
MAPE=100*(abs((yobs_prev[t_prev_error]-yprev_zmps[t_prev_error])/yobs_prev[t_prev_error]))

# MAAPE
MAAPE=100*(atan(abs((yobs_prev[t_prev_error]-yprev_zmps[t_prev_error])/yobs_prev[t_prev_error])))


Error=cbind(RMSE,MAE,MAEM,MAPE,MAAPE)
Mean_Error= apply(Error,2,mean)
Forecst_error=c(sqrt(Mean_Error[1]),Mean_Error[2:5] )

Forecst_error 


#-------------- Graphics - forecast -----------------------------#

yobs[yobs==0.5]=0
x11()
plot(yobs[(length(data)+1):(length(yobs))],col=1,lwd=1,pch=8,
     ylim=c(0, max(UB,yobs[(length(data)+1):(length(yobs))])),
     xlim=c(1,length(tempo_prev)), xlab='Epidemiological weeks', ylab='Event Number (Deaths)')
lines(yprev_zmps[tempo_prev],col='blue',type="b",pch=24,lty=1,lwd=2)
lines(MD,col="green3",,type="b",pch=21,lty=3,lwd=2)
lines(LB,col="red",lty=2,lwd=2)
lines(UB,col="red",lty=2,lwd=2)
#legend('topright', legend = c("Forecast", "CI (95%)", "Data"),pch=c(8,NA,NA,24),lty=c(NA,2,1,NA),
#        col=c("black","red","black","blue"),cex=1,border=c(NA,NA,NA,NA),fill = c(NA,NA,NA,NA),lwd=c(1,2,2,2))
legend('topleft', legend = c( "Data","Forecast", "Median", "CI (95%)"),pch=c(8,24,21,NA),lty=c(NA,1,1,2),
        col=c("black","blue","green3","red"),cex=1,border=c(NA,NA,NA),fill = c(NA,NA,NA),lwd=c(1,2,2))


#-------------- Graphics- flu -----------------------------#

#ind=c(2,3,4,5,6,7,9,10,11,12)
#flu=matrix(yobs[1:(length(yobs)-2)],nrow=12,byrow=T)
#flu_mean=cbind(apply(flu[ind,],2,mean))

#x11()
##plot(flu_mean)
#plot(yobs[(length(data)+1):(length(yobs))],col=1,lwd=1,pch=8,ylim=c(0, max(UB)),
#     xlim=c(1,52), xlab='Epidemiological weeks', ylab='Number of Deaths')
#lines(yprev_zmps[tempo_prev],col='blue',type="b",pch=24,lty=1,lwd=2)
#lines(LB,col="red",lty=2,lwd=2)
#lines(UB,col="red",lty=2,lwd=2)
#legend('topright', legend = c("Forecast", "CI (95%)", "Data"),pch=c(8,NA,NA,24),lty=c(NA,2,1,NA),
#        col=c("black","red","black","blue"),cex=1,border=c(NA,NA,NA,NA),fill = c(NA,NA,NA,NA),lwd=c(1,2,2,2))
#legend('topright', legend = c( "Data","Forecast", "CI (95%)"),pch=c(8,24,NA),lty=c(NA,1,2),
#        col=c("black","blue","red"),cex=1,border=c(NA,NA,NA),fill = c(NA,NA,NA),lwd=c(1,2,2))


#x11()
#plot(yprev_zmps[tempo_prev],col=1,lwd=2,type='l',lty=1,ylim=c(0, max(flu[ind,])),
#     xlim=c(1,52), xlab='Epidemiological weeks', ylab='Number of Deaths')
#lines(LB,col="red",lty=2,lwd=3)
#lines(UB,col="red",lty=2,lwd=3)
#for(i in ind){
#lines(flu[i,],col=1,lwd=1,lty=2)
#}
#legend('topright', legend = c( "Data","Forecast", "CI (95%)"),pch=c(NA,NA,NA),lty=c(2,1,2),
#        col=c("black","black","red"),cex=1,border=c(NA,NA,NA),fill = c(NA,NA,NA),lwd=c(1,2,3))


#save.image(file = paste('ZIBN-GARMA30.Rdata'))


#load(file = paste('ZIBN-GARMA30.Rdata'))



