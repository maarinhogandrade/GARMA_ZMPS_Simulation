#################################################
#      ZMPS-GARMA - SERIES FUNCTIONS            #
#################################################


############## Log-Likelihood  #####################

Logvero_kZMPS_GARMA = function(param){

k=0
name=ps_name

#    param_mu=matrix(c(param[1:(nrow(param)-(el+h+1)),1]),nrow=m+p+q+1,ncol=1)  
#    param_wt=matrix(c(param[(m+p+q+2):nrow(param),1]),nrow=el+h+1,ncol=1)

    mu_t= exp(GARMA_mu(param))

    wt=hurdle_wt(param)

if (any(name==Lista)) {
       if (max(wt)<1){
           log_vero1=sum(Iy*log(1-wt)+(1-Iy)*log(wt))
       } else {log_vero1=0}
       log_vero2=sum((log(a(y)*(g(mu_t)^y))-log(f(mu_t)-a(k)))*(1-Iy)) 
       log_vero=log_vero1+log_vero2
      }
else {
       phi=param[m+p+q+1+el+h+1+1]
       if (max(wt)<1){
          log_vero1=sum(Iy*log(1-wt)+(1-Iy)*log(wt))
       } else {log_vero1=0}
       log_vero2=sum((log(a(y,phi)*(g(mu_t,phi)^y))-log(f(mu_t,phi)-a(k,phi)))*(1-Iy))
       log_vero=log_vero1+log_vero2
   } 
  return(log_vero)
}


############## Score Fuction - Gradient  #####################

U_kZMPS_GARMA = function(param){

k=0
name=ps_name

#    param_mu=matrix(c(param[1:(nrow(param)-(el+h+1)),1]),nrow=m+p+q+1,ncol=1)  
#    param_wt=matrix(c(param[(m+p+q+2):nrow(param),1]),nrow=el+h+1,ncol=1)

    mu_t= exp(GARMA_mu(param))

    wt=hurdle_wt(param)

    if (any(name==Lista)) {
 
        U_w=t(Xw)%*%((1-Iy)-wt)

        U_mu= t(X)%*%((1-Iy)*((y*(dg_mu(mu_t)/g(mu_t))-df_mu(mu_t)/(f(mu_t)-a(k)))*mu_t))
  
        Grad_U=rbind(U_mu,U_w)
    }
    else {

    phi=param[m+p+q+1+el+h+1+1]
    
    U_w=t(Xw)%*%((1-Iy)-wt)

    U_mu= t(X)%*%((1-Iy)*((y*(dg_mu(mu_t,phi)/g(mu_t,phi))-df_mu(mu_t,phi)/(f(mu_t,phi)-a(k,phi)))*mu_t))
   
    U_phi=sum((1-Iy)*(da_phi(y,phi)/a(y,phi)+y*(dg_phi(mu_t,phi)/g(mu_t,phi))-
              (df_phi(mu_t,phi)-da_phi(k,phi))/(f(mu_t,phi)-a(k,phi))))

    Grad_U=rbind(U_mu,U_w,c(U_phi))
   }
   return(Grad_U)
}


#############  Log Prior #########################

# Prior distribution

Logprior <- function(param){

  name=ps_name

  Lista=c("Poisson", "Binomial", "Geometric")   # uniparametric

  if (any(name==Lista)) {

      Logprior.param = sum(dnorm(param, mean=mean.hiper.par, sd=sd.hiper.par, log = T))

       }
  else {

      par.prior=param[1:(m+p+q+1+el+h+1)]
      log.par.phi=log(param[m+p+q+1+el+h+1+1])
  
      # prior param
      prior.mean=mean.hiper.par[1:(m+p+q+1+el+h+1)]
      prior.sd=sd.hiper.par[1:(m+p+q+1+el+h+1)]
      
      # prior phi
      mean.phi=mean.hiper.par[m+p+q+1+el+h+1+1]
      sd.phi=sd.hiper.par[m+p+q+1+el+h+1+1]
 
      #prior.mean.phi=log(mean.hiper.par[m+p+q+1+el+h+1+1])
      mean.phi.prior=log((mean.phi^2)/sqrt(mean.phi^2+sd.phi^2))
      #prior.sd.phi=sd.hiper.par[m+p+q+1+el+h+1+1]
      sd.phi.prior=sqrt(log(1+sd.phi^2/mean.phi^2))

      Logprior.param = sum(dnorm(par.prior, mean=prior.mean, sd=prior.sd, log = T))+
                       dnorm(log.par.phi, mean=mean.phi.prior, sd=sd.phi.prior, log = T)-log.par.phi
  }

return(Logprior.param)
}

############# Grad-Log-Prior #########################

# Gradient Log-Prior distribution

GradLogprior <- function(param){

  name=ps_name

  Lista=c("Poisson", "Binomial", "Geometric")   # uniparametric

  par.prior=param[1:(m+p+q+1+el+h+1)]

  if (any(name==Lista)) {

       GradLogprior.param = -(par.prior-mean.hiper.par)/sd.hiper.par^2

       GradLogprior_kZMPS = matrix(c(GradLogprior.param), nrow=(m+p+q+1+el+h+1), ncol=1) 

      }
  else{
      par.phi=param[m+p+q+1+el+h+1+1]
   
      GradLogprio.phi = c(0)

      if(par.phi>0){
         log.par.phi=log(par.phi)
         #mean.phi.prior= log(mean.hiper.par[m+p+q+1+el+h+1+1])
         #sd.phi.prior=sd.hiper.par[m+p+q++1+el+h+1+1] 

         mean.phi=mean.hiper.par[m+p+q+1+el+h+1+1]
         sd.phi=sd.hiper.par[m+p+q+1+el+h+1+1]
 
         mean.phi.prior=log((mean.phi^2)/sqrt(mean.phi^2+sd.phi^2))
         sd.phi.prior=sqrt(log(1+sd.phi^2/mean.phi^2))

         GradLogprio.phi = -(1/par.phi)-(log.par.phi-mean.phi.prior)/sd.phi.prior^2     
      }
      GradLogprior.param = -(par.prior-mean.hiper.par[1:(m+p+q+1+el+h+1)])/(sd.hiper.par[1:(m+p+q+1+el+h+1)])^2

      GradLogprior_kZMPS = matrix(c(GradLogprior.param, GradLogprio.phi), nrow=(m+p+q+1+el+h+1+1),ncol=1)
  }

return(GradLogprior_kZMPS)
}

############ Grad Log Posterior #######################

GradLogposterior <- function(param){

GradLogposterior_kZMPS = (U_kZMPS_GARMA(param) + GradLogprior(param))

return (GradLogposterior_kZMPS)
}


############ Log-Posterior #######################

Logposterior <- function(param){

Logposterior_kZMPS= (Logvero_kZMPS_GARMA(param) + Logprior(param))

return (Logposterior_kZMPS)
}


######## Models  ##########


# Functions: linear predictor (mu_t) for GARMA(p,q)

GARMA_mu=function(param){

   WRes=matrix(0, nrow=1,ncol=q)
   param_eta=matrix(c(param[1:(m+p+q+1)]),nrow=m+p+q+1,ncol=1)
   param_gar=matrix(c(param[1:(m+p+1)]),nrow=m+p+1,ncol=1)
   W01=X[,1:(m+p+1)]
  
   if (q>0){
      theta=matrix(c(param[(m+p+2):(m+p+q+1)]),nrow=q,ncol=1)
      Log_mu_GAR=W01%*%param_gar
      Res=matrix(0,nrow=(r+length(y_tmp)),ncol=1)
      for (i in (r+1):length(Res)){
          for (j in 1:q){
              WRes[1,j]=Res[(i-j)]
          }
          Res[i,1]=log(y_tmp[i-r])-Log_mu_GAR[i-r]-WRes%*%theta
      }
      ZRes=matrix(Res[(r+1):length(Res),1],nrow=(length(Res)-r), ncol=1)
      W2=matrix(0,ncol=q,nrow=length(y_tmp))

      for (i in 1:length(y_tmp)){
          for (j in 1:q){
              W2[i,j]=Res[(r+i-j),1]
          }
      }    
 
     X=cbind(W01,W2)
   }

   Log_mu_garma=X%*%param_eta

return(Log_mu_garma)
}


# Function: wt

hurdle_wt=function(param){
    
   # param_mu=matrix(c(param[1:(nrow(param)-(el+h+1)),1]),nrow=m+p+q+1,ncol=1)  
    param_w=matrix(c(param[(m+p+q+2):(m+p+q+1+el+h+1),1]),nrow=el+h+1,ncol=1)

   # theta=matrix(c(param[1:(m+p+q+1)]),nrow=m+p+q+1,ncol=1)
   # phi0=matrix(c(param[1:(m+p+1)]),nrow=m+p+1,ncol=1)
   # W01=X[,1:(m+p+1)]
  


   # mu_GAR=W01%*%phi0
   # Res=rbind(matrix(c(rep(0,r)),nrow=r,ncol=1),log(y_tmp)-mu_GAR)
   # ZRes=matrix(Res[(r+1):length(Res),1],nrow=(length(Res)-r), ncol=1)
   

  #  yc=rbind(t(t(c(rep(0,r)))),y)
  #  Xw=cbind(vt,yc[r:(length(yc)-1)])
     eta_t=GARMA_mu(param)
     mu_t=exp(GARMA_mu(param))

     if (h>0){
        y_w=matrix(c(rep(0,length(y))),nrow=length(y), ncol=h)
        mu_w=rbind(matrix(c(rep(log(const),r)),nrow=r,ncol=1),eta_t)

 
        for (iw in 1:length(y)){
            for (jw in 1:h){
                y_w[iw,jw]= mu_w[(r+iw-jw)]   #Res[(r+iw-jw)] #data[(r+iw-jw)]
            }
         }
         Xw=cbind(vt,y_w)
      }
      else { Xw=vt }

      fun_wt=exp(Xw%*%param_w)/(1+exp(Xw%*%param_w))

return(fun_wt)

}

# Function: Mean of PS (mu_y)

GARMA_mean=function(param){

name=ps_name

mu_t=exp(GARMA_mu(param))
MU_Y=mu_t

if (name=="COM.Poisson") {
    phi=param[m+p+q+1+el+h+1+1]
    for (i in 1:length(mu_t)){ 
        logZ=logZ_c(log(mu_t[i]), phi, summax=100)
        MU_Y[i]= comp_means(mu_t[i], phi, logZ, summax = 100)
    }
}

if (name=="COM.Poisson2") {
    phi=param[m+p+q+1+el+h+1+1]
    MU_Y= mu_t-(phi-1)/(2*phi)
}

return(MU_Y)

}


# Function:  Variance

GARMA_sig=function(param){

name=ps_name

  mu_t=exp(GARMA_mu(param))
  VAR_Y=c()

  if (any(name==Lista)) {
      VAR_Y=g(mu_t)/dg_mu(mu_t)
  }
  else {
      phi=param[m+p+q+1+el+h+1+1]
      if (name=="COM.Poisson"){

         # COM.Poisson: var_y=g(mu_t,phi)/dg_mu(mu_t,phi)*(dmu_y)

         for (i in 1:length(mu_t)){ 
             logZ=logZ_c(log(mu_t[i]), phi, summax=100)
             VAR_Y[i]=comp_variances(mu_t[i], phi, logZ, summax = 1000)
          }
      }
      if (name=="COM.Poisson2"){
            VAR_Y= mu_t/phi
      }
      else{
         VAR_Y=g(mu_t,phi)/dg_mu(mu_t,phi)
      }
  }

return(VAR_Y)

}


################ kPS-Probability Mass Function #####################

dkmPS=function(y,k,p,mu,phi){

k=0
name=ps_name

kMPS=c()
Iy=rep(0,length(y))
Iy[y==k]=1

if(any(ps_name==Lista)==T){
       p_max= 1/(1-((a(k)*((g(mu))^k))/f(mu)))

       if(p_max-p<0){
         cat("ERRO:Para esse valor de mu, p <=", p_max)
         break
       }

      kMPS=(1-p)*Iy+p*((a(y)*(g(mu)^y))/f(mu))
}
else {

      p_max= 1/(1-((a(k,phi)*((g(mu,phi))^k))/f(mu,phi)))

      if(p_max-p<0){
         cat("ERRO:Para esse valor de mu, p <=", p_max)
         break
       }

      kMPS=(1-p)*Iy+p*((a(y,phi)*(g(mu,phi)^y))/f(mu,phi))
}

return(kMPS)

}


################ Log-vero #####################

Log_L <- function(param){
     
       LogL=-Logvero_kZMPS_GARMA(param)

return(LogL)
}



################ Log-CPO #####################


Criterion_LogCPO=function(theta_bayes){

k=0
name=ps_name
  LogfCPO = matrix(c(0),nrow=nrow(y), ncol=1)
  LogfVAR = matrix(c(0),nrow=nrow(y), ncol=1)
  M_CR    = matrix(c(0), nrow=nrow(y), ncol=nrow(theta_bayes))

  theta_param=matrix(nrow=ncol(theta_bayes),ncol=1)

  for (j in 1:nrow(theta_bayes)){

     theta_param[,1]=theta_bayes[j,]

     mu_t= exp(GARMA_mu(theta_param))

     wt=hurdle_wt(theta_param)

     if (any(name==Lista)) {
        if (max(wt)<1){
            log_vero1=(Iy*log(1-wt)+(1-Iy)*log(wt))
        } else {log_vero1=0}
 
        log_vero2=((log(a(y)*(g(mu_t)^y))-log(f(mu_t)-a(k)))*(1-Iy)) 
 
        M_CR[,j]=exp(log_vero1+log_vero2)
     }
     else {
        phi=theta_param[m+p+q+1+el+h+1+1]
        if (max(wt)<1){
           log_vero1=(Iy*log(1-wt)+(1-Iy)*log(wt))
        } else {log_vero1=0}
 
           log_vero2=((log(a(y,phi)*(g(mu_t,phi)^y))-log(f(mu_t,phi)-a(k,phi)))*(1-Iy)) 
 
        M_CR[,j]=exp(log_vero1+log_vero2)
     } 

  }
  
  LogfCPO=log(cbind(apply(M_CR,1,mean)))
  LogfVAR=cbind(apply(log(M_CR),1,var))

  CR_LogCPO= -sum(LogfCPO)

  CR_WAIC= -2*(sum(LogfCPO)-sum(LogfVAR))

return(c(CR_LogCPO,CR_WAIC))

}



Criterion_DIC=function(theta_bayes){

D=c()

theta_param=matrix(nrow=ncol(theta_bayes),ncol=1)

for (i in 1:nrow(theta_bayes)){

    theta_param[,1]=theta_bayes[i,]

    # mu_t= exp(GARMA_mu(theta_param))

    # wt=hurdle_wt(theta_param)


    # D(theta)=-2*Log-vero(theta)

    D[i]=-2*Logvero_kZMPS_GARMA(theta_param)
}

D_theta_bar =-2*Logvero_kZMPS_GARMA(theta_ch_bayes)


##################################################################
#  D=-2*log_verossimilhança(theta|y)
#
#  pD= mean(D)-D_theta_bar or pD= 0.5* var(D)
#
#  CR_DIC = mean(D) + pD    
#
#  CR_DIC = D_theta_bar + 2*pD ==> CR_DIC = 2*mean(D)-D_theta_bar 
###################################################################
   
  pD= mean(D)-D_theta_bar

  CR_DIC = D_theta_bar + 2*pD 

  #CR_DIC=mean(D)+0.5*var(D)

  return(CR_DIC)

}

Criterion_WAIC=function(theta_bayes){

  logfCPO=c()

  theta_param=matrix(nrow=ncol(theta_bayes),ncol=1)

  pWAIC=c()

  for (j in 1:nrow(theta_bayes)){

    theta_param[,1]=theta_bayes[j,]

    logfCPO[j]=-Logvero_kZMPS_GARMA(theta_param)

   }


   LppdWAIC=mean(logfCPO)

   pWAIC=var(logfCPO)

   CR_WAIC=-2*(LppdWAIC-pWAIC)

  return(CR_WAIC)

}


################ BIC - Criterion #####################

Bay_Inf_Criterion <- function(param){
     
      k_param=length(param)
      nobs=length(y)

      log.likelihood = Logvero_kZMPS_GARMA(param)
      
      BIC=k_param*log(nobs)-2*log.likelihood

return(BIC)
}


################ EBIC - Criterion #####################


E_Bay_Inf_Criterion <- function(theta_bayes){

D=c()
EBIC=c()

theta_param=matrix(nrow=ncol(theta_bayes),ncol=1)

for (i in 1:nrow(theta_bayes)){

    theta_param[,1]=theta_bayes[i,]


# D(theta)=-2*Log-vero(theta)

    D[i]=-2*Logvero_kZMPS_GARMA(theta_param)
}

#  CR_EBIC=-2*mean(Logvero_kZMPS_GARMA)+length(theta)*log(length(y))

  CR_EBIC=mean(D)+length(theta_param)*log(length(y))

return(CR_EBIC)
}


######## Metropolis algorithm ################

proposalfunction <- function(param){

   proposal.mean=c(startvalue[1:(length(param)-2)],
                  log(startvalue[(length(param)-1)]),
                  log(startvalue[length(param)]/(1-startvalue[length(param)])))

  #  proposal.mean=c(param[1:(length(param)-2)],
  #                 log(param[(length(param)-1)]),
  #                 log(param[length(param)]/(1-param[length(param)])))



   proposal.par=rnorm(length(param),mean = proposal.mean, sd= sd.proposal)

   proposal.theta=proposal.par[1:(length(param)-2)]

   proposal.alpha=c(exp( proposal.par[(length(param)-1)] ), 
                    exp(proposal.par[length(param)])/(1+exp(proposal.par[length(param)])))

return(c(proposal.theta,proposal.alpha))
}

run_metropolis_MCMC <- function(startvalue, iterations){
chain = array(dim = c(iterations+1,length(startvalue)))
chain[1,] = startvalue

for (i in 1:iterations){
    proposal = proposalfunction(chain[i,])

    probab = exp(Logposterior(proposal) - Logposterior(chain[i,]))

    if(runif(1) < probab){
       chain[i+1,] = proposal
       }
		else{
       	chain[i+1,] = chain[i,]
       	}
}
return(chain)
}

###### COM-Poisson functions #####################

Sc <- function(mu,phi,summax){
        
       S_muphi=c(0)
       for (s in 0:(summax-1)){
           S_muphi=S_muphi+(mu^s/gamma(s+1))^phi
       }

return(S_muphi)
}


Zc <- function(mu,phi,summax){
        
       Z_muphi=c(0)
       for (s in 0:(summax-1)){
           Z_muphi=Z_muphi+mu^s/(gamma(s+1))^phi
       }

return(Z_muphi)
}


Sc0 <- function(mu,phi,summax){

# function f
        
       termlim <- 1e-6
       sum <- term <- rep(0, length(mu))
       for (s in 1:(summax)){
           term <- exp((s-1)*phi*log(mu)-phi*lgamma(s))
           if (s > 3) {
               not.converge.ind <- which(term/sum >= termlim)
               if (length(not.converge.ind) == 0) {
               break
               }
           }
         sum <- sum + term
       }
 
return(sum)

}


Sc1 <- function(mu,phi,summax){

# derivada f_phi
        
       termlim <- 1e-6
       sum1 <- term <- rep(0, length(mu))
       for (s in 1:(summax)){
           term <- exp((s-1)*phi*log(mu)-phi*lgamma(s))*((s-1)*log(mu)-lgamma(s))
           if (s > 3) {
               not.converge.ind <- which(term/sum1 >= termlim)
               if (length(not.converge.ind) == 0) {
               break
               }
           }
         sum1 <- sum1 + term
       }

return(sum1)

}

Sc2 <- function(mu,phi,summax){

# derivada f_mu
      
       termlim <- 1e-6
       sum2 <- term <- rep(0, length(mu))
       for (s in 1:(summax)){
           term <- exp(log(s)+s*phi*log(mu)-phi*lgamma(s))
           if (s > 3) {
               not.converge.ind <- which(term/sum2 >= termlim)
               if (length(not.converge.ind) == 0) {
               break
               }
           }
         sum2 <- sum2 + term
       }

return(sum2)
}


Sc3 <- function(mu,phi,summax){
  
# derivada f_phiphi
       
       termlim <- 1e-6
       sum3 <- term <- rep(0, length(mu))
       for (s in 1:(summax)){
           term <- (exp((s-1)*phi*log(mu)-phi*lgamma(s)))*(s*log(mu)-lgamma(s))^2
           if (s > 3) {
               not.converge.ind <- which(term/sum3 >= termlim)
               if (length(not.converge.ind) == 0) {
               break
               }
           }
         sum3 <- sum3 + term
       }

return(sum3)

}


Sc4 <- function(mu,phi,summax){

# derivada f_muphi

       termlim <- 1e-6
       sum4 <- term <- rep(0, length(mu))
       for (s in 1:(summax)){
           term <- (exp(log(s)+(s*phi-1)*log(mu)-phi*lgamma(s)))*(1+phi*s*log(mu)-phi*lgamma(s))
           if (s > 3) {
               not.converge.ind <- which(term/sum4 >= termlim)
               if (length(not.converge.ind) == 0) {
               break
               }
           }
         sum4 <- sum4 + term
       }

return(sum4)

}






