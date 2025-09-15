########################### DISTRIBUITION POWER SERIES k-MODIFIED  ############################ 


################ kMPS-Probability Mass Function #####################

dkMPS=function(y,k,p,mu,phi){

 k=0
 name=ps_name
 Lista=c("Poisson", "Binomial", "Geometric")   # uniparametric

 kMPS=c()
 Iy=rep(0,length(y))
 Iy[y==k]=1

 if(any(ps_name==Lista)==T){
        p_max= 1/(1-((a(k)*((g(mu))^k))/f(mu)))

        if((p_max-p<0) & (p!=1)){
          cat("ERROR:For this value of mu, p <=", p_max)
          break
        }

        kMPS=(1-p)*Iy+p*((a(y)*(g(mu)^y))/f(mu))
 }
 else {

       p_max= 1/(1-((a(k,phi)*((g(mu,phi))^k))/f(mu,phi)))

       if((p_max-p<0) & (p!=1)){
          cat("ERROR:For this value of mu, p <=", p_max)
          break
       }

       kMPS=(1-p)*Iy+p*((a(y,phi)*(g(mu,phi)^y))/f(mu,phi))
 }

 return(kMPS)

}



# Cumulative Distribution Function

pkMPS=function(y,k,p,mu,phi){

 k=0
 name=ps_name
 Lista=c("Poisson", "Binomial", "Geometric")   # uniparametric

 kMPS=c()
 Iy=rep(0,length(y))
 Iy[y==k]=1

 if(any(ps_name==Lista)==T){
     p_max= 1/(1-((a(k)*((g(mu))^k))/f(mu)))

     if((p_max-p<0) & (p!=1)){
     cat("ERROR:For this value of mu, p <=", p_max)
     break
     }

     FDAy=c()
     i=0

     while(i<length(y)){
       i=i+1
       yi=0:y[i]
       Iyi=rep(0,length(yi))
       Iyi[yi==k]=1
       FDAy[i]=sum((1-p)*Iyi+p*((a(yi)*(g(mu)^yi))/(f(mu))))
     }
 }
 else{
    
     p_max= 1/(1-((a(k,phi)*((g(mu,phi))^k))/f(mu,phi)))

     if((p_max-p<0) & (p!=1)){
     cat("ERROR:For this value of mu, p <=", p_max)
     break
     }

     FDAy=c()
     i=0

     while(i<length(y)){
       i=i+1
       yi=0:y[i]
       Iyi=rep(0,length(yi))
       Iyi[yi==k]=1
       FDAy[i]=sum((1-p)*Iyi+p*((a(yi,phi)*(g(mu,phi)^yi))/(f(mu,phi))))
     }
 }
 return(FDAy)
}       



# Random Number Generator         

rkMPS=function(m,k,p,mu,phi){

 k=0
 name=ps_name
 Lista=c("Poisson", "Binomial", "Geometric")   # uniparametric

 kMPS=c()
 Iy=rep(0,m)
 #Iy[y==k]=1

 if(any(ps_name==Lista)==T){
    p_max= 1/(1-((a(k)*((g(mu))^k))/f(mu)))

    if((p_max-p<0) & (p!=1)){
       cat("ERROR:For this value of mu, p <", p_max)
       break
    }

          
    y=0
    Iy=0
    Iy[y==k]=1
    p0=(1-p)*Iy+p*((a(y)*((g(mu))^y))/f(mu))

    for (i in 1:m){
         y=0
         u=runif(1)

         if(u<=p0){  
           kMPS[i]=y
         }
         else{      
           Fy=p0        
  
           while(u>Fy){
                 y=y+1
	           Iy=0
                 Iy[y==k]=1
                 py=(1-p)*Iy+p*((a(y)*((g(mu))^y))/f(mu))	
                                
                 Fy=Fy+py
            }
         }
     }           
     kMPS[i]=y     
 }
 else{
    p_max= 1/(1-((a(k,phi)*((g(mu,phi))^k))/f(mu,phi)))

    if((p_max-p<0) & (p!=1)){
       cat("ERROR:For this value of mu, p <", p_max)
       break
    }

          
    y=0
    Iy=0
    Iy[y==k]=1
    p0=(1-p)*Iy+p*((a(y,phi)*((g(mu,phi))^y))/f(mu,phi))

    for (i in 1:m){
         y=0
         u=runif(1)
 
         if(u<=p0){  
           kMPS[i]=y
         }

         else{      
           Fy=p0        
  
           while(u>Fy){
                 y=y+1
	           Iy=0
                 Iy[y==k]=1
                 py=(1-p)*Iy+p*((a(y,phi)*((g(mu,phi))^y))/f(mu,phi))	
                                
                 Fy=Fy+py
            }
         }
         kMPS[i]=y     
    }
 }
        
return(kMPS)
}  





 