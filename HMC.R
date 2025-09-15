
# Hamiltonian MCMC

HMC = function(U, grad_U, epsilon, L, sigma, current_q){
     q = current_q
     M=sigma^2
     p = matrix(rnorm(length(q),0,sigma), nrow=nrow(q),ncol=1) # independent standard normal variates
     current_p = p

#    -------------------------------------------
#    Stochastic Gradient Hamiltonian Monte Carlo
#    -------------------------------------------
     alpha=0.10
#    ---------------

# Make a half step for momentum at the beginning

     zeta=matrix(0, nrow=nrow(q),ncol=1) 
     if(alpha>0){
       zeta=matrix(rnorm(length(q),0,sqrt(2*alpha)), nrow=nrow(q),ncol=1) 
     }
     p = (1-alpha)*p + epsilon*grad_U(q)/2+zeta

# Alternate full steps for position and momentum
    for (i in 1:L)
       {
 
       # Make a full step for the position

       q = q + epsilon*p/M
       
       # Make a full step for the momentum, except at end of trajectory

       # If q[i] is constrained, repeat the following until q_temp[i] 
       # satisfies all constraints:

       # a) If q[i] has an upper constraint U[i], and q_tmp[i] > U[i]
       #    Let q_temp[i] = U[i] - (q_temp[i] - U[i])     
       # b) If q[i] has a lower constraint L[i], and q_temp[i] < L[i]
       #    Let q_temp[i] = L[i] + (L[i] - q_temp[i]) 

       if(any(ps_name==Lista)==F){
         k_phi=length(q)
         LB=0.0
         if(q[k_phi]<LB)
           { q[k_phi] = LB + (LB - q[k_phi])
             p[k_phi] = -p[k_phi]
           }
       }

       zeta=matrix(0, nrow=nrow(q),ncol=1) 
       if(alpha>0){ 
         zeta=matrix(rnorm(length(q),0,sqrt(2*alpha)), nrow=nrow(q),ncol=1) 
       }
       if (i!=L) p = (1-alpha)*p + epsilon*grad_U(q)+zeta
 
       }

# Make a half step for momentum at the end.

       p = (1-alpha)*p + epsilon*grad_U(q)/2 + zeta
 

# Negate momentum at end of trajectory to make the proposal symmetric
       p = -p


# Evaluate potential and kinetic energies at start and end of trajectory

  if(alpha==0){

       current_U = U(current_q)
       current_K = sum((current_p^2)/(2*M))
       proposed_U = U(q)
       proposed_K = sum((p^2)/(2*M))

# Accept or reject the state at end of trajectory, returning either
# the position at the end of the trajectory or the initial position

      if (runif(1) < exp(current_U-proposed_U+current_K-proposed_K))
         {
         return (q) # accept
         }
      else
         {
         return (current_q) # reject
         }
     }
  else
     {
     return (q) # accept no M-H step
     }

}
