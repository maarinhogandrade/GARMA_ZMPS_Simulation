
##########################################
# Stochastic Gradient Langevin Dynamics
##########################################

SGLD = function(U, grad_U, epsilon, L, sigma, current_q){
     q = current_q
     p = matrix(rnorm(length(q),0,sqrt(epsilon)), nrow=nrow(q),ncol=1) # independent standard normal variates
     current_p = p

     for (i in 1:L){

         q = q +(epsilon/2)*grad_U(q)+p
         p = matrix(rnorm(length(q),0,sqrt(epsilon)), nrow=nrow(q),ncol=1) # independent standard normal variates

     }

# Accept or reject the state at end of trajectory, returning either
# the position at the end of the trajectory or the initial position

       current_U = U(current_q)
       current_K = sum((current_p/epsilon)^2)/2
       proposed_U = U(q)
       proposed_K = sum((p/epsilon)^2)/2

      if (runif(1) < exp(current_U-proposed_U+current_K-proposed_K))
         {
         return (q) # accept
         }
      else
         {
         return (current_q) # reject
         }
       }

