js.simul <- function(phi1, phi2, p1, p2, psi1, psi2, N, n.occasions, n.states){
  PHI <- array(c(rep(phi1, (n.occasions-1) * N), rep(phi2, (n.occasions-1) * N)), 
               dim = c(N, n.occasions-1, 2))
  P   <- array(c(rep(p1, n.occasions * N), rep(p2, (n.occasions * N))),
               dim = c(N, n.occasions, 2))
  PSI <- array(c(rep(psi1, (n.occasions-1) * N), rep(psi2, (n.occasions-1) * N)),
               dim = c(N, n.occasions-1, 2))
  
  
  
  # Multinomial recruitment across state × time
  B <- matrix(rmultinom(1, N, as.vector(b)),
              nrow = n.states, byrow = TRUE)
  
  # Construct individual-level entry vectors
  ent.occ <- ent.state <- numeric()
  
  for(s in 1:n.states){
    for(t in 1:n.occasions){
      if(B[s,t] > 0){
        ent.occ   <- c(ent.occ,   rep(t, B[s,t]))
        ent.state <- c(ent.state, rep(s, B[s,t]))
      }
    }
  }
  
  # initialize
  z <- matrix(0, nrow = N, ncol = n.occasions)
  y <- matrix(0, nrow = N, ncol = n.occasions)
  
  # ---- State process ----
  
  for(i in 1:N){
    
    z[i, ent.occ[i]] <- ent.state[i]
    
    if(ent.occ[i] == n.occasions) next
    
    for(t in ent.occ[i]:(n.occasions-1)){
      # if in state "1"...
      if(z[i,t] == 1){
        z[i,t+1] <- sample(c(1, 2, 3), 1,
                           prob = c(PHI[i, t, 1] * (1 - PSI[i, t, 1]),
                                    PHI[i, t, 1] *      PSI[i, t, 1],
                                    (1 - PHI[i, t, 1])))
      }
      
      # if in state "2" ...
      else if(z[i,t] == 2){
        z[i,t+1] <- sample(c(1, 2, 3), 1,
                           prob = c(PHI[i, t, 2] *      PSI[i, t, 2],
                                    PHI[i, t, 2] * (1 - PSI[i, t, 2]),
                                    (1 - PHI[i, t, 2])))
      }
      
      # if dead ...
      else if(z[i,t] == 3){
        z[i,t+1] <- 3
      }
    }
  }
  
  # ---- Observation process ----
  
  for(i in 1:N){
    for(t in 1:n.occasions){
      
      if (z[i,t] == 1) y[i,t] <- rbinom(1, 1, P[i, t, 1])
      if (z[i,t] == 2) y[i,t] <- rbinom(1, 1, P[i, t, 2])
    }
  }
  
  y <- y * z  # assumes perfect detection of states, but dead is not observed
  
  
  # Remove never-captured individuals
  # keep <- rowSums(y) > 0
  # 
  # y <- y[keep, ]
  # z <- z[keep, ]
  
  # True abundance
  N.A <- colSums(z == 1)
  N.B <- colSums(z == 2)
  N.tot <- N.A + N.B
  
  return(list(
    y       = y,
    z       = z,
    B       = B,
    N.A     = N.A,
    N.B     = N.B,
    N.total = N.tot
  ))
}
