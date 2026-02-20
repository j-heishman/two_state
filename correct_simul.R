js.simul <- function(phi1, phi2, p1, p2, psi1, psi2, b, N, n.occasions, n.states) {
  
  # n.occasions here = the real sampling occasions (no dummy)
  # JAGS will see n.occasions + 1 total columns (dummy prepended)
  
  # State coding (matches JAGS internal):
  #   1 = not yet entered
  #   2 = alive in A
  #   3 = alive in B
  #   4 = dead
  #
  # Observation coding (matches JAGS rho):
  #   1 = captured in A
  #   2 = captured in B
  #   3 = not captured
  
  # b must be a (n.states x n.occasions) matrix, rows = states (A, B)
  # Already defined globally, but recompute locally for safety
  
  # Multinomial draw over all state×time cells
  # as.vector(t(b)) goes row by row: A_t1, A_t2,..., B_t1, B_t2,...
  # We want vector ordered (A_t1, B_t1, A_t2, B_t2,...) to match rmultinom indexing
  # Easiest: draw then reshape same way b is structured
  B_counts <- matrix(rmultinom(1, N, as.vector(b)),
                     nrow = n.states, byrow = FALSE)
  # B_counts[s, t] = number entering state s at time t
  
  # Individual entry occasions and states
  ent.occ <- ent.state <- integer(0)
  for (s in 1:n.states) {
    for (t in 1:n.occasions) {
      if (B_counts[s, t] > 0) {
        ent.occ   <- c(ent.occ,   rep(t, B_counts[s, t]))
        ent.state <- c(ent.state, rep(s, B_counts[s, t]))
      }
    }
  }
  
  # z in JAGS state space: 1=not-entered, 2=A, 3=B, 4=dead
  # Initialize all as not-entered
  z <- matrix(1L, nrow = N, ncol = n.occasions)
  
  for (i in 1:N) {
    # Convert sim state (1=A, 2=B) to JAGS state (2=A, 3=B)
    z[i, ent.occ[i]] <- ent.state[i] + 1L
    
    if (ent.occ[i] == n.occasions) next
    
    for (t in ent.occ[i]:(n.occasions - 1)) {
      
      if (z[i, t] == 2) {        # alive in A
        z[i, t+1] <- sample(c(2L, 3L, 4L), 1,
                            prob = c(phi1 * (1 - psi1),
                                     phi1 * psi1,
                                     1 - phi1))
      } else if (z[i, t] == 3) { # alive in B
        z[i, t+1] <- sample(c(2L, 3L, 4L), 1,
                            prob = c(phi2 * psi2,
                                     phi2 * (1 - psi2),
                                     1 - phi2))
      } else if (z[i, t] == 4) { # dead
        z[i, t+1] <- 4L
      }
      # state 1 (not-yet-entered) persists until entry occasion by construction
    }
  }
  
  # Observation matrix in JAGS obs space: 1=cap A, 2=cap B, 3=not-cap
  y <- matrix(3L, nrow = N, ncol = n.occasions)
  
  for (i in 1:N) {
    for (t in 1:n.occasions) {
      if (z[i, t] == 2) {
        y[i, t] <- ifelse(rbinom(1, 1, p1) == 1, 1L, 3L)
      } else if (z[i, t] == 3) {
        y[i, t] <- ifelse(rbinom(1, 1, p2) == 1, 2L, 3L)
      }
      # not-entered (1) and dead (4) both yield obs = 3 (not captured)
    }
  }
  
  # True abundance (alive individuals only)
  N.A   <- colSums(z == 2)
  N.B   <- colSums(z == 3)
  N.tot <- N.A + N.B
  
  return(list(
    y       = y,
    z       = z,
    B       = B_counts,
    N.A     = N.A,
    N.B     = N.B,
    N.total = N.tot
  ))
}
