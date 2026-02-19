#### js-simul_two_state.R ===============================================================
# 17 February 2026
# Joshua Heishman (heishman.joshua@gmail.com)
# Simulate a capture history mimicking Burbot capture history where individuals
#   recruit into two states, either A or B, with transition between states once
#   entered.

library(jagsUI)
library(tidyverse)

n.occasions <- 10                         # Number of capture occasions
N <- 500                                 # Superpopulation size
phi <- rep(0.7, n.occasions-1)           # Survival probabilities
# b <- c(0.34, rep(0.11, n.occasions-1))   # Entry probabilities 
p <- rep(0.6, n.occasions)               # Capture probabilities
n.states <- 2

PHI <- array(0, dim = c(N, n.occasions-1, n.states))
for(s in 1:n.states){
  PHI[,,s] <- matrix(rep(phi, N), 
                     nrow = N, 
                     ncol = n.occasions-1, 
                     byrow = TRUE)
}
P <- array(0, dim = c(N, n.occasions, n.states))
for(s in 1:n.states){
  P[,,s] <- matrix(rep(p, N), 
                   nrow = N, 
                   ncol = n.occasions, 
                   byrow = TRUE)
}

b.time <- c(0.34, rep(0.11, n.occasions-1))
b <- rbind(b.time/2, b.time/2)  # equal split between states

PSI <- matrix(c(0.6, 0.4,
                0.4, 0.6),
              nrow = 2, byrow = TRUE)


simul.ms <- function(PHI, P, b, PSI, N){
  
  # Number of occasions
  n.occasions <- dim(PHI)[2] + 1
  n.states <- 2
  
  # Entry probabilities:
  # b is a 2 x n.occasions matrix of entry probs by state and time
  # Flatten to multinomial over (state, time)
  b.vec <- as.vector(b)
  B.full <- rmultinom(1, N, b.vec)
  B.full <- matrix(B.full, nrow = n.states, ncol = n.occasions)
  
  # Matrices
  CH.sur <- array(0, dim = c(N, n.occasions, n.states))
  CH.p   <- array(0, dim = c(N, n.occasions, n.states))
  state  <- matrix(NA, nrow = N, ncol = n.occasions)
  
  # Define entry time and state
  ent.occ <- ent.state <- numeric()
  for(t in 1:n.occasions){
    for(s in 1:n.states){
      ent.occ   <- c(ent.occ,   rep(t, B.full[s,t]))
      ent.state <- c(ent.state, rep(s, B.full[s,t]))
    }
  }
  
  # Simulate survival and state process
  for(i in 1:N){
    
    t0 <- ent.occ[i]
    s0 <- ent.state[i]
    
    state[i, t0] <- s0
    CH.sur[i, t0, s0] <- 1
    
    if(t0 == n.occasions) next
    
    for(t in (t0+1):n.occasions){
      
      prev.state <- state[i, t-1]
      
      # Survival
      alive <- rbinom(1, 1, PHI[i, t-1, prev.state])
      if(alive == 0) break
      
      # State transition
      new.state <- sample(1:n.states, 1, prob = PSI[prev.state,])
      
      state[i, t] <- new.state
      CH.sur[i, t, new.state] <- 1
    }
  }
  
  # Simulate capture
  for(i in 1:N){
    for(t in 1:n.occasions){
      for(s in 1:n.states){
        CH.p[i,t,s] <- rbinom(1, 1, P[i,t,s])
      }
    }
  }
  
  # Observed capture history (collapsed over states)
  CH <- apply(CH.sur * CH.p, c(1,2), sum)
  
  # Remove individuals never captured
  cap.sum <- rowSums(CH)
  never <- which(cap.sum == 0)
  
  CH <- CH[-never,,drop=FALSE]
  Nt <- apply(CH.sur, 2, sum)   # True abundance per occasion
  
  return(list(CH = CH,
              B = B.full,
              N = Nt,
              state = state))
}


# Execute simulation function
sim <- simul.ms(PHI, P, b, PSI, N)
CH <- sim$CH

# represent states in capture histories before marginalizing
for (x in 1:nrow(CH)) {
  for (y in 1:ncol(CH)) {
    if (CH[x, y] == 1) {
      CH[x, y] <- sim$state[x, y]
    }
  }
}

# NAs should just be non-observed
CH[is.na(CH)] <- 0


# add dummy occasion, following K&S 2012
y <- cbind(rep(0, dim(CH)[1]), CH)  


collapse.ch <- function(ch){
  options(warn=-1)
  ch.char = apply(ch, 1, function(x) paste(x, collapse = ","))
  ch.sum.out = t(sapply(strsplit(names(table(ch.char)), split = ","), as.numeric))
  fr.out = as.numeric(as.vector(table(ch.char)))
  return(list(ch.sum.out, fr.out))
}

pxda <- function(y, nAug) {
  y <- collapse.ch(y)
  y[[1]] <- rbind(y[[1]], c(rep(3, dim(y[[1]])[2])))
  y[[2]] <- append(y[[2]], round(dim(y[[1]])[1] * nAug))
  return(y)
}

y[y == 0] <- 3
nAug <- 20
y_marginal <- pxda(y, nAug)

#### JAGS prep =================================================================

ni   <- 7000
nt   <- 4
nb   <- ni %/% 3
nc   <- 5
na   <- 1000
bugs <- "two_states.txt"

jags.data = list("n.occasions" = n.occasions,
                 "n.states" = n.states,
                 "MS" = dim(y_marginal[[1]])[1],      # number unique chs
                 "FR" = y_marginal[[2]],              # freq of each ch
                 "M" = sum(y_marginal[[2]]),          # observed + synthetic indiv
                 "fr" = y_marginal[[2]],              # also freq of each ch
                 "ys" = y_marginal[[1]])              # chs
# "prior.vec" = rep(1/(s.occ), s.occ)) # dirichlet prior

params <- c("phi", "p", "psi", "N", "Nsuper", "lambda", "pi")


# ART:  ~ 3 min
(out <- jags(jags.data, NULL, params, bugs,
             n.chains = nc, n.thin = nt, n.iter = ni, n.burnin = nb, n.adapt = na,
             parallel = T))

z <- sim$state

# Abundace
tmp <- data.frame(
  time = rep(1:(n.occasions-1), 2),
  state = rep(c("A", "B"), each = (n.occasions-1)),
  true = c(colSums(z == 1, na.rm = T)[-ncol(z)], colSums(z == 2, na.rm = T)[-ncol(z)]),
  estimated = c(out$mean$N[1, ], out$mean$N[2, ]),
  lower = c(out$q2.5$N[1, ], out$q2.5$N[2, ]),
  upper = c(out$q97.5$N[1, ], out$q97.5$N[2, ])
)

ggplot(tmp, aes(x = time)) +
  geom_pointrange(aes(y = estimated, ymin = lower, ymax = upper),
                  color = "tomato") +
  geom_point(aes(y = true)) +
  facet_wrap(~ state) +
  labs(x = "Time", y = "Abundance", 
       title = "True vs Estimated Abundance by State") +
  theme_bw()


# Survival
tmp <- data.frame(
  state = c("A", "B"),
  true = c(PHI[1,1,1], PHI[1,1,2]),
  estimated = out$mean$phi,
  lcl = out$q2.5$phi,
  ucl = out$q97.5$phi)

ggplot(tmp) +
  geom_pointrange(aes(x = state, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  geom_point(aes(x = state, y = true)) +
  labs(x = "Time", y = "survival", 
       title = "True vs Estimated Abundance by State") +
  facet_wrap(~state) +
  theme_bw()

# Detection probability
tmp <- data.frame(
  state = c("A", "B"),
  true = c(P[1,1,1], P[1,1,2]),
  estimated = c(out$mean$p, out$mean$p),
  lcl = c(out$q2.5$p, out$q2.5$p),
  ucl = c(out$q97.5$p, out$q97.5$p)
)

ggplot(tmp) +
  geom_pointrange(aes(x = state, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  geom_point(aes(x = state, y = true)) +
  labs(x = "State", y = "Detection probability", 
       title = "True vs Estimated Detection Probability") +
  theme_bw()

# Movement probabilities
tmp <- data.frame(
  transition = c("A to B", "B to A"),
  true = c(PSI[1, 1], PSI[2, 2]),
  estimated = c(out$mean$psi[1], out$mean$psi[2]),
  lcl = c(out$q2.5$psi[1], out$q2.5$psi[2]),
  ucl = c(out$q97.5$psi[1], out$q97.5$psi[2])
)

ggplot(tmp) +
  geom_pointrange(aes(x = transition, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  geom_point(aes(x = transition, y = true)) +
  labs(x = "Transition", y = "Movement probability", 
       title = "True vs Estimated Movement Probabilities") +
  theme_bw()
