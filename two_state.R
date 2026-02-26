#### two_state.R ===============================================================
# 24 February 2026
# Joshua Heishman (heishman.joshua@gmail.com)
# Simulate a capture history where individuals recruit into two 'alive' states,
#   are detected imperfectly while in each 'alive' state and are free to
#   transition between states until death.

library(jagsUI)
library(tidyverse)

# set.seed(42)

nAug        <- 12        # data augmentation inflation factor

n.states    <- 2         # state 1 and state 2
n.occasions <- 8
N           <- 400       # initiate population

# Simulating survival, detection and movement as equal in both states so it can
#   be compared to the one-state model output
phi1        <- 0.7       # survival in state 1
phi2        <- 0.7
p1          <- 0.55
p2          <- 0.55
psi1        <- 0.25      # prob of moving 1 -> 2
psi2        <- 0.25      # prob of moving 2 -> 1

# time/state specific entry probabilities
b           <- matrix(c(0.5, rep(0.32, n.occasions-1),
                        0.6, rep(0.4, n.occasions-1)),
                      ncol = n.occasions, byrow = T)

b <- b / sum(b) # must sum to 1

js.simul <- function(phi1, phi2, p1, p2, psi1, psi2, b, N, n.occasions, n.states) {
  
  # B_counts[s, t] = number entering state s at time t
  B_counts <- matrix(rmultinom(1, N, as.vector(b)), nrow = n.states)
  
  
  # Individual entry occasions and states
  ent.occ <- integer(0); ent.state <- integer(0)
  
  for (s in 1:n.states) {
    for (t in 1:n.occasions) {
      if (B_counts[s, t] > 0) {
        ent.occ   <- c(ent.occ,   rep(t, B_counts[s, t]))
        ent.state <- c(ent.state, rep(s, B_counts[s, t]))
      }
    }
  }
  
  # z: 1 = not-yet-entered, 2 = state1, 3 = state2, 4 = dead
  # All start as not-entered
  z <- matrix(1, nrow = N, ncol = n.occasions)
  
  for (i in 1:N) {
    # Convert sim state (1=state1, 2=state2) to JAGS state (2=state1, 3=state2)
    z[i, ent.occ[i]] <- ent.state[i] + 1
    
    if (ent.occ[i] == n.occasions) next
    
    for (t in ent.occ[i]:(n.occasions - 1)) {
      
      if (z[i, t] == 2) {        # if alive in A
        z[i, t+1] <- sample(c(2, 3, 4), 1,
                            prob = c(phi1 * (1 - psi1),
                                     phi1 * psi1,
                                     1 - phi1))
      } else if (z[i, t] == 3) { # if alive in B
        z[i, t+1] <- sample(c(2, 3, 4), 1,
                            prob = c(phi2 * psi2,
                                     phi2 * (1 - psi2),
                                     1 - phi2))
      } else if (z[i, t] == 4) { # dead
        z[i, t+1] <- 4
      }
    }
  }
  
  # Observation matrix in JAGS obs space: 1 = seen state1, 2 = see state2, 3 = not seen
  y <- matrix(3, nrow = N, ncol = n.occasions)
  
  for (i in 1:N) {
    for (t in 1:n.occasions) {
      if (z[i, t] == 2) {
        y[i, t] <- ifelse(rbinom(1, 1, p1) == 1, 1, 3)
      } else if (z[i, t] == 3) {
        y[i, t] <- ifelse(rbinom(1, 1, p2) == 1, 2, 3)
      }
    }
  }
  
  # True abundance (alive individuals only)
  N.A   <- colSums(z == 2)
  N.B   <- colSums(z == 3)
  N.total <- N.A + N.B
  
  return(list(y       = y,
              z       = z,
              B       = B_counts,
              N.A     = N.A,
              N.B     = N.B,
              N.total = N.total))
}

# Simulate latent states and observations
js.simul(phi1, phi2, p1, p2, psi1, psi2, b, N, n.occasions, n.states) %>%
  list2env(envir = .GlobalEnv)


# add dummy occasion, following K&S 2012
y <- cbind(rep(3, dim(y)[1]), y)

# Formats capture history, from Saracco & Yackulic (2023-ish)
collapse.ch <- function(ch){
  options(warn=-1)
  ch.char = apply(ch, 1, function(x) paste(x, collapse = ","))
  ch.sum.out = t(sapply(strsplit(names(table(ch.char)), split = ","), as.numeric))
  fr.out = as.numeric(as.vector(table(ch.char)))
  return(list(ch.sum.out, fr.out))
}

# Data augmentation, inflates observed individuals by factor of nAug
pxda <- function(y, nAug, unobs) {
  y      <- collapse.ch(y)
  y[[1]] <- rbind(y[[1]], c(rep(unobs, dim(y[[1]])[2])))
  y[[2]] <- append(y[[2]], round(dim(y[[1]])[1] * nAug))
  return(y)
}

y_marginal <- pxda(y, nAug, unobs = 3)

#### JAGS prep =================================================================

ni   <- 5000
nt   <- 3
nb   <- ni %/% 2.5
nc   <- 3
na   <- ni %/% 5

jags.data <- list("n.occasions" = dim(y_marginal[[1]])[2],
                 "n.states"     = n.states,
                 "MS"           = dim(y_marginal[[1]])[1], # number unique chs
                 "FR"           = y_marginal[[2]],         # freq of each ch
                 "M"            = sum(y_marginal[[2]]),    # observed + augmented
                 "fr"           = y_marginal[[2]],         # also freq of each ch
                 "ys"           = y_marginal[[1]],         # unique capture histories
                 "alpha"        = c(1:3))

params <- c("phi", "p", "psi", "N", "Nsuper", "b", "pi", "N_both")


# ART:  ~ 4 min
(two <- jags(jags.data, NULL, params, "two_states.jags", nc, na, ni, nb, nt, 
             parallel = T))
traceplot(two, ask = F)


#### Repeat with only singular 'alive' state marginalized model ================

y[y == 2] <- 1  # all indiv previously in 'seen in state2' are now just 'seen'
y[y == 3] <- 2  # 'unseen' now coded as 2

y_marginal <- pxda(y, nAug, unobs = 2)

jags.data <- list("n.occasions" = dim(y_marginal[[1]])[2],
                  "MS"           = dim(y_marginal[[1]])[1], # number unique chs
                  "FR"           = y_marginal[[2]],         # freq of each ch
                  "M"            = sum(y_marginal[[2]]),    # observed + augmented
                  "fr"           = y_marginal[[2]],         # also freq of each ch
                  "ys"           = y_marginal[[1]])         # unique capture histories

# ART:  ~ 2 min
(one <- jags(jags.data, NULL, params, "one_state.jags", nc, na, ni, nb, nt, 
             parallel = T))
traceplot(one, ask = F)

#### Simulated vs Estimated ====================================================

# State-specific Abundances (Two-State)
data.frame(
  time  = rep(1:n.occasions, 2),
  state = rep(c("State 1", "State 2"), each = n.occasions),
  true  = c(N.A, N.B),
  est   = c(t(two$mean$N)),
  lcl   = c(t(two$q2.5$N)),
  ucl   = c(t(two$q97.5$N))
) %>%
  {ggplot(., aes(x = time)) +
      geom_pointrange(aes(y = est, ymin = lcl, ymax = ucl),
                      color = "tomato") +
      geom_point(aes(y = true), size = 2) +
      facet_wrap(~ state) +
      scale_x_continuous(breaks = 1:n.occasions) +
      scale_y_continuous(limits = c(0, max(.$true, .$ucl) * 1.1)) +
      labs(x = "Time", y = "State-Specific Abundance") +
      theme_bw()
  }

# General Abundance
data.frame(
  time  = rep(1:n.occasions, 2),
  model = rep(c("Two-State Model", "One-State Model"), each = n.occasions),
  true  = c(N.total),
  est   = c(t(two$mean$N_both), t(one$mean$N)),
  lcl   = c(t(two$q2.5$N_both), t(one$q2.5$N)),
  ucl   = c(t(two$q97.5$N_both), t(one$q97.5$N))) %>%
  {ggplot(., aes(x = time)) +
      geom_pointrange(aes(y = est, ymin = lcl, ymax = ucl),
                      color = "tomato") +
      geom_point(aes(y = true), size = 2) +
      facet_wrap(~ model) +
      scale_x_continuous(breaks = 1:n.occasions) +
      scale_y_continuous(limits = c(0, max(.$true, .$ucl) * 1.1)) +
      labs(x = "Time", y = "State-Agnostic Abundance") +
      theme_bw()
  }

# Superpopulation
data.frame(
  model = c("Two-state Model", "One-state Model"),
  true  = N,
  est   = c(two$mean$Nsuper, one$mean$Nsuper),
  lcl   = c(two$q2.5$Nsuper, one$q2.5$Nsuper),
  ucl   = c(two$q97.5$Nsuper, one$q97.5$Nsuper)) %>%
  {ggplot(., aes(x = model)) +
      geom_pointrange(aes(y = est, ymin = lcl, ymax = ucl),
                      color = "tomato") +
      geom_point(aes(y = true), size = 2) +
      scale_y_continuous(limits = c(0, max(.$true, .$ucl) * 1.1)) +
      labs(x = "Model", y = "Superpopulation") +
      theme_bw()
  }

# Survival
data.frame(
  state = c("Two-State: State 1", "Two-State: State 2", "One-State"),
  true  = c(phi1, phi2, phi1),   # One-State survival only works when both states the same
  est   = c(two$mean$phi, one$mean$phi),
  lcl   = c(two$q2.5$phi, one$q2.5$phi),
  ucl   = c(two$q97.5$phi, one$q97.5$phi)) %>%
  {ggplot(., aes(x = state)) +
      geom_pointrange(aes(y = est, ymin = lcl, ymax = ucl),
                      color = "tomato") +
      geom_point(aes(y = true), size = 2) +
      scale_y_continuous(limits = c(0,1)) +
      labs(x = "Model", y = "Survival") +
      theme_bw()
  }

# Detection probability
data.frame(state     = c("Two-State: State 1", "Two-State: State 2", "One-State"),
           true      = c(p1, p2, p1),    # One-State p only same when both states the same
           estimated = c(t(two$mean$p), t(one$mean$p)),
           lcl       = c(t(two$q2.5$p), t(one$mean$p)),
           ucl       = c(t(two$q97.5$p), t(one$mea$p))) %>%
  ggplot() +
  geom_pointrange(aes(x = state, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  geom_point(aes(x = state, y = true), size = 2) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Model", y = "P") +
  theme_bw()

# Movement probabilities - only Two-State Model
data.frame(transition = c("psi[1]", "psi[2]"),
           true       = c(psi1, psi2),
           estimated  = two$mean$psi,
           lcl        = two$q2.5$psi,
           ucl        = two$q97.5$psi) %>%
  ggplot() +
  geom_pointrange(aes(x = transition, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  geom_point(aes(x = transition, y = true)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Parameter", y = "Psi") + 
  theme_bw()


# Entry, only shows 2-state model right now
data.frame(state = rep(c("Two State: No Enter", "Two State: Enter 1", "Two State: Enter 2"), 
                       each = n.occasions),
           time = rep(1:(n.occasions), times = n.states+1),
           true = c((1 - colSums(b)), c(t(b))),
           estimated = c(1 - colSums(two$mean$b), t(two$mean$b)),
           lcl = c(1 - colSums(two$q2.5$b), c(t(two$q2.5$b))),
           ucl = c(1 - colSums(two$q97.5$b), c(t(two$q97.5$b)))) %>%
  ggplot(aes(x = time)) +
  geom_pointrange(aes(y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  geom_point(aes(y = true)) +

  facet_wrap(~ state) +
  scale_x_continuous(breaks = 1:n.occasions) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Time", y = "b") + 
  theme_bw()
