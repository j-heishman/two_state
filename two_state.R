#### two_state.R ===============================================================
# 16 February 2026
# Joshua Heishman (heishman.joshua@gmail.com)
# Simulate a capture history mimicking Burbot capture history where individuals
#   recruit into two states, either A or B, with transition between states once
#   entered.

library(jagsUI)
library(tidyverse)

set.seed(42)

n.states    <- 2         # A and B
n.occasions <- 7
M           <- 400       # initiate population
phi1        <- 0.7       # survival in state 1
phi2        <- 0.4
p1          <- 0.6
p2          <- 0.75
psi1        <- 0.5       # prob of moving A -> B
psi2        <- 0.3       # prob of moving B -> A

nAug        <- 10        # data augmentation inflation factor

# Entry probabilities
delta <- matrix(NA, nrow = 3, ncol = (n.occasions - 1))

                                          # no-enter, enter 1, enter 2
for(t in 1:(n.occasions - 1)) delta[,t] <- c(0.6,     0.2,     0.2) 

entry_time  <- rep(NA, M)
entry_state <- rep(NA, M)

for(i in 1:M){
  
  initial <- 1   # start not-yet-entered
  
  for(t in 1:(n.occasions - 1)){
    
    if(initial == 1){
      draw <- sample(1:3, 1, prob = delta[,t])
      
      if(draw == 1) next
      if(draw == 2 | draw == 3){
        entry_time[i]  <- t
        entry_state[i] <- draw - 1   # 2->A, 3->B
      }
    }
  }
}

# Remove individuals that never enter (optional)
entered <- !is.na(entry_time)
entry_time  <- entry_time[entered]
entry_state <- entry_state[entered]

M <- length(entry_time)    # actual true superpopulation size

  
for (i in 1:M) {
  z[i, entry_time[i]] <- entry_state[i]

  for (t in (entry_time[i] + 1):n.occasions) {
    if (z[i, t - 1] == 2) {
      z[i, t] <- sample(c(2, 3, 4), 1, 
                        prob = c(phi1 * (1 - psi1), phi1 * psi1, 1 - phi1))
    } else if (z[i, t - 1] == 3) {
      z[i, t] <- sample(c(2, 3, 4), 1, 
                        prob = c(phi2 * psi2, phi2 * (1 - psi2), 1 - phi2))
    } else if (z[i, t - 1] == 4) {
      z[i, t] <- 4
    }
  }
  
  for (t in entry_time[i]:n.occasions) {
    if (z[i, t] == 2) {
      y[i, t] <- sample(c(1, 0), 1, prob = c(p1, 1 - p1))
    } else if (z[i, t] == 3) {
      y[i, t] <- sample(c(2, 0), 1, prob = c(p2, 1 - p2))
    } else if (z[i, t] == 4) {
      y[i, t] <- 0
    }
  }
}

# add dummy occasion, following K&S 2012
y <- cbind(rep(0, dim(y)[1]), y)  

collapse.ch <- function(ch){
  options(warn=-1)
  ch.char = apply(ch, 1, function(x) paste(x, collapse = ","))
  ch.sum.out = t(sapply(strsplit(names(table(ch.char)), split = ","), as.numeric))
  fr.out = as.numeric(as.vector(table(ch.char)))
  return(list(ch.sum.out, fr.out))
}

pxda <- function(y, nAug) {
  y      <- collapse.ch(y)
  y[[1]] <- rbind(y[[1]], c(rep(3, dim(y[[1]])[2])))
  y[[2]] <- append(y[[2]], round(dim(y[[1]])[1] * nAug))
  return(y)
}

y[y == 0] <- 3
y_marginal <- pxda(y, nAug)

#### JAGS prep =================================================================

ni   <- 20000
nt   <- 5
nb   <- ni %/% 3
nc   <- 3
na   <- ni %/% 5
bugs <- "two_states.txt"

jags.data <- list("n.occasions" = n.occasions,
                 "n.states"     = n.states,
                 "MS"           = dim(y_marginal[[1]])[1], # number unique chs
                 "FR"           = y_marginal[[2]],         # freq of each ch
                 "M"            = sum(y_marginal[[2]]),    # observed + augmented
                 "fr"           = y_marginal[[2]],         # also freq of each ch
                 "ys"           = y_marginal[[1]])         # unique capture histories

params <- c("phi", "p", "psi", "N", "Nsuper", "delta", "pi")


# ART:  ~ 1 min
(out <- jags(jags.data, NULL, params, bugs, nc, na, ni, nb, nt, parallel = T))

#### Simulated vs Estimated ====================================================

# Abundance
data.frame(
  time      = rep(1:(n.occasions-1), 2),
  state     = rep(c("A", "B"), each = (n.occasions-1)),
  true      = c(colSums(z == 2)[-ncol(z)], colSums(z == 3)[-ncol(z)]),
  estimated = c(out$mean$N[1,], out$mean$N[2, ]),
  lower     = c(out$q2.5$N[1,], out$q2.5$N[2,]),
  upper     = c(out$q97.5$N[1,], out$q97.5$N[2,])) %>%
  
  ggplot(aes(x = time)) +
  geom_pointrange(aes(y = estimated, ymin = lower, ymax = upper),
                  color = "tomato") +
  geom_point(aes(y = true), size = 2) +
  facet_wrap(~ state) +
  labs(x = "Time", y = "N") +
  theme_bw()

# Superpopulation
data.frame(x         = "Nsuper",
           true      = M,
           estimated = out$mean$Nsuper, 
           lcl       = out$q2.5$Nsuper,
           ucl       = out$q97.5$Nsuper) %>%
  ggplot(aes(x = x)) +
  geom_pointrange(aes(y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") + 
  geom_point(aes(y = true), size = 2) +
  labs(x = "Parameter", y = "Superpopulation") +
  theme_bw()

# Survival
data.frame(state     = c("A", "B"),
           true      = c(phi1, phi2),
           estimated = c(out$mean$phi[1], out$mean$phi[2]),
           lcl       = c(out$q2.5$phi[1], out$q2.5$phi[2]),
           ucl       = c(out$q97.5$phi[1], out$q97.5$phi[2])) %>%
  ggplot() +
  geom_pointrange(aes(x = state, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  geom_point(aes(x = state, y = true), size = 2) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Time", y = "Phi") +
  theme_bw()

# Detection probability
data.frame(state     = c("1", "2"),
           true      = c(p1, p2),
           estimated = c(out$mean$p[1], out$mean$p[2]),
           lcl       = c(out$q2.5$p[1], out$q2.5$p[2]),
           ucl       = c(out$q97.5$p[1], out$q97.5$p[2])) %>%
  ggplot() +
  geom_pointrange(aes(x = state, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  geom_point(aes(x = state, y = true), size = 2) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "State", y = "P", title = "Detection") +
  theme_bw()

# Movement probabilities
data.frame(transition = c("psi1", "psi2"),
           true       = c(psi1, psi2),
           estimated  = c(out$mean$psi[1], out$mean$psi[2]),
           lcl        = c(out$q2.5$psi[1], out$q2.5$psi[2]),
           ucl        = c(out$q97.5$psi[1], out$q97.5$psi[2])) %>%
  ggplot() +
  geom_pointrange(aes(x = transition, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  geom_point(aes(x = transition, y = true)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Transition", y = "Psi", title = "Movement") + 
  theme_bw()
