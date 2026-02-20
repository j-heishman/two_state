#### two_state.R ===============================================================
# 16 February 2026
# Joshua Heishman (heishman.joshua@gmail.com)
# Simulate a capture history mimicking Burbot capture history where individuals
#   recruit into two states, either A or B, with transition between states once
#   entered.

library(jagsUI)
library(tidyverse)

# set.seed(42)

nAug        <- 12        # data augmentation inflation factor

n.states    <- 2         # A and B
n.occasions <- 10
N           <- 500       # initiate population
phi1        <- 0.7       # survival in state 1
phi2        <- 0.4
p1          <- 0.7
p2          <- 0.6
psi1        <- 0.5       # prob of moving A -> B
psi2        <- 0.2       # prob of moving B -> A

# time/state specific entry probabilities
b           <- matrix(c(0.5, rep(0.32, n.occasions-1),
                        0.6, rep(0.4, n.occasions-1)),
                      ncol = n.occasions, byrow = T)

b <- b / sum(b) # must sum to 1

source("correct_simul.R")

pop <- js.simul(phi1, phi2, p1, p2, psi1, psi2, b, N, n.occasions, n.states)
list2env(pop, envir = .GlobalEnv)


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

ni   <- 12000
nt   <- 5
nb   <- ni %/% 2.5
nc   <- 3
na   <- ni %/% 5
bugs <- "two_states.jags"

jags.data <- list("n.occasions" = dim(y_marginal[[1]])[2],
                 "n.states"     = n.states,
                 "MS"           = dim(y_marginal[[1]])[1], # number unique chs
                 "FR"           = y_marginal[[2]],         # freq of each ch
                 "M"            = sum(y_marginal[[2]]),    # observed + augmented
                 "fr"           = y_marginal[[2]],         # also freq of each ch
                 "ys"           = y_marginal[[1]])         # unique capture histories

params <- c("phi", "p", "psi", "N", "Nsuper", "b", "delta", "pi")


# ART:  ~ 1 min
(out <- jags(jags.data, NULL, params, bugs, nc, na, ni, nb, nt, parallel = T))
traceplot(out, ask = F)

#### Simulated vs Estimated ====================================================

# Abundance
data.frame(
  time      = rep(1:(n.occasions), 2),
  state     = rep(c("A", "B"), each = (n.occasions)),
  true      = c(N.A, N.B),
  estimated = c(t(out$mean$N)),
  estimated = c(t(out$mean$N)),
  lower     = c(t(out$q2.5$N)),
  upper     = c(t(out$q97.5$N))) %>%
  
  {ggplot(., aes(x = time)) +
  geom_pointrange(aes(y = estimated, ymin = lower, ymax = upper),
                  color = "tomato") +
  geom_point(aes(y = true), size = 2) +
  facet_wrap(~ state, scales = "fixed") +
  scale_y_continuous(limits = c(0, pmax(.$true, .$upper) * 1.1)) +
  labs(x = "Time", y = "N", title = "Abundance") +
  theme_bw()}

# Superpopulation
data.frame(x         = "",
           true      = N,      # or should this be N, specified at top?
           estimated = out$mean$Nsuper, 
           lcl       = out$q2.5$Nsuper,
           ucl       = out$q97.5$Nsuper) %>%
  {ggplot(., aes(x = x)) +
  geom_pointrange(aes(y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") + 
  geom_point(aes(y = true), size = 2) +
  scale_y_continuous(limits = c(0, pmax(.$true, .$ucl) * 1.1)) +
  labs(x = "", y = "Superpopulation") +
  theme_bw()}

# Survival
data.frame(state     = c("A", "B"),
           true      = c(phi1, phi2),
           estimated = c(t(out$mean$phi)),
           lcl       = c(t(out$q2.5$phi)),
           ucl       = c(t(out$q97.5$phi))) %>%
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
           estimated = c(t(out$mean$p)),
           lcl       = c(t(out$q2.5$p)),
           ucl       = c(t(out$q97.5$p))) %>%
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
           estimated  = out$mean$psi,
           lcl        = out$q2.5$psi,
           ucl        = out$q97.5$psi) %>%
  ggplot() +
  geom_pointrange(aes(x = transition, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  geom_point(aes(x = transition, y = true)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Transition", y = "Psi", title = "Movement") + 
  theme_bw()


# delta - Entry
data.frame(state = rep(c("Doesn't Enter", "Enter 1", "Enter 2"), 
                       each = n.occasions),
           time = rep(1:(n.occasions), times = n.states+1),
           true = c((1 - colSums(b)), c(t(b))),
           estimated = c(1 - colSums(out$mean$b), t(out$mean$b)),
           lcl = c(1 - colSums(out$q2.5$b), c(t(out$q2.5$b))),
           ucl = c(1 - colSums(out$q97.5$b), c(t(out$q97.5$b)))) %>%
  ggplot(aes(x = time)) +
  geom_pointrange(aes(y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  geom_point(aes(y = true)) +

  facet_wrap(~ state) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Time", y = "b", title = "delta - Entry") + 
  theme_bw()
