#### two_state.R ===============================================================
# 16 February 2026
# Joshua Heishman (heishman.joshua@gmail.com)
# Simulate a capture history mimicking Burbot capture history where individuals
#   recruit into two states, either A or B, with transition between states once
#   entered.

library(jagsUI)
library(tidyverse)

# set.seed(420)

n.states    <- 2         # A and B
n.occasions <- 50
M           <- 30      # superpopulation
phi1        <- 0.8       # survival in state 1
phi2        <- 0.1
p1          <- 0.5
p2          <- 0.5
psi1        <- 0.3       # prob of moving A -> B
psi2        <- 0.3       # prob of moving B -> A

nAug        <- 10        # data augmentation inflation factor

# Entry probabilities
recruit_proportion <- rep(1 / (n.occasions-1), times = (n.occasions-1))

z <- matrix(1, nrow = M, ncol = n.occasions)  # initialize as not-yet-entered
y <- matrix(0, nrow = M, ncol = n.occasions)

entry_time  <- sample(1:(n.occasions - 1), M, replace = T, prob = recruit_proportion)
entry_state <- sample(1:n.states, size = M, replace = T, prob = c(0.5, 0.5))
  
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
  y <- collapse.ch(y)
  y[[1]] <- rbind(y[[1]], c(rep(3, dim(y[[1]])[2])))
  y[[2]] <- append(y[[2]], round(dim(y[[1]])[1] * nAug))
  return(y)
}

y[y == 0] <- 3
y_marginal <- pxda(y, nAug)

#### JAGS prep =================================================================

ni   <- 25000
nt   <- 5
nb   <- ni %/% 3
nc   <- 3
na   <- ni %/% 10
bugs <- "two_states.txt"

jags.data = list("n.occasions" = n.occasions,
                 "n.states" = n.states,
                 "MS" = dim(y_marginal[[1]])[1],      # number unique chs
                 "FR" = y_marginal[[2]],              # freq of each ch
                 "M" = sum(y_marginal[[2]]),          # observed + synthetic indiv
                 "fr" = y_marginal[[2]],              # also freq of each ch
                 "ys" = y_marginal[[1]])              # chs, again

params <- c("phi", "p", "psi", "N", "Nsuper", "lambda", "pi")


# ART:  ~ 3 min
(out <- jags(jags.data, NULL, params, bugs,
            n.chains = nc, n.thin = nt, n.iter = ni, n.burnin = nb, n.adapt = na,
            parallel = T))


# Abundace
tmp <- data.frame(
  time = rep(1:(n.occasions-1), 2),
  state = rep(c("A", "B"), each = (n.occasions-1)),
  true = c(colSums(z == 2)[-ncol(z)], colSums(z == 3)[-ncol(z)]),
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
  true = c(phi1, phi2),
  estimated = out$mean$phi,
  lcl = out$q2.5$phi,
  ucl = out$q97.5$phi)

ggplot(tmp) +
  geom_pointrange(aes(x = state, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  geom_point(aes(x = state, y = true)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Time", y = "survival", 
       title = "True vs Estimated Abundance by State") +
  facet_wrap(~state) +
  theme_bw()

# Detection probability
tmp <- data.frame(
  state = c("A", "B"),
  true = c(p1, p2),
  estimated = c(out$mean$p, out$mean$p),
  lcl = c(out$q2.5$p, out$q2.5$p),
  ucl = c(out$q97.5$p, out$q97.5$p)
)

ggplot(tmp) +
  geom_pointrange(aes(x = state, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  geom_point(aes(x = state, y = true)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "State", y = "Detection probability", 
       title = "True vs Estimated Detection Probability") +
  theme_bw()

# Movement probabilities
tmp <- data.frame(
  transition = c("psi1", "psi2"),
  true = c(psi1, psi2),
  estimated = c(out$mean$psi[1], out$mean$psi[2]),
  lcl = c(out$q2.5$psi[1], out$q2.5$psi[2]),
  ucl = c(out$q97.5$psi[1], out$q97.5$psi[2])
)

ggplot(tmp) +
  geom_pointrange(aes(x = transition, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  geom_point(aes(x = transition, y = true)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Transition", y = "Movement probability", 
       title = "True vs Estimated Movement Probabilities") +
  theme_bw()
