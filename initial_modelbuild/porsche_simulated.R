#### porsche_simulated.R =======================================================
# 20 February 2026
# Joshua Heishman (heishman.joshua@gmail.com)
# Simulate a capture history to run the porshce joint-likelihood model

library(jagsUI)
library(tidyverse)

# set.seed(42)

nAug        <- 200        # data augmentation inflation factor

n.occasions <- 8
N           <- 400       # initiate population

# Simulating survival, detection and movement as equal in both states so it can
#   be compared to the one-state model output
phi        <- 0.7       # survival in state 1
p          <- 0.55
psi        <- 0.25      # prob of moving 2 -> 1

# time/state specific entry probabilities
b           <- matrix(c(0.5, rep(0.32, n.occasions-1)), 
                      ncol = n.occasions, byrow = T)

b <- b / sum(b) # must sum to 1

js.simul <- function(phi, p, psi, b, N, n.occasions, n.states) {
  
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
  
  # z: 1 = not-yet-entered, 2 = alive, 3 = dead
  # All start as not-entered
  z <- matrix(1, nrow = N, ncol = n.occasions)
  
  for (i in 1:N) {
    # Convert sim state (1=state1, 2=state2) to JAGS state (2=state1, 3=state2)
    z[i, ent.occ[i]] <- ent.state[i] + 1
    
    if (ent.occ[i] == n.occasions) next
    
    for (t in ent.occ[i]:(n.occasions - 1)) {
      
      if (z[i, t] == 2) {        # if alive in A
        z[i, t+1] <- sample(c(2, 3, 4), 1,
                            prob = c(phi * (1 - psi),
                                     phi * psi,
                                     1 - phi))
      } else if (z[i, t] == 3) { # if alive in B
        z[i, t+1] <- sample(c(2, 3, 4), 1,
                            prob = c(phi * psi,
                                     phi * (1 - psi),
                                     1 - phi))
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
        y[i, t] <- ifelse(rbinom(1, 1, p) == 1, 1, 3)
      } else if (z[i, t] == 3) {
        y[i, t] <- ifelse(rbinom(1, 1, p) == 1, 2, 3)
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
js.simul(phi, phi, p, p, psi, psi, b, N, n.occasions, n.states) %>%
  list2env(envir = .GlobalEnv)


# add dummy occasion, following K&S 2012
y <- cbind(rep(0, dim(y)[1]), y)

collapse.ch <- function(ch){
  options(warn=-1)
  ch.char = apply(ch, 1, function(x) paste(x, collapse = ","))
  ch.sum.out = t(sapply(strsplit(names(table(ch.char)), split = ","), as.numeric))
  fr.out = as.numeric(as.vector(table(ch.char)))
  return(list(ch.sum.out, fr.out))
}



# Data augmentation
pxda <- function(y, nAug) {
  y      <- collapse.ch(y)
  y[[1]] <- rbind(y[[1]], c(rep(3, dim(y[[1]])[2])))      
  y[[2]] <- append(y[[2]], round(dim(y[[1]])[1] * nAug))
  return(y)
}

y[y == 0] <- 3
y_marginal <- pxda(y, nAug)

n.states <- 2
n.occasions <- dim(y_marginal[[1]])[2]

dim(y_marginal[[1]])  # marginalized dimensions 247 x 12


#### JAGS prep =================================================================

ni   <- 20000
nt   <- 3
nb   <- ni %/% 2.5
nc   <- 3
na   <- ni %/% 4

((ni - nb) / nt) * nc

bugs <- "two_states.jags"

jags.data <- list("n.occasions" = dim(y_marginal[[1]])[2],
                  "n.states"     = n.states,
                  "MS"           = dim(y_marginal[[1]])[1], # number unique chs
                  "FR"           = y_marginal[[2]],         # freq of each ch
                  "M"            = sum(y_marginal[[2]]),    # observed + augmented
                  "fr"           = y_marginal[[2]],         # also freq of each ch
                  "ys"           = y_marginal[[1]])         # unique capture histories

params <- c("phi", "p", "psi", "N", "Nsuper", "b", "delta", "pi")


# ART:  ~ 15 min
(out <- jags(jags.data, NULL, params, bugs, nc, na, ni, nb, nt, parallel = T))
traceplot(out, ask = F)

#### Simulated vs Estimated ====================================================

n.occasions <- n.occasions - 1   # excluding dummy occasion

# Abundance
data.frame(
  time      = rep(1:n.occasions, 2),
  state     = rep(c("ID", "BC"), each = (n.occasions)),
  estimated = c(t(out$mean$N)),
  estimated = c(t(out$mean$N)),
  lower     = c(t(out$q2.5$N)),
  upper     = c(t(out$q97.5$N))) %>%
  
  {ggplot(., aes(x = time)) +
      geom_pointrange(aes(y = estimated, ymin = lower, ymax = upper),
                      color = "tomato") +
      facet_wrap(~ state, scales = "fixed") +
      # scale_y_continuous(limits = c(0, pmax(.$upper) * 1.1)) +
      labs(x = "Time", y = "N", title = "Abundance") +
      theme_bw()}


# Survival
data.frame(state     = c("Idaho", "BC"),
           estimated = c(t(out$mean$phi)),
           lcl       = c(t(out$q2.5$phi)),
           ucl       = c(t(out$q97.5$phi))) %>%
  ggplot() +
  geom_pointrange(aes(x = state, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Location", y = "Phi") +
  theme_bw()

# Detection probability
data.frame(state     = c("ID", "BC"),
           estimated = c(t(out$mean$p)),
           lcl       = c(t(out$q2.5$p)),
           ucl       = c(t(out$q97.5$p))) %>%
  ggplot() +
  geom_pointrange(aes(x = state, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "State", y = "P", title = "Detection") +
  theme_bw()

# Movement probabilities
data.frame(transition = c("ID -> BC", "BC -> ID"),
           estimated  = out$mean$psi,
           lcl        = out$q2.5$psi,
           ucl        = out$q97.5$psi) %>%
  ggplot() +
  geom_pointrange(aes(x = transition, y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Transition", y = "Psi", title = "Movement") + 
  theme_bw()


# delta - Entry
data.frame(state = rep(c("Doesn't Enter", "Enter ID", "Enter BC"), 
                       each = n.occasions),
           time = rep(1:(n.occasions), times = n.states+1),
           estimated = c(1 - colSums(out$mean$b), t(out$mean$b)),
           lcl = c(1 - colSums(out$q2.5$b), c(t(out$q2.5$b))),
           ucl = c(1 - colSums(out$q97.5$b), c(t(out$q97.5$b)))) %>%
  ggplot(aes(x = time)) +
  geom_pointrange(aes(y = estimated, ymin = lcl, ymax = ucl),
                  color = "tomato") +
  facet_wrap(~ state) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Time", y = "b", title = "delta - Entry") + 
  theme_bw()


save("out", file = paste0("output/", "demo", format(Sys.time(), format = "_%m%d"), ".RData"))
#save.image(paste0("scripts/integrated_model/output/chapter2/images/", model_ID, format(Sys.time(), format = "_%m%d"), "_image.RData"))

pdf(paste0("output/", "demo", format(Sys.time(), format = "_%m%d"), ".pdf"))
traceplot(out, ask = F)
dev.off()

sink(paste0("output/", "demo", format(Sys.time(), format = "_%m%d"), ".txt"))
print(paste0("Model ID: ", "demo"))
print(paste("DIC: ", round(out$DIC, 2)))
print(paste("Max Rhat: ", round(max(unlist(out$Rhat), na.rm = T), 3)))
cat("\n# # # # # # # # # # # # # # # # # # # # # # # #\n # # # # # # # # # # # # # # # # # # # # # # # \n\n\n")
print(out, digits = 3)
sink()
