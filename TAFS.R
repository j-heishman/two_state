#### TAFS.R ====================================================================
# 20 February 2026
# Joshua Heishman (heishman.joshua@gmail.com)
# Simulate a capture history mimicking Burbot capture history where individuals
#   recruit into two states, either A or B, with transition between states once
#   entered.

library(jagsUI)      # mcmc
library(tidyverse)
library(loo)         # model selection

# set.seed(42)

nAug        <- 200        # data augmentation inflation factor

source("create_ch.R")

y <- y[,-ncol(y)]   # exclude 2025 data for incompleteness
dim(y)              # original data dimensions 6771 x 12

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

ni   <- 200
nt   <- 3
nb   <- ni %/% 2.5
nc   <- 3
na   <- ni %/% 4

((ni - nb) / nt) * nc

bugs <- "models/two_states.jags"

jags.data <- list("n.occasions" = dim(y_marginal[[1]])[2],
                  "n.states"     = n.states,
                  "MS"           = dim(y_marginal[[1]])[1], # number unique chs
                  "FR"           = y_marginal[[2]],         # freq of each ch
                  "M"            = sum(y_marginal[[2]]),    # observed + augmented
                  "fr"           = y_marginal[[2]],         # also freq of each ch
                  "ys"           = y_marginal[[1]])         # unique capture histories

params <- c("phi", "p", "psi", "N", "Nsuper", "b", "delta", "pi", "loglik")


# ART:  ~ 15 min
(out <- jags(jags.data, NULL, params, bugs, nc, na, ni, nb, nt, parallel = T))
traceplot(out, ask = F)


loglik <- as.matrix(out$samples[, grep("^loglik\\[", colnames(as.matrix(out$samples)))])

loo_out <- waic(loglik)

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
