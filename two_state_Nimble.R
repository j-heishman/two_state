library(nimble)
library(tidyverse)

set.seed(123)

n.states <- 2
n.occasions <- 10
M <- 400
phi <- 0.65
pA <- 0.7
pB <- 0.7
piA <- 0.5
piB <- 0.5

gamma <- (x <- runif(n.occasions-1)) / sum(x)
prop_enterA <- rep(0.5, n.occasions - 1)

z <- matrix(1, nrow = M, ncol = n.occasions)
y <- matrix(0, nrow = M, ncol = n.occasions)

for (i in 1:M) {
  entry_time <- sample(1:(n.occasions - 1), 1, prob = gamma)
  entry_state <- sample(c(2, 3), 1, prob = c(prop_enterA[entry_time], 
                                             1 - prop_enterA[entry_time]))
  z[i, entry_time] <- entry_state
  
  for (t in (entry_time + 1):n.occasions) {
    if (z[i, t - 1] == 2) {
      z[i, t] <- sample(c(2, 3, 4), 1, 
                        prob = c(phi * (1 - piA), phi * piA, 1 - phi))
    } else if (z[i, t - 1] == 3) {
      z[i, t] <- sample(c(2, 3, 4), 1, 
                        prob = c(phi * piB, phi * (1 - piB), 1 - phi))
    } else if (z[i, t - 1] == 4) {
      z[i, t] <- 4
    }
  }
  
  for (t in entry_time:n.occasions) {
    if (z[i, t] == 2) {
      y[i, t] <- sample(c(1, 0), 1, prob = c(pA, 1 - pA))
    } else if (z[i, t] == 3) {
      y[i, t] <- sample(c(2, 0), 1, prob = c(pB, 1 - pB))
    } else if (z[i, t] == 4) {
      y[i, t] <- 0
    }
  }
}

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
nAug <- 5
y_marginal <- pxda(y, nAug)

#### Nimble code ===============================================================

nimble_code <- nimbleCode({
  
  phi ~ dbeta(1, 1)
  p ~ dbeta(1, 1)
  piA ~ dbeta(1, 1)
  piB ~ dbeta(1, 1)
  
  for (k in 1:3) {
    alpha[k] <- 1
  }
  
  for (t in 1:(n.occasions-1)){
    delta[1:3, t] ~ ddirch(alpha[1:3])
  }
  
  for (t in 1:(n.occasions-1)){
    
    omega[1,1,t] <- delta[1, t]
    omega[1,2,t] <- delta[2, t]
    omega[1,3,t] <- delta[3, t]
    omega[1,4,t] <- 0
    
    omega[2,1,t] <- 0
    omega[2,2,t] <- phi * (1 - piA)
    omega[2,3,t] <- phi * piA
    omega[2,4,t] <- 1 - phi
    
    omega[3,1,t] <- 0
    omega[3,2,t] <- phi * piB
    omega[3,3,t] <- phi * (1 - piB)
    omega[3,4,t] <- 1 - phi
    
    omega[4,1,t] <- 0
    omega[4,2,t] <- 0
    omega[4,3,t] <- 0
    omega[4,4,t] <- 1
    
    for (i in 1:MS){
      rho[1,1,t,i] <- 0
      rho[1,2,t,i] <- 0
      rho[1,3,t,i] <- 1
      rho[2,1,t,i] <- p
      rho[2,2,t,i] <- 0
      rho[2,3,t,i] <- 1 - p
      rho[3,1,t,i] <- 0
      rho[3,2,t,i] <- p
      rho[3,3,t,i] <- 1 - p
      rho[4,1,t,i] <- 0
      rho[4,2,t,i] <- 0
      rho[4,3,t,i] <- 1
    }
  }
  
  for (i in 1:MS){
    zeta[i,1,1] <- 1
    zeta[i,1,2] <- 0
    zeta[i,1,3] <- 0
    zeta[i,1,4] <- 0
    
    for (t in 2:n.occasions){
      zeta[i,t,1] <- inprod(zeta[i,(t-1),1:4], omega[1:4,1,(t-1)] * rho[1,ys[i,t],(t-1),i])
      zeta[i,t,2] <- inprod(zeta[i,(t-1),1:4], omega[1:4,2,(t-1)] * rho[2,ys[i,t],(t-1),i])
      zeta[i,t,3] <- inprod(zeta[i,(t-1),1:4], omega[1:4,3,(t-1)] * rho[3,ys[i,t],(t-1),i])
      zeta[i,t,4] <- inprod(zeta[i,(t-1),1:4], omega[1:4,4,(t-1)] * rho[4,ys[i,t],(t-1),i])
    }
    lik[i] <- sum(zeta[i,n.occasions,1:4]) + 1E-6
    fr[i] ~ dbin(lik[i], FR[i])
  }
  
  for (t in 1:(n.occasions - 1)) {
    gamma[t] <- delta[2, t] + delta[3, t]
  }
  
  qgamma[1] <- 1
  for(t in 2:(n.occasions-1)) {
    qgamma[t] <- prod(delta[1, 1:(t-1)])
  }
  
  for (s in 1:2) {
    for (t in 1:(n.occasions-1)) {
      c[s, t] <- delta[s + 1, t] * qgamma[t]
    }
  }
  
  psi <- sum(c[1:2, 1:(n.occasions-1)])
  
  for (s in 1:2) {
    for (t in 1:(n.occasions-1)) {
      b[s, t] <- c[s, t] / psi
      B[s, t] <- c[s, t] * M
    }
  }
  
  N[1, 1] <- B[1, 1]
  N[2, 1] <- B[2, 1]
  
  for (t in 2:(n.occasions-1)) {
    N[1, t] <- B[1, t] + phi * (N[1, t-1] * (1 - piA) + N[2, t-1] * piB)
    N[2, t] <- B[2, t] + phi * (N[2, t-1] * (1 - piB) + N[1, t-1] * piA)
  }
  
  Nsuper <- sum(B[1:2, 1:(n.occasions - 1)])
})

#### Nimble settings ===========================================================

constants <- list(n.occasions = n.occasions, n.states = n.states, 
                  MS = dim(y_marginal[[1]])[1], M = sum(y_marginal[[2]]),
                  ys = y_marginal[[1]], FR = y_marginal[[2]])

data <- list(fr = y_marginal[[2]])

inits <- list(phi = 0.5, p = 0.5, piA = 0.5, piB = 0.5,
              delta = matrix(c(0.5, 0.25, 0.25), nrow = 3, ncol = n.occasions - 1))

params <- c("phi", "p", "gamma", "psi", "N", "Nsuper", "piA", "piB")

model <- nimbleModel(code = nimble_code, 
                     constants = constants, 
                     data = data, 
                     inits = inits,
                     calculate = F)

cmodel <- compileNimble(model)   # 30 sec

start <- Sys.time()
conf <- configureMCMC(model, monitors = params)  # never finishes??
Sys.time() - start

mcmc <- buildMCMC(conf)


cmcmc <- compileNimble(mcmc, project = model)

samples <- runMCMC(cmcmc, niter = 5000, nburnin = 2000, nchains = 1, thin = 3, 
                   samplesAsCodaMCMC = TRUE, WAIC = T, progressBar = T)

out <- list(mean = lapply(samples, function(x) apply(x, 2, mean)),
            q2.5 = lapply(samples, function(x) apply(x, 2, quantile, 0.025)),
            q97.5 = lapply(samples, function(x) apply(x, 2, quantile, 0.975)))