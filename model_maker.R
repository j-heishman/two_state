#### model_maker.R =============================================================
# 22 August 2026
# Joshua Heishman (heishman.joshua@gmail.com)
# Create model text files reflecting the two-state formulation of the Burbot
#   Jolly-Seber model.

#### Variables =================================================================

#### PHI
# A. Age-specific, time-constant, no DD (~5 ages = 5 params)
# B. Age-specific, logit-linear DD with common slope from total abundance (5 age-specific intercepts + 1 DD slope = ~6 params; approximates "Density B" from thesis)
# C. Age-specific, logit-linear DD with common slope from location-specific abundance
# D. Location-specific, age-specific survival, no DD

#### P
# A. Constant detectability by month (Dec, Jan, Feb, Mar = 4 params)
# B. Month-specific from p(A), but with different detection at age-2 (8 params)
# C. detection logit-linear with effort

#### GAMMA # entry now governed by Dirichlet process, so counting params is less straightforward
# A. age-specific, constant through time
# B. "recruitment vs immigration" - annual entry rate for ages 2-3, annual entry rate for ages 4+
  
#### PSI
# A. age-agnostic, location specific rates, ID -> BC/ BC -> ID (2 params)
# B. logit-linear relation between location-specific rates and location-specific abundance (ID -> BC[t] ~ N_ID[t-1])


phi <- c("A", "B", "C", "D")
p <- c("A", "B", "C")
gamma <- c("A", "B")
psi <- c("A", "B")


model_list <- expand.grid(
  phi = phi,
  p = p,
  gamma = gamma,
  psi = psi
)

model_list <- apply(model_list, 1, paste, collapse = "")

make_file <- function(modelID) {
  header <- paste0(
    "phi(",
    substr(modelID, 1, 1),
    ")p(",
    substr(modelID, 2, 2),
    ")gamma(",
    substr(modelID, 3, 3),
    ")psi(",
    substr(modelID, 4, 4),
    ").jags"
  )
  
 
  #### Parameter Indicies ======================================================
  
  param_indexer <- function(model) {
    # phi ----------------------------------------------------------------------
    
    # phi(A)
    # age specific, constant through time
    if (substr(model, 1, 1) == "A") {
      phi_index <- "phiA"
      phi_prior <- 
      "
    for (age in 1:n.phiA) {
      phi[age] ~ dbeta(1, 1)
    } # t"
      
      Nsuper <- 
      "
      N[1] <- B[1]
      for (t in 2:(n.occasions-1)) {
        N[t] <- B[t] + phi[1] * N[t-1]
      }
      "
    }
    
    # phi(B)
    # B. Age-specific, logit-linear DD with common slope from total abundance
    if (substr(model, 1, 1) == "B") {
      phi_index <- "phiB"
      phi_prior <- "
    phi[winter] ~ dbeta(1, 1)

    for (t in 1:(n.phiB - 1)) {
      l.phi[t]       ~ dnorm(beta.phi[1] + beta.phi[2] * N_spring[t], tau)
      logit(phi[t]) <- l.phi[t]
    } #t

    for (t in 1:2) {
      beta.phi[t] ~ dlogis(0, 1)
    } # t

    tau  <- pow(sigma, -2)
    sigma ~ dunif(0, 5)"
      
      Nsuper <- paste0("
  
  N[1] <- B[1] 
  
  for (t in 2:(n.occasions-1)) {
    N[t] <- B[t] + ", sub("t", "t-1", phi_index)," * N[t-1]
  }
")
    }
    
    # phi(C)
    # C. Age-specific, logit-linear DD with common slope from location-specific abundance
    if (substr(model, 1, 1) == "C") {
      phi_index <- "phiC"
      phi_prior <- "
    for (t in 1:nsummers) {
      l.phi[t] ~ dnorm(beta.phi[1] + beta.phi[2] * N_spring[t], tau)
      logit(phi[t]) <- l.phi[t]
    }

    tau  <- pow(sigma, -2)
    sigma ~ dunif(0, 5)

    for (t in 1:2) {
      beta.phi[t] ~ dlogis(0, 1)
    }

    for (t in (nsummers + 1):top.winter) {
      phi[t] ~ dbeta(1, 1)
    }
    "
      Nsuper <- paste0("
  
  N[1] <- B[1]
  
  for (t in 2:(n.occasions-1)) {
    N[t] <- B[t] + ", sub("t", "t-1", phi_index)," * N[t-1]
  }
")
    }
    
    # phi(D)
    # D. Location-specific, age-specific survival
    if (substr(model, 1, 1) == "D") {
      phi_index <- "phiD[t]"
      phi_prior <- "

    phi[winter] ~ dbeta(1, 1)

    for (t in 1:nsummers) {
      l.phi[t] ~ dnorm(beta.phi, tau)
      logit(phi[t]) <- l.phi[t]
    }
    
    beta.phi ~ dlogis(0, 1)
    tau  <- pow(sigma, -2)
    sigma ~ dunif(0, 5)
      "
      
      Nsuper <- paste0("
      
    N[1] <- B[1]
      
    for (t in 2:(n.occasions-1)) {
      N[t] <- B[t] + ", sub("t", "t-1", phi_index)," * N[t-1]
    }
    ")
    }
    
    # p ------------------------------------------------------------------------
    
    # p(A)
    # Constant detectability by month (Dec, Jan, Feb, Mar)
    if (substr(model, 2, 2) == "A") {
      p_index <- "pA[t]"
      p_prior <- "
      for (t in 1:n.month) {
        p[t] ~ dbeta(1, 1)
      } #t
      "
    }
    
    # p(B)
    # Month-specific from p(A), but with different detection at age-2 (8 params)
    if (substr(model, 2, 2) == "B") {
      p_index <- "pB[t]"
      p_prior <- "
    for (t in 1:n.occasions) {
      l.p[t] ~ dnorm(beta.p[1] + beta.p[2] * net_sets[t], tau.p)
      logit(p[t]) <- l.p[t]
    } # t

    tau.p  <- pow(sigma.p, -2)
    sigma.p ~ dunif(0, 5)

    for (t in 1:2) {
      beta.p[t] ~ dlogis(0, 1)
    } # t"
    }
    
    # p(C)
    # detection logit-linear with effort
    if (substr(model, 2, 2) == "C") {
      p_index <- "pC[t]"
      p_prior <- "
    for (t in 1:n.occasions) {
      l.p[t] ~ dnorm(beta.p[1] + beta.p[2] * effort[t], tau.p)
      logit(p[t]) <- l.p[t]
    } # t

    tau.p  <- pow(sigma.p, -2)
    sigma.p ~ dunif(0, 5)

    for (t in 1:2) {
      beta.p[t] ~ dlogis(0, 1)
    } # t"
    }
    
    
    # gamma --------------------------------------------------------------------
    if (substr(model, 3, 3) == "A") {
      gamma_index <- "gamma[gammaA[t]]"
      gamma_inner.index <- "gammaA[t]"
      gamma_prior <- "
    for (t in 1:n.gammaA) {
      gamma[t] ~ dbeta(shape1[t], shape2[t])
    }
    "
    }
    
    if (substr(model, 3, 3) == "B") {
      gamma_index <- "gamma[gammaB[t]]"
      gamma_inner.index <- "gammaB[t]"
      gamma_prior <- "
    for (t in 1:n.gammaB) {
      gamma[t] ~ dbeta(shape1[t], shape2[t])
    }
    "
    }
    
    if (substr(model, 3, 3) == "C") {
      gamma_index <- "gamma[gammaC[t]]"
      gamma_inner.index <- "gammaC[t]"
      gamma_prior <- "
    for (t in 1:n.gammaC) {
      gamma[t] ~ dbeta(shape1[t], shape2[t])
    }
    "
    }
    
    # psi ----------------------------------------------------------------------
    
    if (substr(model, 4, 4) == "A") {
      
      psi_prior <- "
    for (t in 1:n.phiA) {
      psiAB[t] ~ dbeta(1, 1)
      psiBA[t] ~ dbeta(1, 1)
    }
    "
      
      psiAB_index  <- "psiAB[phiA[t]]"
      psiBA_index  <- "psiBA[phiA[t]]"
      
    }
    
    if (substr(model, 4, 4) == "B") {
      psi_prior <- "
    for (t in 1:n.phiC) {
      psiAB[t] ~ dbeta(1, 1)
      psiBA[t] ~ dbeta(1, 1)
    }
    
    "
      
      psiAB_index <- "psiAB[t]"
      psiBA_index <- "psiBA[t]"

    }
    
    if (substr(model, 4, 4) == "C") {
      psi_prior <- "
    for (t in 1:n.gammaC) {
      psiAB[t] ~ dbeta(1, 1)
      psiBA[t] ~ dbeta(1, 1)
    }
    
    "
      
      psiAB_index <- "psiAB[gammaC[t]]"
      psiBA_index <- "psiBA[gammaC[t]]"
      
    }

    return(
      list(
        "phi_index" = phi_index,
        "phi_prior" = phi_prior,
        "p_index" = p_index,
        "p_prior" = p_prior,
        "gamma_index" = gamma_index,
        "gamma_inner.index" = gamma_inner.index,
        "gamma_prior" = gamma_prior,
        "Nsuper" = Nsuper,
        "psi_prior" = psi_prior,
        "psiAB_index" = psiAB_index,
        "psiBA_index" = psiBA_index
      )
    )
  }
  
  # list2env(param_indexer(), envir = .GlobalEnv)
  
  params        <- param_indexer(modelID)
  phi_index     <- params$phi_index
  phi_prior     <- params$phi_prior
  p_index       <- params$p_index
  p_prior       <- params$p_prior
  gamma_index   <- params$gamma_index
  gamma_inner.index <- params$gamma_inner.index
  gamma_prior   <- params$gamma_prior
  Nsuper        <- params$Nsuper
  psi_prior     <- params$psi_prior
  psiAB_index   <- params$psiAB_index
  psiBA_index   <- params$psiBA_index
  
  
  #### MODEL ===================================================================
  
  model_file <-
    paste0(
      "# ",
      header,
      "\n\nmodel{\n\n
    ############################################################################
    ########## PRIORS ##########################################################
    ############################################################################
      \n",
      phi_prior,
      "\n",
      p_prior,
      "\n",
      gamma_prior,
      "\n",
      psi_prior,
      "\n",
      "
    ############################################################################
    ########## LIKELIHOOD ######################################################
    ############################################################################
      ",
      #### OMEGA ===============================================================
      "
      
    for (t in 1:(n.occasions-1)){

    #------------------------------------------------------------
    # omega[from, to, t]
    #------------------------------------------------------------

      # From state 1 (not yet entered) — can only enter as age 2
      omega[1,  1, t] <- gamma[ 1, t]    # remain not-entered
      omega[1,  2, t] <- gamma[ 2, t]    # enter ID as age 2
      omega[1,  3, t] <- gamma[ 3, t]    # enter BC as age 2
      omega[1,  4, t] <- gamma[ 4, t]    # enter ID as age 3
      omega[1,  5, t] <- gamma[ 5, t]    # ...
      omega[1,  6, t] <- gamma[ 6, t]
      omega[1,  7, t] <- gamma[ 7, t]
      omega[1,  8, t] <- gamma[ 8, t]
      omega[1,  9, t] <- gamma[ 9, t]
      omega[1, 10, t] <- gamma[10, t]
      omega[1, 11, t] <- gamma[11, t]
      omega[1, 12, t] <- gamma[12, t]
      omega[1, 13, t] <- gamma[13, t]
      omega[1, 14, t] <- gamma[14, t]
      omega[1, 15, t] <- gamma[15, t]
      omega[1, 16, t] <- gamma[16, t]
      omega[1, 17, t] <- gamma[17, t]
      omega[1, 18, t] <- gamma[18, t]
      omega[1, 19, t] <- gamma[19, t]
      omega[1, 20, t] <- gamma[20, t]
      omega[1, 21, t] <- gamma[21, t]
      omega[1, 22, t] <- gamma[22, t]
      omega[1, 23, t] <- gamma[23, t]
      omega[1, 24, t] <- gamma[24, t]
      omega[1, 25, t] <- gamma[25, t]
      omega[1, 26, t] <- gamma[26, t]
      omega[1, 27, t] <- gamma[27, t]
      omega[1, 28, t] <- gamma[28, t]
      omega[1, 29, t] <- gamma[29, t]
      omega[1, 30, t] <- gamma[30, t]   # enter ID as age 16
      omega[1, 31, t] <- gamma[31, t]   # enter BC as age 16
      omega[1, 32, t] <- 0              # no entry to death
  
      # From state 2 (age 2, ID)
      omega[2,  1, t] <- 0
      omega[2,  2, t] <- 0
      omega[2,  3, t] <- 0
      omega[2,  4, t] <- phi[", phi_index, "[1, t]] * (1 - psi[", psiAB_index, "[1, t]])     # survive, stay A -> age 3 A
      omega[2,  5, t] <- phi[", phi_index, "[1, t]] * psi[", psiAB_index, "[1, t]]           # survive, move  -> age 3 B
      omega[2,  6, t] <- 0
      omega[2,  7, t] <- 0
      omega[2,  8, t] <- 0
      omega[2,  9, t] <- 0
      omega[2, 10, t] <- 0
      omega[2, 11, t] <- 0
      omega[2, 12, t] <- 0
      omega[2, 13, t] <- 0
      omega[2, 14, t] <- 0
      omega[2, 15, t] <- 0
      omega[2, 16, t] <- 0
      omega[2, 17, t] <- 0
      omega[2, 18, t] <- 0
      omega[2, 19, t] <- 0
      omega[2, 20, t] <- 0
      omega[2, 21, t] <- 0
      omega[2, 22, t] <- 0
      omega[2, 23, t] <- 0
      omega[2, 24, t] <- 0
      omega[2, 25, t] <- 0
      omega[2, 26, t] <- 0
      omega[2, 27, t] <- 0
      omega[2, 28, t] <- 0
      omega[2, 29, t] <- 0
      omega[2, 30, t] <- 0
      omega[2, 31, t] <- 0
      omega[2, 32, t] <- 1 - phi[", phi_index, "[1, t]]
  
      # From state 3 (age 2, BC)
      omega[3,  1, t] <- 0
      omega[3,  2, t] <- 0
      omega[3,  3, t] <- 0
      omega[3,  4, t] <- phi[", phi_index, "[2, t]] * psi[", psiBA_index, "[2, t]]           # survive, move  -> age 3 ID
      omega[3,  5, t] <- phi[", phi_index, "[2, t]] * (1 - psi[", psiBA_index, "[2, t]])     # survive, stay BC -> age 3 BC
      omega[3,  6, t] <- 0
      omega[3,  7, t] <- 0
      omega[3,  8, t] <- 0
      omega[3,  9, t] <- 0
      omega[3, 10, t] <- 0
      omega[3, 11, t] <- 0
      omega[3, 12, t] <- 0
      omega[3, 13, t] <- 0
      omega[3, 14, t] <- 0
      omega[3, 15, t] <- 0
      omega[3, 16, t] <- 0
      omega[3, 17, t] <- 0
      omega[3, 18, t] <- 0
      omega[3, 19, t] <- 0
      omega[3, 20, t] <- 0
      omega[3, 21, t] <- 0
      omega[3, 22, t] <- 0
      omega[3, 23, t] <- 0
      omega[3, 24, t] <- 0
      omega[3, 25, t] <- 0
      omega[3, 26, t] <- 0
      omega[3, 27, t] <- 0
      omega[3, 28, t] <- 0
      omega[3, 29, t] <- 0
      omega[3, 30, t] <- 0
      omega[3, 31, t] <- 0
      omega[3, 32, t] <- 1 - phi[", phi_index, "[2, t]]
  
      # From state 4 (age 3, ID)
      omega[4,  1, t] <- 0
      omega[4,  2, t] <- 0
      omega[4,  3, t] <- 0
      omega[4,  4, t] <- 0
      omega[4,  5, t] <- 0
      omega[4,  6, t] <- phi[", phi_index, "[3, t]] * (1 - psi[", psiAB_index, "[3, t]])
      omega[4,  7, t] <- phi[", phi_index, "[3, t]] * psi[", psiAB_index, "[3, t]]
      omega[4,  8, t] <- 0
      omega[4,  9, t] <- 0
      omega[4, 10, t] <- 0
      omega[4, 11, t] <- 0
      omega[4, 12, t] <- 0
      omega[4, 13, t] <- 0
      omega[4, 14, t] <- 0
      omega[4, 15, t] <- 0
      omega[4, 16, t] <- 0
      omega[4, 17, t] <- 0
      omega[4, 18, t] <- 0
      omega[4, 19, t] <- 0
      omega[4, 20, t] <- 0
      omega[4, 21, t] <- 0
      omega[4, 22, t] <- 0
      omega[4, 23, t] <- 0
      omega[4, 24, t] <- 0
      omega[4, 25, t] <- 0
      omega[4, 26, t] <- 0
      omega[4, 27, t] <- 0
      omega[4, 28, t] <- 0
      omega[4, 29, t] <- 0
      omega[4, 30, t] <- 0
      omega[4, 31, t] <- 0
      omega[4, 32, t] <- 1 - phi[", phi_index, "[3, t]]
  
      # From state 5 (age 3, BC)
      omega[5,  1, t] <- 0
      omega[5,  2, t] <- 0
      omega[5,  3, t] <- 0
      omega[5,  4, t] <- 0
      omega[5,  5, t] <- 0
      omega[5,  6, t] <- phi[", phi_index, "[4, t]] * psi[", psiBA_index, "[4, t]]
      omega[5,  7, t] <- phi[", phi_index, "[4, t]] * (1 - psi[", psiBA_index, "[4, t]])
      omega[5,  8, t] <- 0
      omega[5,  9, t] <- 0
      omega[5, 10, t] <- 0
      omega[5, 11, t] <- 0
      omega[5, 12, t] <- 0
      omega[5, 13, t] <- 0
      omega[5, 14, t] <- 0
      omega[5, 15, t] <- 0
      omega[5, 16, t] <- 0
      omega[5, 17, t] <- 0
      omega[5, 18, t] <- 0
      omega[5, 19, t] <- 0
      omega[5, 20, t] <- 0
      omega[5, 21, t] <- 0
      omega[5, 22, t] <- 0
      omega[5, 23, t] <- 0
      omega[5, 24, t] <- 0
      omega[5, 25, t] <- 0
      omega[5, 26, t] <- 0
      omega[5, 27, t] <- 0
      omega[5, 28, t] <- 0
      omega[5, 29, t] <- 0
      omega[5, 30, t] <- 0
      omega[5, 31, t] <- 0
      omega[5, 32, t] <- 1 - phi[", phi_index, "[4, t]]
  
      # From state 6 (age 4, ID)
      omega[6,  1, t] <- 0
      omega[6,  2, t] <- 0
      omega[6,  3, t] <- 0
      omega[6,  4, t] <- 0
      omega[6,  5, t] <- 0
      omega[6,  6, t] <- 0
      omega[6,  7, t] <- 0
      omega[6,  8, t] <- phi[", phi_index, "[5, t]] * (1 - psi[", psiAB_index, "[5, t]])
      omega[6,  9, t] <- phi[", phi_index, "[5, t]] * psi[", psiAB_index, "[5, t]]
      omega[6, 10, t] <- 0
      omega[6, 11, t] <- 0
      omega[6, 12, t] <- 0
      omega[6, 13, t] <- 0
      omega[6, 14, t] <- 0
      omega[6, 15, t] <- 0
      omega[6, 16, t] <- 0
      omega[6, 17, t] <- 0
      omega[6, 18, t] <- 0
      omega[6, 19, t] <- 0
      omega[6, 20, t] <- 0
      omega[6, 21, t] <- 0
      omega[6, 22, t] <- 0
      omega[6, 23, t] <- 0
      omega[6, 24, t] <- 0
      omega[6, 25, t] <- 0
      omega[6, 26, t] <- 0
      omega[6, 27, t] <- 0
      omega[6, 28, t] <- 0
      omega[6, 29, t] <- 0
      omega[6, 30, t] <- 0
      omega[6, 31, t] <- 0
      omega[6, 32, t] <- 1 - phi[", phi_index, "[5, t]]
  
      # From state 7 (age 4, BC)
      omega[7,  1, t] <- 0
      omega[7,  2, t] <- 0
      omega[7,  3, t] <- 0
      omega[7,  4, t] <- 0
      omega[7,  5, t] <- 0
      omega[7,  6, t] <- 0
      omega[7,  7, t] <- 0
      omega[7,  8, t] <- phi[", phi_index, "[6, t]] * psi[", psiBA_index, "[6, t]]
      omega[7,  9, t] <- phi[", phi_index, "[6, t]] * (1 - psi[", psiBA_index, "[6, t]])
      omega[7, 10, t] <- 0
      omega[7, 11, t] <- 0
      omega[7, 12, t] <- 0
      omega[7, 13, t] <- 0
      omega[7, 14, t] <- 0
      omega[7, 15, t] <- 0
      omega[7, 16, t] <- 0
      omega[7, 17, t] <- 0
      omega[7, 18, t] <- 0
      omega[7, 19, t] <- 0
      omega[7, 20, t] <- 0
      omega[7, 21, t] <- 0
      omega[7, 22, t] <- 0
      omega[7, 23, t] <- 0
      omega[7, 24, t] <- 0
      omega[7, 25, t] <- 0
      omega[7, 26, t] <- 0
      omega[7, 27, t] <- 0
      omega[7, 28, t] <- 0
      omega[7, 29, t] <- 0
      omega[7, 30, t] <- 0
      omega[7, 31, t] <- 0
      omega[7, 32, t] <- 1 - phi[", phi_index, "[6, t]]
  
      # From state 8 (age 5, ID)
      omega[8,  1, t] <- 0
      omega[8,  2, t] <- 0
      omega[8,  3, t] <- 0
      omega[8,  4, t] <- 0
      omega[8,  5, t] <- 0
      omega[8,  6, t] <- 0
      omega[8,  7, t] <- 0
      omega[8,  8, t] <- 0
      omega[8,  9, t] <- 0
      omega[8, 10, t] <- phi[", phi_index, "[7, t]] * (1 - psi[", psiAB_index, "[7, t]])
      omega[8, 11, t] <- phi[", phi_index, "[7, t]] * psi[", psiAB_index, "[7, t]]
      omega[8, 12, t] <- 0
      omega[8, 13, t] <- 0
      omega[8, 14, t] <- 0
      omega[8, 15, t] <- 0
      omega[8, 16, t] <- 0
      omega[8, 17, t] <- 0
      omega[8, 18, t] <- 0
      omega[8, 19, t] <- 0
      omega[8, 20, t] <- 0
      omega[8, 21, t] <- 0
      omega[8, 22, t] <- 0
      omega[8, 23, t] <- 0
      omega[8, 24, t] <- 0
      omega[8, 25, t] <- 0
      omega[8, 26, t] <- 0
      omega[8, 27, t] <- 0
      omega[8, 28, t] <- 0
      omega[8, 29, t] <- 0
      omega[8, 30, t] <- 0
      omega[8, 31, t] <- 0
      omega[8, 32, t] <- 1 - phi[", phi_index, "[7, t]]
  
      # From state 9 (age 5, BC)
      omega[9,  1, t] <- 0
      omega[9,  2, t] <- 0
      omega[9,  3, t] <- 0
      omega[9,  4, t] <- 0
      omega[9,  5, t] <- 0
      omega[9,  6, t] <- 0
      omega[9,  7, t] <- 0
      omega[9,  8, t] <- 0
      omega[9,  9, t] <- 0
      omega[9, 10, t] <- phi[", phi_index, "[8, t]] * psi[", psiBA_index, "[8, t]]
      omega[9, 11, t] <- phi[", phi_index, "[8, t]] * (1 - psi[", psiBA_index, "[8, t]])
      omega[9, 12, t] <- 0
      omega[9, 13, t] <- 0
      omega[9, 14, t] <- 0
      omega[9, 15, t] <- 0
      omega[9, 16, t] <- 0
      omega[9, 17, t] <- 0
      omega[9, 18, t] <- 0
      omega[9, 19, t] <- 0
      omega[9, 20, t] <- 0
      omega[9, 21, t] <- 0
      omega[9, 22, t] <- 0
      omega[9, 23, t] <- 0
      omega[9, 24, t] <- 0
      omega[9, 25, t] <- 0
      omega[9, 26, t] <- 0
      omega[9, 27, t] <- 0
      omega[9, 28, t] <- 0
      omega[9, 29, t] <- 0
      omega[9, 30, t] <- 0
      omega[9, 31, t] <- 0
      omega[9, 32, t] <- 1 - phi[", phi_index, "[8, t]]
  
      # From state 10 (age 6, ID)
      omega[10,  1, t] <- 0
      omega[10,  2, t] <- 0
      omega[10,  3, t] <- 0
      omega[10,  4, t] <- 0
      omega[10,  5, t] <- 0
      omega[10,  6, t] <- 0
      omega[10,  7, t] <- 0
      omega[10,  8, t] <- 0
      omega[10,  9, t] <- 0
      omega[10, 10, t] <- 0
      omega[10, 11, t] <- 0
      omega[10, 12, t] <- phi[", phi_index, "[9, t]] * (1 - psi[", psiAB_index, "[9, t]])
      omega[10, 13, t] <- phi[", phi_index, "[9, t]] * psi[", psiAB_index, "[9, t]]
      omega[10, 14, t] <- 0
      omega[10, 15, t] <- 0
      omega[10, 16, t] <- 0
      omega[10, 17, t] <- 0
      omega[10, 18, t] <- 0
      omega[10, 19, t] <- 0
      omega[10, 20, t] <- 0
      omega[10, 21, t] <- 0
      omega[10, 22, t] <- 0
      omega[10, 23, t] <- 0
      omega[10, 24, t] <- 0
      omega[10, 25, t] <- 0
      omega[10, 26, t] <- 0
      omega[10, 27, t] <- 0
      omega[10, 28, t] <- 0
      omega[10, 29, t] <- 0
      omega[10, 30, t] <- 0
      omega[10, 31, t] <- 0
      omega[10, 32, t] <- 1 - phi[", phi_index, "[9, t]]
  
      # From state 11 (age 6, BC)
      omega[11,  1, t] <- 0
      omega[11,  2, t] <- 0
      omega[11,  3, t] <- 0
      omega[11,  4, t] <- 0
      omega[11,  5, t] <- 0
      omega[11,  6, t] <- 0
      omega[11,  7, t] <- 0
      omega[11,  8, t] <- 0
      omega[11,  9, t] <- 0
      omega[11, 10, t] <- 0
      omega[11, 11, t] <- 0
      omega[11, 12, t] <- phi[", phi_index, "[10, t]] * psi[", psiBA_index, "[10, t]]
      omega[11, 13, t] <- phi[", phi_index, "[10, t]] * (1 - psi[", psiBA_index, "[10, t]])
      omega[11, 14, t] <- 0
      omega[11, 15, t] <- 0
      omega[11, 16, t] <- 0
      omega[11, 17, t] <- 0
      omega[11, 18, t] <- 0
      omega[11, 19, t] <- 0
      omega[11, 20, t] <- 0
      omega[11, 21, t] <- 0
      omega[11, 22, t] <- 0
      omega[11, 23, t] <- 0
      omega[11, 24, t] <- 0
      omega[11, 25, t] <- 0
      omega[11, 26, t] <- 0
      omega[11, 27, t] <- 0
      omega[11, 28, t] <- 0
      omega[11, 29, t] <- 0
      omega[11, 30, t] <- 0
      omega[11, 31, t] <- 0
      omega[11, 32, t] <- 1 - phi[", phi_index, "[10, t]]
  
      # From state 12 (age 7, ID)
      omega[12,  1, t] <- 0
      omega[12,  2, t] <- 0
      omega[12,  3, t] <- 0
      omega[12,  4, t] <- 0
      omega[12,  5, t] <- 0
      omega[12,  6, t] <- 0
      omega[12,  7, t] <- 0
      omega[12,  8, t] <- 0
      omega[12,  9, t] <- 0
      omega[12, 10, t] <- 0
      omega[12, 11, t] <- 0
      omega[12, 12, t] <- 0
      omega[12, 13, t] <- 0
      omega[12, 14, t] <- phi[", phi_index, "[11, t]] * (1 - psi[", psiAB_index, "[11, t]])
      omega[12, 15, t] <- phi[", phi_index, "[11, t]] * psi[", psiAB_index, "[11, t]]
      omega[12, 16, t] <- 0
      omega[12, 17, t] <- 0
      omega[12, 18, t] <- 0
      omega[12, 19, t] <- 0
      omega[12, 20, t] <- 0
      omega[12, 21, t] <- 0
      omega[12, 22, t] <- 0
      omega[12, 23, t] <- 0
      omega[12, 24, t] <- 0
      omega[12, 25, t] <- 0
      omega[12, 26, t] <- 0
      omega[12, 27, t] <- 0
      omega[12, 28, t] <- 0
      omega[12, 29, t] <- 0
      omega[12, 30, t] <- 0
      omega[12, 31, t] <- 0
      omega[12, 32, t] <- 1 - phi[", phi_index, "[11, t]]
  
      # From state 13 (age 7, BC)
      omega[13,  1, t] <- 0
      omega[13,  2, t] <- 0
      omega[13,  3, t] <- 0
      omega[13,  4, t] <- 0
      omega[13,  5, t] <- 0
      omega[13,  6, t] <- 0
      omega[13,  7, t] <- 0
      omega[13,  8, t] <- 0
      omega[13,  9, t] <- 0
      omega[13, 10, t] <- 0
      omega[13, 11, t] <- 0
      omega[13, 12, t] <- 0
      omega[13, 13, t] <- 0
      omega[13, 14, t] <- phi[", phi_index, "[12, t]] * psi[", psiBA_index, "[12, t]]
      omega[13, 15, t] <- phi[", phi_index, "[12, t]] * (1 - psi[", psiBA_index, "[12, t]])
      omega[13, 16, t] <- 0
      omega[13, 17, t] <- 0
      omega[13, 18, t] <- 0
      omega[13, 19, t] <- 0
      omega[13, 20, t] <- 0
      omega[13, 21, t] <- 0
      omega[13, 22, t] <- 0
      omega[13, 23, t] <- 0
      omega[13, 24, t] <- 0
      omega[13, 25, t] <- 0
      omega[13, 26, t] <- 0
      omega[13, 27, t] <- 0
      omega[13, 28, t] <- 0
      omega[13, 29, t] <- 0
      omega[13, 30, t] <- 0
      omega[13, 31, t] <- 0
      omega[13, 32, t] <- 1 - phi[", phi_index, "[12, t]]
  
      # From state 14 (age 8, ID)
      omega[14,  1, t] <- 0
      omega[14,  2, t] <- 0
      omega[14,  3, t] <- 0
      omega[14,  4, t] <- 0
      omega[14,  5, t] <- 0
      omega[14,  6, t] <- 0
      omega[14,  7, t] <- 0
      omega[14,  8, t] <- 0
      omega[14,  9, t] <- 0
      omega[14, 10, t] <- 0
      omega[14, 11, t] <- 0
      omega[14, 12, t] <- 0
      omega[14, 13, t] <- 0
      omega[14, 14, t] <- 0
      omega[14, 15, t] <- 0
      omega[14, 16, t] <- phi[", phi_index, "[13, t]] * (1 - psi[", psiAB_index, "[13, t]])
      omega[14, 17, t] <- phi[", phi_index, "[13, t]] * psi[", psiAB_index, "[13, t]]
      omega[14, 18, t] <- 0
      omega[14, 19, t] <- 0
      omega[14, 20, t] <- 0
      omega[14, 21, t] <- 0
      omega[14, 22, t] <- 0
      omega[14, 23, t] <- 0
      omega[14, 24, t] <- 0
      omega[14, 25, t] <- 0
      omega[14, 26, t] <- 0
      omega[14, 27, t] <- 0
      omega[14, 28, t] <- 0
      omega[14, 29, t] <- 0
      omega[14, 30, t] <- 0
      omega[14, 31, t] <- 0
      omega[14, 32, t] <- 1 - phi[", phi_index, "[13, t]]
  
      # From state 15 (age 8, BC)
      omega[15,  1, t] <- 0
      omega[15,  2, t] <- 0
      omega[15,  3, t] <- 0
      omega[15,  4, t] <- 0
      omega[15,  5, t] <- 0
      omega[15,  6, t] <- 0
      omega[15,  7, t] <- 0
      omega[15,  8, t] <- 0
      omega[15,  9, t] <- 0
      omega[15, 10, t] <- 0
      omega[15, 11, t] <- 0
      omega[15, 12, t] <- 0
      omega[15, 13, t] <- 0
      omega[15, 14, t] <- 0
      omega[15, 15, t] <- 0
      omega[15, 16, t] <- phi[", phi_index, "[14, t]] * psi[", psiBA_index, "[14, t]]
      omega[15, 17, t] <- phi[", phi_index, "[14, t]] * (1 - psi[", psiBA_index, "[14, t]])
      omega[15, 18, t] <- 0
      omega[15, 19, t] <- 0
      omega[15, 20, t] <- 0
      omega[15, 21, t] <- 0
      omega[15, 22, t] <- 0
      omega[15, 23, t] <- 0
      omega[15, 24, t] <- 0
      omega[15, 25, t] <- 0
      omega[15, 26, t] <- 0
      omega[15, 27, t] <- 0
      omega[15, 28, t] <- 0
      omega[15, 29, t] <- 0
      omega[15, 30, t] <- 0
      omega[15, 31, t] <- 0
      omega[15, 32, t] <- 1 - phi[", phi_index, "[14, t]]
  
      # From state 16 (age 9, ID)
      omega[16,  1, t] <- 0
      omega[16,  2, t] <- 0
      omega[16,  3, t] <- 0
      omega[16,  4, t] <- 0
      omega[16,  5, t] <- 0
      omega[16,  6, t] <- 0
      omega[16,  7, t] <- 0
      omega[16,  8, t] <- 0
      omega[16,  9, t] <- 0
      omega[16, 10, t] <- 0
      omega[16, 11, t] <- 0
      omega[16, 12, t] <- 0
      omega[16, 13, t] <- 0
      omega[16, 14, t] <- 0
      omega[16, 15, t] <- 0
      omega[16, 16, t] <- 0
      omega[16, 17, t] <- 0
      omega[16, 18, t] <- phi[", phi_index, "[15, t]] * (1 - psi[", psiAB_index, "[15, t]])
      omega[16, 19, t] <- phi[", phi_index, "[15, t]] * psi[", psiAB_index, "[15, t]]
      omega[16, 20, t] <- 0
      omega[16, 21, t] <- 0
      omega[16, 22, t] <- 0
      omega[16, 23, t] <- 0
      omega[16, 24, t] <- 0
      omega[16, 25, t] <- 0
      omega[16, 26, t] <- 0
      omega[16, 27, t] <- 0
      omega[16, 28, t] <- 0
      omega[16, 29, t] <- 0
      omega[16, 30, t] <- 0
      omega[16, 31, t] <- 0
      omega[16, 32, t] <- 1 - phi[", phi_index, "[15, t]]
  
      # From state 17 (age 9, BC)
      omega[17,  1, t] <- 0
      omega[17,  2, t] <- 0
      omega[17,  3, t] <- 0
      omega[17,  4, t] <- 0
      omega[17,  5, t] <- 0
      omega[17,  6, t] <- 0
      omega[17,  7, t] <- 0
      omega[17,  8, t] <- 0
      omega[17,  9, t] <- 0
      omega[17, 10, t] <- 0
      omega[17, 11, t] <- 0
      omega[17, 12, t] <- 0
      omega[17, 13, t] <- 0
      omega[17, 14, t] <- 0
      omega[17, 15, t] <- 0
      omega[17, 16, t] <- 0
      omega[17, 17, t] <- 0
      omega[17, 18, t] <- phi[", phi_index, "[16, t]] * psi[", psiBA_index, "[16, t]]
      omega[17, 19, t] <- phi[", phi_index, "[16, t]] * (1 - psi[", psiBA_index, "[16, t]])
      omega[17, 20, t] <- 0
      omega[17, 21, t] <- 0
      omega[17, 22, t] <- 0
      omega[17, 23, t] <- 0
      omega[17, 24, t] <- 0
      omega[17, 25, t] <- 0
      omega[17, 26, t] <- 0
      omega[17, 27, t] <- 0
      omega[17, 28, t] <- 0
      omega[17, 29, t] <- 0
      omega[17, 30, t] <- 0
      omega[17, 31, t] <- 0
      omega[17, 32, t] <- 1 - phi[", phi_index, "[16, t]]
  
      # From state 18 (age 10, ID)
      omega[18,  1, t] <- 0
      omega[18,  2, t] <- 0
      omega[18,  3, t] <- 0
      omega[18,  4, t] <- 0
      omega[18,  5, t] <- 0
      omega[18,  6, t] <- 0
      omega[18,  7, t] <- 0
      omega[18,  8, t] <- 0
      omega[18,  9, t] <- 0
      omega[18, 10, t] <- 0
      omega[18, 11, t] <- 0
      omega[18, 12, t] <- 0
      omega[18, 13, t] <- 0
      omega[18, 14, t] <- 0
      omega[18, 15, t] <- 0
      omega[18, 16, t] <- 0
      omega[18, 17, t] <- 0
      omega[18, 18, t] <- 0
      omega[18, 19, t] <- 0
      omega[18, 20, t] <- phi[", phi_index, "[17, t]] * (1 - psi[", psiAB_index, "[17, t]])
      omega[18, 21, t] <- phi[", phi_index, "[17, t]] * psi[", psiAB_index, "[17, t]]
      omega[18, 22, t] <- 0
      omega[18, 23, t] <- 0
      omega[18, 24, t] <- 0
      omega[18, 25, t] <- 0
      omega[18, 26, t] <- 0
      omega[18, 27, t] <- 0
      omega[18, 28, t] <- 0
      omega[18, 29, t] <- 0
      omega[18, 30, t] <- 0
      omega[18, 31, t] <- 0
      omega[18, 32, t] <- 1 - phi[", phi_index, "[17, t]]
  
      # From state 19 (age 10, BC)
      omega[19,  1, t] <- 0
      omega[19,  2, t] <- 0
      omega[19,  3, t] <- 0
      omega[19,  4, t] <- 0
      omega[19,  5, t] <- 0
      omega[19,  6, t] <- 0
      omega[19,  7, t] <- 0
      omega[19,  8, t] <- 0
      omega[19,  9, t] <- 0
      omega[19, 10, t] <- 0
      omega[19, 11, t] <- 0
      omega[19, 12, t] <- 0
      omega[19, 13, t] <- 0
      omega[19, 14, t] <- 0
      omega[19, 15, t] <- 0
      omega[19, 16, t] <- 0
      omega[19, 17, t] <- 0
      omega[19, 18, t] <- 0
      omega[19, 19, t] <- 0
      omega[19, 20, t] <- phi[", phi_index, "[18, t]] * psi[", psiBA_index, "[18, t]]
      omega[19, 21, t] <- phi[", phi_index, "[18, t]] * (1 - psi[", psiBA_index, "[18, t]])
      omega[19, 22, t] <- 0
      omega[19, 23, t] <- 0
      omega[19, 24, t] <- 0
      omega[19, 25, t] <- 0
      omega[19, 26, t] <- 0
      omega[19, 27, t] <- 0
      omega[19, 28, t] <- 0
      omega[19, 29, t] <- 0
      omega[19, 30, t] <- 0
      omega[19, 31, t] <- 0
      omega[19, 32, t] <- 1 - phi[", phi_index, "[18, t]]
  
      # From state 20 (age 11, ID)
      omega[20,  1, t] <- 0
      omega[20,  2, t] <- 0
      omega[20,  3, t] <- 0
      omega[20,  4, t] <- 0
      omega[20,  5, t] <- 0
      omega[20,  6, t] <- 0
      omega[20,  7, t] <- 0
      omega[20,  8, t] <- 0
      omega[20,  9, t] <- 0
      omega[20, 10, t] <- 0
      omega[20, 11, t] <- 0
      omega[20, 12, t] <- 0
      omega[20, 13, t] <- 0
      omega[20, 14, t] <- 0
      omega[20, 15, t] <- 0
      omega[20, 16, t] <- 0
      omega[20, 17, t] <- 0
      omega[20, 18, t] <- 0
      omega[20, 19, t] <- 0
      omega[20, 20, t] <- 0
      omega[20, 21, t] <- 0
      omega[20, 22, t] <- phi[", phi_index, "[19, t]] * (1 - psi[", psiAB_index, "[19, t]])
      omega[20, 23, t] <- phi[", phi_index, "[19, t]] * psi[", psiAB_index, "[19, t]]
      omega[20, 24, t] <- 0
      omega[20, 25, t] <- 0
      omega[20, 26, t] <- 0
      omega[20, 27, t] <- 0
      omega[20, 28, t] <- 0
      omega[20, 29, t] <- 0
      omega[20, 30, t] <- 0
      omega[20, 31, t] <- 0
      omega[20, 32, t] <- 1 - phi[", phi_index, "[19, t]]
  
      # From state 21 (age 11, BC)
      omega[21,  1, t] <- 0
      omega[21,  2, t] <- 0
      omega[21,  3, t] <- 0
      omega[21,  4, t] <- 0
      omega[21,  5, t] <- 0
      omega[21,  6, t] <- 0
      omega[21,  7, t] <- 0
      omega[21,  8, t] <- 0
      omega[21,  9, t] <- 0
      omega[21, 10, t] <- 0
      omega[21, 11, t] <- 0
      omega[21, 12, t] <- 0
      omega[21, 13, t] <- 0
      omega[21, 14, t] <- 0
      omega[21, 15, t] <- 0
      omega[21, 16, t] <- 0
      omega[21, 17, t] <- 0
      omega[21, 18, t] <- 0
      omega[21, 19, t] <- 0
      omega[21, 20, t] <- 0
      omega[21, 21, t] <- 0
      omega[21, 22, t] <- phi[", phi_index, "[20, t]] * psi[", psiBA_index, "[20, t]]
      omega[21, 23, t] <- phi[", phi_index, "[20, t]] * (1 - psi[", psiBA_index, "[20, t]])
      omega[21, 24, t] <- 0
      omega[21, 25, t] <- 0
      omega[21, 26, t] <- 0
      omega[21, 27, t] <- 0
      omega[21, 28, t] <- 0
      omega[21, 29, t] <- 0
      omega[21, 30, t] <- 0
      omega[21, 31, t] <- 0
      omega[21, 32, t] <- 1 - phi[", phi_index, "[20, t]]
  
      # From state 22 (age 12, ID)
      omega[22,  1, t] <- 0
      omega[22,  2, t] <- 0
      omega[22,  3, t] <- 0
      omega[22,  4, t] <- 0
      omega[22,  5, t] <- 0
      omega[22,  6, t] <- 0
      omega[22,  7, t] <- 0
      omega[22,  8, t] <- 0
      omega[22,  9, t] <- 0
      omega[22, 10, t] <- 0
      omega[22, 11, t] <- 0
      omega[22, 12, t] <- 0
      omega[22, 13, t] <- 0
      omega[22, 14, t] <- 0
      omega[22, 15, t] <- 0
      omega[22, 16, t] <- 0
      omega[22, 17, t] <- 0
      omega[22, 18, t] <- 0
      omega[22, 19, t] <- 0
      omega[22, 20, t] <- 0
      omega[22, 21, t] <- 0
      omega[22, 22, t] <- 0
      omega[22, 23, t] <- 0
      omega[22, 24, t] <- phi[", phi_index, "[21, t]] * (1 - psi[", psiAB_index, "[21, t]])
      omega[22, 25, t] <- phi[", phi_index, "[21, t]] * psi[", psiAB_index, "[21, t]]
      omega[22, 26, t] <- 0
      omega[22, 27, t] <- 0
      omega[22, 28, t] <- 0
      omega[22, 29, t] <- 0
      omega[22, 30, t] <- 0
      omega[22, 31, t] <- 0
      omega[22, 32, t] <- 1 - phi[", phi_index, "[21, t]]
  
      # From state 23 (age 12, BC)
      omega[23,  1, t] <- 0
      omega[23,  2, t] <- 0
      omega[23,  3, t] <- 0
      omega[23,  4, t] <- 0
      omega[23,  5, t] <- 0
      omega[23,  6, t] <- 0
      omega[23,  7, t] <- 0
      omega[23,  8, t] <- 0
      omega[23,  9, t] <- 0
      omega[23, 10, t] <- 0
      omega[23, 11, t] <- 0
      omega[23, 12, t] <- 0
      omega[23, 13, t] <- 0
      omega[23, 14, t] <- 0
      omega[23, 15, t] <- 0
      omega[23, 16, t] <- 0
      omega[23, 17, t] <- 0
      omega[23, 18, t] <- 0
      omega[23, 19, t] <- 0
      omega[23, 20, t] <- 0
      omega[23, 21, t] <- 0
      omega[23, 22, t] <- 0
      omega[23, 23, t] <- 0
      omega[23, 24, t] <- phi[", phi_index, "[22, t]] * psi[", psiBA_index, "[22, t]]
      omega[23, 25, t] <- phi[", phi_index, "[22, t]] * (1 - psi[", psiBA_index, "[22, t]])
      omega[23, 26, t] <- 0
      omega[23, 27, t] <- 0
      omega[23, 28, t] <- 0
      omega[23, 29, t] <- 0
      omega[23, 30, t] <- 0
      omega[23, 31, t] <- 0
      omega[23, 32, t] <- 1 - phi[", phi_index, "[22, t]]
  
      # From state 24 (age 13, ID)
      omega[24,  1, t] <- 0
      omega[24,  2, t] <- 0
      omega[24,  3, t] <- 0
      omega[24,  4, t] <- 0
      omega[24,  5, t] <- 0
      omega[24,  6, t] <- 0
      omega[24,  7, t] <- 0
      omega[24,  8, t] <- 0
      omega[24,  9, t] <- 0
      omega[24, 10, t] <- 0
      omega[24, 11, t] <- 0
      omega[24, 12, t] <- 0
      omega[24, 13, t] <- 0
      omega[24, 14, t] <- 0
      omega[24, 15, t] <- 0
      omega[24, 16, t] <- 0
      omega[24, 17, t] <- 0
      omega[24, 18, t] <- 0
      omega[24, 19, t] <- 0
      omega[24, 20, t] <- 0
      omega[24, 21, t] <- 0
      omega[24, 22, t] <- 0
      omega[24, 23, t] <- 0
      omega[24, 24, t] <- 0
      omega[24, 25, t] <- 0
      omega[24, 26, t] <- phi[", phi_index, "[23, t]] * (1 - psi[", psiAB_index, "[23, t]])
      omega[24, 27, t] <- phi[", phi_index, "[23, t]] * psi[", psiAB_index, "[23, t]]
      omega[24, 28, t] <- 0
      omega[24, 29, t] <- 0
      omega[24, 30, t] <- 0
      omega[24, 31, t] <- 0
      omega[24, 32, t] <- 1 - phi[", phi_index, "[23, t]]
  
      # From state 25 (age 13, BC)
      omega[25,  1, t] <- 0
      omega[25,  2, t] <- 0
      omega[25,  3, t] <- 0
      omega[25,  4, t] <- 0
      omega[25,  5, t] <- 0
      omega[25,  6, t] <- 0
      omega[25,  7, t] <- 0
      omega[25,  8, t] <- 0
      omega[25,  9, t] <- 0
      omega[25, 10, t] <- 0
      omega[25, 11, t] <- 0
      omega[25, 12, t] <- 0
      omega[25, 13, t] <- 0
      omega[25, 14, t] <- 0
      omega[25, 15, t] <- 0
      omega[25, 16, t] <- 0
      omega[25, 17, t] <- 0
      omega[25, 18, t] <- 0
      omega[25, 19, t] <- 0
      omega[25, 20, t] <- 0
      omega[25, 21, t] <- 0
      omega[25, 22, t] <- 0
      omega[25, 23, t] <- 0
      omega[25, 24, t] <- 0
      omega[25, 25, t] <- 0
      omega[25, 26, t] <- phi[", phi_index, "[24, t]] * psi[", psiBA_index, "[24, t]]
      omega[25, 27, t] <- phi[", phi_index, "[24, t]] * (1 - psi[", psiBA_index, "[24, t]])
      omega[25, 28, t] <- 0
      omega[25, 29, t] <- 0
      omega[25, 30, t] <- 0
      omega[25, 31, t] <- 0
      omega[25, 32, t] <- 1 - phi[", phi_index, "[24, t]]
  
      # From state 26 (age 14, ID)
      omega[26,  1, t] <- 0
      omega[26,  2, t] <- 0
      omega[26,  3, t] <- 0
      omega[26,  4, t] <- 0
      omega[26,  5, t] <- 0
      omega[26,  6, t] <- 0
      omega[26,  7, t] <- 0
      omega[26,  8, t] <- 0
      omega[26,  9, t] <- 0
      omega[26, 10, t] <- 0
      omega[26, 11, t] <- 0
      omega[26, 12, t] <- 0
      omega[26, 13, t] <- 0
      omega[26, 14, t] <- 0
      omega[26, 15, t] <- 0
      omega[26, 16, t] <- 0
      omega[26, 17, t] <- 0
      omega[26, 18, t] <- 0
      omega[26, 19, t] <- 0
      omega[26, 20, t] <- 0
      omega[26, 21, t] <- 0
      omega[26, 22, t] <- 0
      omega[26, 23, t] <- 0
      omega[26, 24, t] <- 0
      omega[26, 25, t] <- 0
      omega[26, 26, t] <- 0
      omega[26, 27, t] <- 0
      omega[26, 28, t] <- phi[", phi_index, "[25, t]] * (1 - psi[", psiAB_index, "[25, t]])
      omega[26, 29, t] <- phi[", phi_index, "[25, t]] * psi[", psiAB_index, "[25, t]]
      omega[26, 30, t] <- 0
      omega[26, 31, t] <- 0
      omega[26, 32, t] <- 1 - phi[", phi_index, "[25, t]]
  
      # From state 27 (age 14, BC)
      omega[27,  1, t] <- 0
      omega[27,  2, t] <- 0
      omega[27,  3, t] <- 0
      omega[27,  4, t] <- 0
      omega[27,  5, t] <- 0
      omega[27,  6, t] <- 0
      omega[27,  7, t] <- 0
      omega[27,  8, t] <- 0
      omega[27,  9, t] <- 0
      omega[27, 10, t] <- 0
      omega[27, 11, t] <- 0
      omega[27, 12, t] <- 0
      omega[27, 13, t] <- 0
      omega[27, 14, t] <- 0
      omega[27, 15, t] <- 0
      omega[27, 16, t] <- 0
      omega[27, 17, t] <- 0
      omega[27, 18, t] <- 0
      omega[27, 19, t] <- 0
      omega[27, 20, t] <- 0
      omega[27, 21, t] <- 0
      omega[27, 22, t] <- 0
      omega[27, 23, t] <- 0
      omega[27, 24, t] <- 0
      omega[27, 25, t] <- 0
      omega[27, 26, t] <- 0
      omega[27, 27, t] <- 0
      omega[27, 28, t] <- phi[", phi_index, "[26, t]] * psi[", psiBA_index, "[26, t]]
      omega[27, 29, t] <- phi[", phi_index, "[26, t]] * (1 - psi[", psiBA_index, "[26, t]])
      omega[27, 30, t] <- 0
      omega[27, 31, t] <- 0
      omega[27, 32, t] <- 1 - phi[", phi_index, "[26, t]]
  
      # From state 28 (age 15, ID)
      omega[28,  1, t] <- 0
      omega[28,  2, t] <- 0
      omega[28,  3, t] <- 0
      omega[28,  4, t] <- 0
      omega[28,  5, t] <- 0
      omega[28,  6, t] <- 0
      omega[28,  7, t] <- 0
      omega[28,  8, t] <- 0
      omega[28,  9, t] <- 0
      omega[28, 10, t] <- 0
      omega[28, 11, t] <- 0
      omega[28, 12, t] <- 0
      omega[28, 13, t] <- 0
      omega[28, 14, t] <- 0
      omega[28, 15, t] <- 0
      omega[28, 16, t] <- 0
      omega[28, 17, t] <- 0
      omega[28, 18, t] <- 0
      omega[28, 19, t] <- 0
      omega[28, 20, t] <- 0
      omega[28, 21, t] <- 0
      omega[28, 22, t] <- 0
      omega[28, 23, t] <- 0
      omega[28, 24, t] <- 0
      omega[28, 25, t] <- 0
      omega[28, 26, t] <- 0
      omega[28, 27, t] <- 0
      omega[28, 28, t] <- 0
      omega[28, 29, t] <- 0
      omega[28, 30, t] <- phi[", phi_index, "[27, t]] * (1 - psi[", psiAB_index, "[27, t]])
      omega[28, 31, t] <- phi[", phi_index, "[27, t]] * psi[", psiAB_index, "[27, t]]
      omega[28, 32, t] <- 1 - phi[", phi_index, "[27, t]]
  
      # From state 29 (age 15, BC)
      omega[29,  1, t] <- 0
      omega[29,  2, t] <- 0
      omega[29,  3, t] <- 0
      omega[29,  4, t] <- 0
      omega[29,  5, t] <- 0
      omega[29,  6, t] <- 0
      omega[29,  7, t] <- 0
      omega[29,  8, t] <- 0
      omega[29,  9, t] <- 0
      omega[29, 10, t] <- 0
      omega[29, 11, t] <- 0
      omega[29, 12, t] <- 0
      omega[29, 13, t] <- 0
      omega[29, 14, t] <- 0
      omega[29, 15, t] <- 0
      omega[29, 16, t] <- 0
      omega[29, 17, t] <- 0
      omega[29, 18, t] <- 0
      omega[29, 19, t] <- 0
      omega[29, 20, t] <- 0
      omega[29, 21, t] <- 0
      omega[29, 22, t] <- 0
      omega[29, 23, t] <- 0
      omega[29, 24, t] <- 0
      omega[29, 25, t] <- 0
      omega[29, 26, t] <- 0
      omega[29, 27, t] <- 0
      omega[29, 28, t] <- 0
      omega[29, 29, t] <- 0
      omega[29, 30, t] <- phi[", phi_index, "[28, t]] * psi[", psiBA_index, "[28, t]]
      omega[29, 31, t] <- phi[", phi_index, "[28, t]] * (1 - psi[", psiBA_index, "[28, t]])
      omega[29, 32, t] <- 1 - phi[", phi_index, "[28, t]]
  
      # From state 30 (age 16, ID) — max age, all die
      omega[30,  1, t] <- 0
      omega[30,  2, t] <- 0
      omega[30,  3, t] <- 0
      omega[30,  4, t] <- 0
      omega[30,  5, t] <- 0
      omega[30,  6, t] <- 0
      omega[30,  7, t] <- 0
      omega[30,  8, t] <- 0
      omega[30,  9, t] <- 0
      omega[30, 10, t] <- 0
      omega[30, 11, t] <- 0
      omega[30, 12, t] <- 0
      omega[30, 13, t] <- 0
      omega[30, 14, t] <- 0
      omega[30, 15, t] <- 0
      omega[30, 16, t] <- 0
      omega[30, 17, t] <- 0
      omega[30, 18, t] <- 0
      omega[30, 19, t] <- 0
      omega[30, 20, t] <- 0
      omega[30, 21, t] <- 0
      omega[30, 22, t] <- 0
      omega[30, 23, t] <- 0
      omega[30, 24, t] <- 0
      omega[30, 25, t] <- 0
      omega[30, 26, t] <- 0
      omega[30, 27, t] <- 0
      omega[30, 28, t] <- 0
      omega[30, 29, t] <- 0
      omega[30, 30, t] <- 0
      omega[30, 31, t] <- 0
      omega[30, 32, t] <- 1   # RIP
  
  
      ### This section will no longer be deterministic if using 
      ###   within-year observations
      # From state 31 (age 16, BC) — max age, all die
      omega[31,  1, t] <- 0
      omega[31,  2, t] <- 0
      omega[31,  3, t] <- 0
      omega[31,  4, t] <- 0
      omega[31,  5, t] <- 0
      omega[31,  6, t] <- 0
      omega[31,  7, t] <- 0
      omega[31,  8, t] <- 0
      omega[31,  9, t] <- 0
      omega[31, 10, t] <- 0
      omega[31, 11, t] <- 0
      omega[31, 12, t] <- 0
      omega[31, 13, t] <- 0
      omega[31, 14, t] <- 0
      omega[31, 15, t] <- 0
      omega[31, 16, t] <- 0
      omega[31, 17, t] <- 0
      omega[31, 18, t] <- 0
      omega[31, 19, t] <- 0
      omega[31, 20, t] <- 0
      omega[31, 21, t] <- 0
      omega[31, 22, t] <- 0
      omega[31, 23, t] <- 0
      omega[31, 24, t] <- 0
      omega[31, 25, t] <- 0
      omega[31, 26, t] <- 0
      omega[31, 27, t] <- 0
      omega[31, 28, t] <- 0
      omega[31, 29, t] <- 0
      omega[31, 30, t] <- 0
      omega[31, 31, t] <- 0
      omega[31, 32, t] <- 1    # RIP
  
      # From state 32 (dead) — absorbing
      omega[32,  1, t] <- 0
      omega[32,  2, t] <- 0
      omega[32,  3, t] <- 0
      omega[32,  4, t] <- 0
      omega[32,  5, t] <- 0
      omega[32,  6, t] <- 0
      omega[32,  7, t] <- 0
      omega[32,  8, t] <- 0
      omega[32,  9, t] <- 0
      omega[32, 10, t] <- 0
      omega[32, 11, t] <- 0
      omega[32, 12, t] <- 0
      omega[32, 13, t] <- 0
      omega[32, 14, t] <- 0
      omega[32, 15, t] <- 0
      omega[32, 16, t] <- 0
      omega[32, 17, t] <- 0
      omega[32, 18, t] <- 0
      omega[32, 19, t] <- 0
      omega[32, 20, t] <- 0
      omega[32, 21, t] <- 0
      omega[32, 22, t] <- 0
      omega[32, 23, t] <- 0
      omega[32, 24, t] <- 0
      omega[32, 25, t] <- 0
      omega[32, 26, t] <- 0
      omega[32, 27, t] <- 0
      omega[32, 28, t] <- 0
      omega[32, 29, t] <- 0
      omega[32, 30, t] <- 0
      omega[32, 31, t] <- 0
      omega[32, 32, t] <- 1
",
#### RHO ---------------------------------------------------------------
"
      #------------------------------------------------------------
      # rho[state, observation, t]
      # Observations: 1 = age-2 in ID, 2 = age-2 in BC, ... 32 = not captured
      #------------------------------------------------------------

      # State 1: not yet entered
      rho[1,  1, t] <- 0
      rho[1,  2, t] <- 0
      rho[1,  3, t] <- 0
      rho[1,  4, t] <- 0
      rho[1,  5, t] <- 0
      rho[1,  6, t] <- 0
      rho[1,  7, t] <- 0
      rho[1,  8, t] <- 0
      rho[1,  9, t] <- 0
      rho[1, 10, t] <- 0
      rho[1, 11, t] <- 0
      rho[1, 12, t] <- 0
      rho[1, 13, t] <- 0
      rho[1, 14, t] <- 0
      rho[1, 15, t] <- 0
      rho[1, 16, t] <- 0
      rho[1, 17, t] <- 0
      rho[1, 18, t] <- 0
      rho[1, 19, t] <- 0
      rho[1, 20, t] <- 0
      rho[1, 21, t] <- 0
      rho[1, 22, t] <- 0
      rho[1, 23, t] <- 0
      rho[1, 24, t] <- 0
      rho[1, 25, t] <- 0
      rho[1, 26, t] <- 0
      rho[1, 27, t] <- 0
      rho[1, 28, t] <- 0
      rho[1, 29, t] <- 0
      rho[1, 30, t] <- 0
      rho[1, 31, t] <- 0
      rho[1, 32, t] <- 1
  
      # State 2: age 2, ID
      rho[2,  1, t] <- 0
      rho[2,  2, t] <- p[1, ", p_index, "]
      rho[2,  3, t] <- 0
      rho[2,  4, t] <- 0
      rho[2,  5, t] <- 0
      rho[2,  6, t] <- 0
      rho[2,  7, t] <- 0
      rho[2,  8, t] <- 0
      rho[2,  9, t] <- 0
      rho[2, 10, t] <- 0
      rho[2, 11, t] <- 0
      rho[2, 12, t] <- 0
      rho[2, 13, t] <- 0
      rho[2, 14, t] <- 0
      rho[2, 15, t] <- 0
      rho[2, 16, t] <- 0
      rho[2, 17, t] <- 0
      rho[2, 18, t] <- 0
      rho[2, 19, t] <- 0
      rho[2, 20, t] <- 0
      rho[2, 21, t] <- 0
      rho[2, 22, t] <- 0
      rho[2, 23, t] <- 0
      rho[2, 24, t] <- 0
      rho[2, 25, t] <- 0
      rho[2, 26, t] <- 0
      rho[2, 27, t] <- 0
      rho[2, 28, t] <- 0
      rho[2, 29, t] <- 0
      rho[2, 30, t] <- 0
      rho[2, 31, t] <- 0
      rho[2, 32, t] <- 1 - p[1, ", p_index, "]
  
      # State 3: age 2, BC
      rho[3,  1, t] <- 0
      rho[3,  2, t] <- 0
      rho[3,  3, t] <- p[2, ", p_index, "]
      rho[3,  4, t] <- 0
      rho[3,  5, t] <- 0
      rho[3,  6, t] <- 0
      rho[3,  7, t] <- 0
      rho[3,  8, t] <- 0
      rho[3,  9, t] <- 0
      rho[3, 10, t] <- 0
      rho[3, 11, t] <- 0
      rho[3, 12, t] <- 0
      rho[3, 13, t] <- 0
      rho[3, 14, t] <- 0
      rho[3, 15, t] <- 0
      rho[3, 16, t] <- 0
      rho[3, 17, t] <- 0
      rho[3, 18, t] <- 0
      rho[3, 19, t] <- 0
      rho[3, 20, t] <- 0
      rho[3, 21, t] <- 0
      rho[3, 22, t] <- 0
      rho[3, 23, t] <- 0
      rho[3, 24, t] <- 0
      rho[3, 25, t] <- 0
      rho[3, 26, t] <- 0
      rho[3, 27, t] <- 0
      rho[3, 28, t] <- 0
      rho[3, 29, t] <- 0
      rho[3, 30, t] <- 0
      rho[3, 31, t] <- 0
      rho[3, 32, t] <- 1 - p[2, ", p_index, "]
  
      # State 4: age 3, ID
      rho[4,  1, t] <- 0
      rho[4,  2, t] <- 0
      rho[4,  3, t] <- 0
      rho[4,  4, t] <- p[3, ", p_index, "]
      rho[4,  5, t] <- 0
      rho[4,  6, t] <- 0
      rho[4,  7, t] <- 0
      rho[4,  8, t] <- 0
      rho[4,  9, t] <- 0
      rho[4, 10, t] <- 0
      rho[4, 11, t] <- 0
      rho[4, 12, t] <- 0
      rho[4, 13, t] <- 0
      rho[4, 14, t] <- 0
      rho[4, 15, t] <- 0
      rho[4, 16, t] <- 0
      rho[4, 17, t] <- 0
      rho[4, 18, t] <- 0
      rho[4, 19, t] <- 0
      rho[4, 20, t] <- 0
      rho[4, 21, t] <- 0
      rho[4, 22, t] <- 0
      rho[4, 23, t] <- 0
      rho[4, 24, t] <- 0
      rho[4, 25, t] <- 0
      rho[4, 26, t] <- 0
      rho[4, 27, t] <- 0
      rho[4, 28, t] <- 0
      rho[4, 29, t] <- 0
      rho[4, 30, t] <- 0
      rho[4, 31, t] <- 0
      rho[4, 32, t] <- 1 - p[3, ", p_index, "]
  
      # State 5: age 3, BC
      rho[5,  1, t] <- 0
      rho[5,  2, t] <- 0
      rho[5,  3, t] <- 0
      rho[5,  4, t] <- 0
      rho[5,  5, t] <- p[4, ", p_index, "]
      rho[5,  6, t] <- 0
      rho[5,  7, t] <- 0
      rho[5,  8, t] <- 0
      rho[5,  9, t] <- 0
      rho[5, 10, t] <- 0
      rho[5, 11, t] <- 0
      rho[5, 12, t] <- 0
      rho[5, 13, t] <- 0
      rho[5, 14, t] <- 0
      rho[5, 15, t] <- 0
      rho[5, 16, t] <- 0
      rho[5, 17, t] <- 0
      rho[5, 18, t] <- 0
      rho[5, 19, t] <- 0
      rho[5, 20, t] <- 0
      rho[5, 21, t] <- 0
      rho[5, 22, t] <- 0
      rho[5, 23, t] <- 0
      rho[5, 24, t] <- 0
      rho[5, 25, t] <- 0
      rho[5, 26, t] <- 0
      rho[5, 27, t] <- 0
      rho[5, 28, t] <- 0
      rho[5, 29, t] <- 0
      rho[5, 30, t] <- 0
      rho[5, 31, t] <- 0
      rho[5, 32, t] <- 1 - p[4, ", p_index, "]
  
      # State 6: age 4, ID
      rho[6,  1, t] <- 0
      rho[6,  2, t] <- 0
      rho[6,  3, t] <- 0
      rho[6,  4, t] <- 0
      rho[6,  5, t] <- 0
      rho[6,  6, t] <- p[5, ", p_index, "]
      rho[6,  7, t] <- 0
      rho[6,  8, t] <- 0
      rho[6,  9, t] <- 0
      rho[6, 10, t] <- 0
      rho[6, 11, t] <- 0
      rho[6, 12, t] <- 0
      rho[6, 13, t] <- 0
      rho[6, 14, t] <- 0
      rho[6, 15, t] <- 0
      rho[6, 16, t] <- 0
      rho[6, 17, t] <- 0
      rho[6, 18, t] <- 0
      rho[6, 19, t] <- 0
      rho[6, 20, t] <- 0
      rho[6, 21, t] <- 0
      rho[6, 22, t] <- 0
      rho[6, 23, t] <- 0
      rho[6, 24, t] <- 0
      rho[6, 25, t] <- 0
      rho[6, 26, t] <- 0
      rho[6, 27, t] <- 0
      rho[6, 28, t] <- 0
      rho[6, 29, t] <- 0
      rho[6, 30, t] <- 0
      rho[6, 31, t] <- 0
      rho[6, 32, t] <- 1 - p[5, ", p_index, "]
  
      # State 7: age 4, BC
      rho[7,  1, t] <- 0
      rho[7,  2, t] <- 0
      rho[7,  3, t] <- 0
      rho[7,  4, t] <- 0
      rho[7,  5, t] <- 0
      rho[7,  6, t] <- 0
      rho[7,  7, t] <- p[6, ", p_index, "]
      rho[7,  8, t] <- 0
      rho[7,  9, t] <- 0
      rho[7, 10, t] <- 0
      rho[7, 11, t] <- 0
      rho[7, 12, t] <- 0
      rho[7, 13, t] <- 0
      rho[7, 14, t] <- 0
      rho[7, 15, t] <- 0
      rho[7, 16, t] <- 0
      rho[7, 17, t] <- 0
      rho[7, 18, t] <- 0
      rho[7, 19, t] <- 0
      rho[7, 20, t] <- 0
      rho[7, 21, t] <- 0
      rho[7, 22, t] <- 0
      rho[7, 23, t] <- 0
      rho[7, 24, t] <- 0
      rho[7, 25, t] <- 0
      rho[7, 26, t] <- 0
      rho[7, 27, t] <- 0
      rho[7, 28, t] <- 0
      rho[7, 29, t] <- 0
      rho[7, 30, t] <- 0
      rho[7, 31, t] <- 0
      rho[7, 32, t] <- 1 - p[6, ", p_index, "]
  
      # State 8: age 5, ID
      rho[8,  1, t] <- 0
      rho[8,  2, t] <- 0
      rho[8,  3, t] <- 0
      rho[8,  4, t] <- 0
      rho[8,  5, t] <- 0
      rho[8,  6, t] <- 0
      rho[8,  7, t] <- 0
      rho[8,  8, t] <- p[7, ", p_index, "]
      rho[8,  9, t] <- 0
      rho[8, 10, t] <- 0
      rho[8, 11, t] <- 0
      rho[8, 12, t] <- 0
      rho[8, 13, t] <- 0
      rho[8, 14, t] <- 0
      rho[8, 15, t] <- 0
      rho[8, 16, t] <- 0
      rho[8, 17, t] <- 0
      rho[8, 18, t] <- 0
      rho[8, 19, t] <- 0
      rho[8, 20, t] <- 0
      rho[8, 21, t] <- 0
      rho[8, 22, t] <- 0
      rho[8, 23, t] <- 0
      rho[8, 24, t] <- 0
      rho[8, 25, t] <- 0
      rho[8, 26, t] <- 0
      rho[8, 27, t] <- 0
      rho[8, 28, t] <- 0
      rho[8, 29, t] <- 0
      rho[8, 30, t] <- 0
      rho[8, 31, t] <- 0
      rho[8, 32, t] <- 1 - p[7, ", p_index, "]
  
      # State 9: age 5, BC
      rho[9,  1, t] <- 0
      rho[9,  2, t] <- 0
      rho[9,  3, t] <- 0
      rho[9,  4, t] <- 0
      rho[9,  5, t] <- 0
      rho[9,  6, t] <- 0
      rho[9,  7, t] <- 0
      rho[9,  8, t] <- 0
      rho[9,  9, t] <- p[8, ", p_index, "]
      rho[9, 10, t] <- 0
      rho[9, 11, t] <- 0
      rho[9, 12, t] <- 0
      rho[9, 13, t] <- 0
      rho[9, 14, t] <- 0
      rho[9, 15, t] <- 0
      rho[9, 16, t] <- 0
      rho[9, 17, t] <- 0
      rho[9, 18, t] <- 0
      rho[9, 19, t] <- 0
      rho[9, 20, t] <- 0
      rho[9, 21, t] <- 0
      rho[9, 22, t] <- 0
      rho[9, 23, t] <- 0
      rho[9, 24, t] <- 0
      rho[9, 25, t] <- 0
      rho[9, 26, t] <- 0
      rho[9, 27, t] <- 0
      rho[9, 28, t] <- 0
      rho[9, 29, t] <- 0
      rho[9, 30, t] <- 0
      rho[9, 31, t] <- 0
      rho[9, 32, t] <- 1 - p[8, ", p_index, "]
  
      # State 10: age 6, ID
      rho[10,  1, t] <- 0
      rho[10,  2, t] <- 0
      rho[10,  3, t] <- 0
      rho[10,  4, t] <- 0
      rho[10,  5, t] <- 0
      rho[10,  6, t] <- 0
      rho[10,  7, t] <- 0
      rho[10,  8, t] <- 0
      rho[10,  9, t] <- 0
      rho[10, 10, t] <- p[9, ", p_index, "]
      rho[10, 11, t] <- 0
      rho[10, 12, t] <- 0
      rho[10, 13, t] <- 0
      rho[10, 14, t] <- 0
      rho[10, 15, t] <- 0
      rho[10, 16, t] <- 0
      rho[10, 17, t] <- 0
      rho[10, 18, t] <- 0
      rho[10, 19, t] <- 0
      rho[10, 20, t] <- 0
      rho[10, 21, t] <- 0
      rho[10, 22, t] <- 0
      rho[10, 23, t] <- 0
      rho[10, 24, t] <- 0
      rho[10, 25, t] <- 0
      rho[10, 26, t] <- 0
      rho[10, 27, t] <- 0
      rho[10, 28, t] <- 0
      rho[10, 29, t] <- 0
      rho[10, 30, t] <- 0
      rho[10, 31, t] <- 0
      rho[10, 32, t] <- 1 - p[9, ", p_index, "]
  
      # State 11: age 6, BC
      rho[11,  1, t] <- 0
      rho[11,  2, t] <- 0
      rho[11,  3, t] <- 0
      rho[11,  4, t] <- 0
      rho[11,  5, t] <- 0
      rho[11,  6, t] <- 0
      rho[11,  7, t] <- 0
      rho[11,  8, t] <- 0
      rho[11,  9, t] <- 0
      rho[11, 10, t] <- 0
      rho[11, 11, t] <- p[10, ", p_index, "]
      rho[11, 12, t] <- 0
      rho[11, 13, t] <- 0
      rho[11, 14, t] <- 0
      rho[11, 15, t] <- 0
      rho[11, 16, t] <- 0
      rho[11, 17, t] <- 0
      rho[11, 18, t] <- 0
      rho[11, 19, t] <- 0
      rho[11, 20, t] <- 0
      rho[11, 21, t] <- 0
      rho[11, 22, t] <- 0
      rho[11, 23, t] <- 0
      rho[11, 24, t] <- 0
      rho[11, 25, t] <- 0
      rho[11, 26, t] <- 0
      rho[11, 27, t] <- 0
      rho[11, 28, t] <- 0
      rho[11, 29, t] <- 0
      rho[11, 30, t] <- 0
      rho[11, 31, t] <- 0
      rho[11, 32, t] <- 1 - p[10, ", p_index, "]
  
      # State 12: age 7, ID
      rho[12,  1, t] <- 0
      rho[12,  2, t] <- 0
      rho[12,  3, t] <- 0
      rho[12,  4, t] <- 0
      rho[12,  5, t] <- 0
      rho[12,  6, t] <- 0
      rho[12,  7, t] <- 0
      rho[12,  8, t] <- 0
      rho[12,  9, t] <- 0
      rho[12, 10, t] <- 0
      rho[12, 11, t] <- 0
      rho[12, 12, t] <- p[11, ", p_index, "]
      rho[12, 13, t] <- 0
      rho[12, 14, t] <- 0
      rho[12, 15, t] <- 0
      rho[12, 16, t] <- 0
      rho[12, 17, t] <- 0
      rho[12, 18, t] <- 0
      rho[12, 19, t] <- 0
      rho[12, 20, t] <- 0
      rho[12, 21, t] <- 0
      rho[12, 22, t] <- 0
      rho[12, 23, t] <- 0
      rho[12, 24, t] <- 0
      rho[12, 25, t] <- 0
      rho[12, 26, t] <- 0
      rho[12, 27, t] <- 0
      rho[12, 28, t] <- 0
      rho[12, 29, t] <- 0
      rho[12, 30, t] <- 0
      rho[12, 31, t] <- 0
      rho[12, 32, t] <- 1 - p[11, ", p_index, "]
  
      # State 13: age 7, BC
      rho[13,  1, t] <- 0
      rho[13,  2, t] <- 0
      rho[13,  3, t] <- 0
      rho[13,  4, t] <- 0
      rho[13,  5, t] <- 0
      rho[13,  6, t] <- 0
      rho[13,  7, t] <- 0
      rho[13,  8, t] <- 0
      rho[13,  9, t] <- 0
      rho[13, 10, t] <- 0
      rho[13, 11, t] <- 0
      rho[13, 12, t] <- 0
      rho[13, 13, t] <- p[12, ", p_index, "]
      rho[13, 14, t] <- 0
      rho[13, 15, t] <- 0
      rho[13, 16, t] <- 0
      rho[13, 17, t] <- 0
      rho[13, 18, t] <- 0
      rho[13, 19, t] <- 0
      rho[13, 20, t] <- 0
      rho[13, 21, t] <- 0
      rho[13, 22, t] <- 0
      rho[13, 23, t] <- 0
      rho[13, 24, t] <- 0
      rho[13, 25, t] <- 0
      rho[13, 26, t] <- 0
      rho[13, 27, t] <- 0
      rho[13, 28, t] <- 0
      rho[13, 29, t] <- 0
      rho[13, 30, t] <- 0
      rho[13, 31, t] <- 0
      rho[13, 32, t] <- 1 - p[12, ", p_index, "]
  
      # State 14: age 8, ID
      rho[14,  1, t] <- 0
      rho[14,  2, t] <- 0
      rho[14,  3, t] <- 0
      rho[14,  4, t] <- 0
      rho[14,  5, t] <- 0
      rho[14,  6, t] <- 0
      rho[14,  7, t] <- 0
      rho[14,  8, t] <- 0
      rho[14,  9, t] <- 0
      rho[14, 10, t] <- 0
      rho[14, 11, t] <- 0
      rho[14, 12, t] <- 0
      rho[14, 13, t] <- 0
      rho[14, 14, t] <- p[13, ", p_index, "]
      rho[14, 15, t] <- 0
      rho[14, 16, t] <- 0
      rho[14, 17, t] <- 0
      rho[14, 18, t] <- 0
      rho[14, 19, t] <- 0
      rho[14, 20, t] <- 0
      rho[14, 21, t] <- 0
      rho[14, 22, t] <- 0
      rho[14, 23, t] <- 0
      rho[14, 24, t] <- 0
      rho[14, 25, t] <- 0
      rho[14, 26, t] <- 0
      rho[14, 27, t] <- 0
      rho[14, 28, t] <- 0
      rho[14, 29, t] <- 0
      rho[14, 30, t] <- 0
      rho[14, 31, t] <- 0
      rho[14, 32, t] <- 1 - p[13, ", p_index, "]
  
      # State 15: age 8, BC
      rho[15,  1, t] <- 0
      rho[15,  2, t] <- 0
      rho[15,  3, t] <- 0
      rho[15,  4, t] <- 0
      rho[15,  5, t] <- 0
      rho[15,  6, t] <- 0
      rho[15,  7, t] <- 0
      rho[15,  8, t] <- 0
      rho[15,  9, t] <- 0
      rho[15, 10, t] <- 0
      rho[15, 11, t] <- 0
      rho[15, 12, t] <- 0
      rho[15, 13, t] <- 0
      rho[15, 14, t] <- 0
      rho[15, 15, t] <- p[14, ", p_index, "]
      rho[15, 16, t] <- 0
      rho[15, 17, t] <- 0
      rho[15, 18, t] <- 0
      rho[15, 19, t] <- 0
      rho[15, 20, t] <- 0
      rho[15, 21, t] <- 0
      rho[15, 22, t] <- 0
      rho[15, 23, t] <- 0
      rho[15, 24, t] <- 0
      rho[15, 25, t] <- 0
      rho[15, 26, t] <- 0
      rho[15, 27, t] <- 0
      rho[15, 28, t] <- 0
      rho[15, 29, t] <- 0
      rho[15, 30, t] <- 0
      rho[15, 31, t] <- 0
      rho[15, 32, t] <- 1 - p[14, ", p_index, "]
  
      # State 16: age 9, ID
      rho[16,  1, t] <- 0
      rho[16,  2, t] <- 0
      rho[16,  3, t] <- 0
      rho[16,  4, t] <- 0
      rho[16,  5, t] <- 0
      rho[16,  6, t] <- 0
      rho[16,  7, t] <- 0
      rho[16,  8, t] <- 0
      rho[16,  9, t] <- 0
      rho[16, 10, t] <- 0
      rho[16, 11, t] <- 0
      rho[16, 12, t] <- 0
      rho[16, 13, t] <- 0
      rho[16, 14, t] <- 0
      rho[16, 15, t] <- 0
      rho[16, 16, t] <- p[15, ", p_index, "]
      rho[16, 17, t] <- 0
      rho[16, 18, t] <- 0
      rho[16, 19, t] <- 0
      rho[16, 20, t] <- 0
      rho[16, 21, t] <- 0
      rho[16, 22, t] <- 0
      rho[16, 23, t] <- 0
      rho[16, 24, t] <- 0
      rho[16, 25, t] <- 0
      rho[16, 26, t] <- 0
      rho[16, 27, t] <- 0
      rho[16, 28, t] <- 0
      rho[16, 29, t] <- 0
      rho[16, 30, t] <- 0
      rho[16, 31, t] <- 0
      rho[16, 32, t] <- 1 - p[15, ", p_index, "]
  
      # State 17: age 9, BC
      rho[17,  1, t] <- 0
      rho[17,  2, t] <- 0
      rho[17,  3, t] <- 0
      rho[17,  4, t] <- 0
      rho[17,  5, t] <- 0
      rho[17,  6, t] <- 0
      rho[17,  7, t] <- 0
      rho[17,  8, t] <- 0
      rho[17,  9, t] <- 0
      rho[17, 10, t] <- 0
      rho[17, 11, t] <- 0
      rho[17, 12, t] <- 0
      rho[17, 13, t] <- 0
      rho[17, 14, t] <- 0
      rho[17, 15, t] <- 0
      rho[17, 16, t] <- 0
      rho[17, 17, t] <- p[16, ", p_index, "]
      rho[17, 18, t] <- 0
      rho[17, 19, t] <- 0
      rho[17, 20, t] <- 0
      rho[17, 21, t] <- 0
      rho[17, 22, t] <- 0
      rho[17, 23, t] <- 0
      rho[17, 24, t] <- 0
      rho[17, 25, t] <- 0
      rho[17, 26, t] <- 0
      rho[17, 27, t] <- 0
      rho[17, 28, t] <- 0
      rho[17, 29, t] <- 0
      rho[17, 30, t] <- 0
      rho[17, 31, t] <- 0
      rho[17, 32, t] <- 1 - p[16, ", p_index, "]
  
      # State 18: age 10, ID
      rho[18,  1, t] <- 0
      rho[18,  2, t] <- 0
      rho[18,  3, t] <- 0
      rho[18,  4, t] <- 0
      rho[18,  5, t] <- 0
      rho[18,  6, t] <- 0
      rho[18,  7, t] <- 0
      rho[18,  8, t] <- 0
      rho[18,  9, t] <- 0
      rho[18, 10, t] <- 0
      rho[18, 11, t] <- 0
      rho[18, 12, t] <- 0
      rho[18, 13, t] <- 0
      rho[18, 14, t] <- 0
      rho[18, 15, t] <- 0
      rho[18, 16, t] <- 0
      rho[18, 17, t] <- 0
      rho[18, 18, t] <- p[17, ", p_index, "]
      rho[18, 19, t] <- 0
      rho[18, 20, t] <- 0
      rho[18, 21, t] <- 0
      rho[18, 22, t] <- 0
      rho[18, 23, t] <- 0
      rho[18, 24, t] <- 0
      rho[18, 25, t] <- 0
      rho[18, 26, t] <- 0
      rho[18, 27, t] <- 0
      rho[18, 28, t] <- 0
      rho[18, 29, t] <- 0
      rho[18, 30, t] <- 0
      rho[18, 31, t] <- 0
      rho[18, 32, t] <- 1 - p[17, ", p_index, "]
  
      # State 19: age 10, BC
      rho[19,  1, t] <- 0
      rho[19,  2, t] <- 0
      rho[19,  3, t] <- 0
      rho[19,  4, t] <- 0
      rho[19,  5, t] <- 0
      rho[19,  6, t] <- 0
      rho[19,  7, t] <- 0
      rho[19,  8, t] <- 0
      rho[19,  9, t] <- 0
      rho[19, 10, t] <- 0
      rho[19, 11, t] <- 0
      rho[19, 12, t] <- 0
      rho[19, 13, t] <- 0
      rho[19, 14, t] <- 0
      rho[19, 15, t] <- 0
      rho[19, 16, t] <- 0
      rho[19, 17, t] <- 0
      rho[19, 18, t] <- 0
      rho[19, 19, t] <- p[18, ", p_index, "]
      rho[19, 20, t] <- 0
      rho[19, 21, t] <- 0
      rho[19, 22, t] <- 0
      rho[19, 23, t] <- 0
      rho[19, 24, t] <- 0
      rho[19, 25, t] <- 0
      rho[19, 26, t] <- 0
      rho[19, 27, t] <- 0
      rho[19, 28, t] <- 0
      rho[19, 29, t] <- 0
      rho[19, 30, t] <- 0
      rho[19, 31, t] <- 0
      rho[19, 32, t] <- 1 - p[18, ", p_index, "]
  
      # State 20: age 11, ID
      rho[20,  1, t] <- 0
      rho[20,  2, t] <- 0
      rho[20,  3, t] <- 0
      rho[20,  4, t] <- 0
      rho[20,  5, t] <- 0
      rho[20,  6, t] <- 0
      rho[20,  7, t] <- 0
      rho[20,  8, t] <- 0
      rho[20,  9, t] <- 0
      rho[20, 10, t] <- 0
      rho[20, 11, t] <- 0
      rho[20, 12, t] <- 0
      rho[20, 13, t] <- 0
      rho[20, 14, t] <- 0
      rho[20, 15, t] <- 0
      rho[20, 16, t] <- 0
      rho[20, 17, t] <- 0
      rho[20, 18, t] <- 0
      rho[20, 19, t] <- 0
      rho[20, 20, t] <- p[19, ", p_index, "]
      rho[20, 21, t] <- 0
      rho[20, 22, t] <- 0
      rho[20, 23, t] <- 0
      rho[20, 24, t] <- 0
      rho[20, 25, t] <- 0
      rho[20, 26, t] <- 0
      rho[20, 27, t] <- 0
      rho[20, 28, t] <- 0
      rho[20, 29, t] <- 0
      rho[20, 30, t] <- 0
      rho[20, 31, t] <- 0
      rho[20, 32, t] <- 1 - p[19, ", p_index, "]
  
      # State 21: age 11, BC
      rho[21,  1, t] <- 0
      rho[21,  2, t] <- 0
      rho[21,  3, t] <- 0
      rho[21,  4, t] <- 0
      rho[21,  5, t] <- 0
      rho[21,  6, t] <- 0
      rho[21,  7, t] <- 0
      rho[21,  8, t] <- 0
      rho[21,  9, t] <- 0
      rho[21, 10, t] <- 0
      rho[21, 11, t] <- 0
      rho[21, 12, t] <- 0
      rho[21, 13, t] <- 0
      rho[21, 14, t] <- 0
      rho[21, 15, t] <- 0
      rho[21, 16, t] <- 0
      rho[21, 17, t] <- 0
      rho[21, 18, t] <- 0
      rho[21, 19, t] <- 0
      rho[21, 20, t] <- 0
      rho[21, 21, t] <- p[20, ", p_index, "]
      rho[21, 22, t] <- 0
      rho[21, 23, t] <- 0
      rho[21, 24, t] <- 0
      rho[21, 25, t] <- 0
      rho[21, 26, t] <- 0
      rho[21, 27, t] <- 0
      rho[21, 28, t] <- 0
      rho[21, 29, t] <- 0
      rho[21, 30, t] <- 0
      rho[21, 31, t] <- 0
      rho[21, 32, t] <- 1 - p[20, ", p_index, "]
  
      # State 22: age 12, ID
      rho[22,  1, t] <- 0
      rho[22,  2, t] <- 0
      rho[22,  3, t] <- 0
      rho[22,  4, t] <- 0
      rho[22,  5, t] <- 0
      rho[22,  6, t] <- 0
      rho[22,  7, t] <- 0
      rho[22,  8, t] <- 0
      rho[22,  9, t] <- 0
      rho[22, 10, t] <- 0
      rho[22, 11, t] <- 0
      rho[22, 12, t] <- 0
      rho[22, 13, t] <- 0
      rho[22, 14, t] <- 0
      rho[22, 15, t] <- 0
      rho[22, 16, t] <- 0
      rho[22, 17, t] <- 0
      rho[22, 18, t] <- 0
      rho[22, 19, t] <- 0
      rho[22, 20, t] <- 0
      rho[22, 21, t] <- 0
      rho[22, 22, t] <- p[21, ", p_index, "]
      rho[22, 23, t] <- 0
      rho[22, 24, t] <- 0
      rho[22, 25, t] <- 0
      rho[22, 26, t] <- 0
      rho[22, 27, t] <- 0
      rho[22, 28, t] <- 0
      rho[22, 29, t] <- 0
      rho[22, 30, t] <- 0
      rho[22, 31, t] <- 0
      rho[22, 32, t] <- 1 - p[21, ", p_index, "]
  
      # State 23: age 12, BC
      rho[23,  1, t] <- 0
      rho[23,  2, t] <- 0
      rho[23,  3, t] <- 0
      rho[23,  4, t] <- 0
      rho[23,  5, t] <- 0
      rho[23,  6, t] <- 0
      rho[23,  7, t] <- 0
      rho[23,  8, t] <- 0
      rho[23,  9, t] <- 0
      rho[23, 10, t] <- 0
      rho[23, 11, t] <- 0
      rho[23, 12, t] <- 0
      rho[23, 13, t] <- 0
      rho[23, 14, t] <- 0
      rho[23, 15, t] <- 0
      rho[23, 16, t] <- 0
      rho[23, 17, t] <- 0
      rho[23, 18, t] <- 0
      rho[23, 19, t] <- 0
      rho[23, 20, t] <- 0
      rho[23, 21, t] <- 0
      rho[23, 22, t] <- 0
      rho[23, 23, t] <- p[22, ", p_index, "]
      rho[23, 24, t] <- 0
      rho[23, 25, t] <- 0
      rho[23, 26, t] <- 0
      rho[23, 27, t] <- 0
      rho[23, 28, t] <- 0
      rho[23, 29, t] <- 0
      rho[23, 30, t] <- 0
      rho[23, 31, t] <- 0
      rho[23, 32, t] <- 1 - p[22, ", p_index, "]
  
      # State 24: age 13, ID
      rho[24,  1, t] <- 0
      rho[24,  2, t] <- 0
      rho[24,  3, t] <- 0
      rho[24,  4, t] <- 0
      rho[24,  5, t] <- 0
      rho[24,  6, t] <- 0
      rho[24,  7, t] <- 0
      rho[24,  8, t] <- 0
      rho[24,  9, t] <- 0
      rho[24, 10, t] <- 0
      rho[24, 11, t] <- 0
      rho[24, 12, t] <- 0
      rho[24, 13, t] <- 0
      rho[24, 14, t] <- 0
      rho[24, 15, t] <- 0
      rho[24, 16, t] <- 0
      rho[24, 17, t] <- 0
      rho[24, 18, t] <- 0
      rho[24, 19, t] <- 0
      rho[24, 20, t] <- 0
      rho[24, 21, t] <- 0
      rho[24, 22, t] <- 0
      rho[24, 23, t] <- 0
      rho[24, 24, t] <- p[23, ", p_index, "]
      rho[24, 25, t] <- 0
      rho[24, 26, t] <- 0
      rho[24, 27, t] <- 0
      rho[24, 28, t] <- 0
      rho[24, 29, t] <- 0
      rho[24, 30, t] <- 0
      rho[24, 31, t] <- 0
      rho[24, 32, t] <- 1 - p[23, ", p_index, "]
  
      # State 25: age 13, BC
      rho[25,  1, t] <- 0
      rho[25,  2, t] <- 0
      rho[25,  3, t] <- 0
      rho[25,  4, t] <- 0
      rho[25,  5, t] <- 0
      rho[25,  6, t] <- 0
      rho[25,  7, t] <- 0
      rho[25,  8, t] <- 0
      rho[25,  9, t] <- 0
      rho[25, 10, t] <- 0
      rho[25, 11, t] <- 0
      rho[25, 12, t] <- 0
      rho[25, 13, t] <- 0
      rho[25, 14, t] <- 0
      rho[25, 15, t] <- 0
      rho[25, 16, t] <- 0
      rho[25, 17, t] <- 0
      rho[25, 18, t] <- 0
      rho[25, 19, t] <- 0
      rho[25, 20, t] <- 0
      rho[25, 21, t] <- 0
      rho[25, 22, t] <- 0
      rho[25, 23, t] <- 0
      rho[25, 24, t] <- 0
      rho[25, 25, t] <- p[24, ", p_index, "]
      rho[25, 26, t] <- 0
      rho[25, 27, t] <- 0
      rho[25, 28, t] <- 0
      rho[25, 29, t] <- 0
      rho[25, 30, t] <- 0
      rho[25, 31, t] <- 0
      rho[25, 32, t] <- 1 - p[24, ", p_index, "]
  
      # State 26: age 14, ID
      rho[26,  1, t] <- 0
      rho[26,  2, t] <- 0
      rho[26,  3, t] <- 0
      rho[26,  4, t] <- 0
      rho[26,  5, t] <- 0
      rho[26,  6, t] <- 0
      rho[26,  7, t] <- 0
      rho[26,  8, t] <- 0
      rho[26,  9, t] <- 0
      rho[26, 10, t] <- 0
      rho[26, 11, t] <- 0
      rho[26, 12, t] <- 0
      rho[26, 13, t] <- 0
      rho[26, 14, t] <- 0
      rho[26, 15, t] <- 0
      rho[26, 16, t] <- 0
      rho[26, 17, t] <- 0
      rho[26, 18, t] <- 0
      rho[26, 19, t] <- 0
      rho[26, 20, t] <- 0
      rho[26, 21, t] <- 0
      rho[26, 22, t] <- 0
      rho[26, 23, t] <- 0
      rho[26, 24, t] <- 0
      rho[26, 25, t] <- 0
      rho[26, 26, t] <- p[25, ", p_index, "]
      rho[26, 27, t] <- 0
      rho[26, 28, t] <- 0
      rho[26, 29, t] <- 0
      rho[26, 30, t] <- 0
      rho[26, 31, t] <- 0
      rho[26, 32, t] <- 1 - p[25, ", p_index, "]
  
      # State 27: age 14, BC
      rho[27,  1, t] <- 0
      rho[27,  2, t] <- 0
      rho[27,  3, t] <- 0
      rho[27,  4, t] <- 0
      rho[27,  5, t] <- 0
      rho[27,  6, t] <- 0
      rho[27,  7, t] <- 0
      rho[27,  8, t] <- 0
      rho[27,  9, t] <- 0
      rho[27, 10, t] <- 0
      rho[27, 11, t] <- 0
      rho[27, 12, t] <- 0
      rho[27, 13, t] <- 0
      rho[27, 14, t] <- 0
      rho[27, 15, t] <- 0
      rho[27, 16, t] <- 0
      rho[27, 17, t] <- 0
      rho[27, 18, t] <- 0
      rho[27, 19, t] <- 0
      rho[27, 20, t] <- 0
      rho[27, 21, t] <- 0
      rho[27, 22, t] <- 0
      rho[27, 23, t] <- 0
      rho[27, 24, t] <- 0
      rho[27, 25, t] <- 0
      rho[27, 26, t] <- 0
      rho[27, 27, t] <- p[26, ", p_index, "]
      rho[27, 28, t] <- 0
      rho[27, 29, t] <- 0
      rho[27, 30, t] <- 0
      rho[27, 31, t] <- 0
      rho[27, 32, t] <- 1 - p[26, ", p_index, "]
  
      # State 28: age 15, ID
      rho[28,  1, t] <- 0
      rho[28,  2, t] <- 0
      rho[28,  3, t] <- 0
      rho[28,  4, t] <- 0
      rho[28,  5, t] <- 0
      rho[28,  6, t] <- 0
      rho[28,  7, t] <- 0
      rho[28,  8, t] <- 0
      rho[28,  9, t] <- 0
      rho[28, 10, t] <- 0
      rho[28, 11, t] <- 0
      rho[28, 12, t] <- 0
      rho[28, 13, t] <- 0
      rho[28, 14, t] <- 0
      rho[28, 15, t] <- 0
      rho[28, 16, t] <- 0
      rho[28, 17, t] <- 0
      rho[28, 18, t] <- 0
      rho[28, 19, t] <- 0
      rho[28, 20, t] <- 0
      rho[28, 21, t] <- 0
      rho[28, 22, t] <- 0
      rho[28, 23, t] <- 0
      rho[28, 24, t] <- 0
      rho[28, 25, t] <- 0
      rho[28, 26, t] <- 0
      rho[28, 27, t] <- 0
      rho[28, 28, t] <- p[27, ", p_index, "]
      rho[28, 29, t] <- 0
      rho[28, 30, t] <- 0
      rho[28, 31, t] <- 0
      rho[28, 32, t] <- 1 - p[27, ", p_index, "]
  
      # State 29: age 15, BC
      rho[29,  1, t] <- 0
      rho[29,  2, t] <- 0
      rho[29,  3, t] <- 0
      rho[29,  4, t] <- 0
      rho[29,  5, t] <- 0
      rho[29,  6, t] <- 0
      rho[29,  7, t] <- 0
      rho[29,  8, t] <- 0
      rho[29,  9, t] <- 0
      rho[29, 10, t] <- 0
      rho[29, 11, t] <- 0
      rho[29, 12, t] <- 0
      rho[29, 13, t] <- 0
      rho[29, 14, t] <- 0
      rho[29, 15, t] <- 0
      rho[29, 16, t] <- 0
      rho[29, 17, t] <- 0
      rho[29, 18, t] <- 0
      rho[29, 19, t] <- 0
      rho[29, 20, t] <- 0
      rho[29, 21, t] <- 0
      rho[29, 22, t] <- 0
      rho[29, 23, t] <- 0
      rho[29, 24, t] <- 0
      rho[29, 25, t] <- 0
      rho[29, 26, t] <- 0
      rho[29, 27, t] <- 0
      rho[29, 28, t] <- 0
      rho[29, 29, t] <- p[28, ", p_index, "]
      rho[29, 30, t] <- 0
      rho[29, 31, t] <- 0
      rho[29, 32, t] <- 1 - p[28, ", p_index, "]
  
      # State 30: age 16, ID
      rho[30,  1, t] <- 0
      rho[30,  2, t] <- 0
      rho[30,  3, t] <- 0
      rho[30,  4, t] <- 0
      rho[30,  5, t] <- 0
      rho[30,  6, t] <- 0
      rho[30,  7, t] <- 0
      rho[30,  8, t] <- 0
      rho[30,  9, t] <- 0
      rho[30, 10, t] <- 0
      rho[30, 11, t] <- 0
      rho[30, 12, t] <- 0
      rho[30, 13, t] <- 0
      rho[30, 14, t] <- 0
      rho[30, 15, t] <- 0
      rho[30, 16, t] <- 0
      rho[30, 17, t] <- 0
      rho[30, 18, t] <- 0
      rho[30, 19, t] <- 0
      rho[30, 20, t] <- 0
      rho[30, 21, t] <- 0
      rho[30, 22, t] <- 0
      rho[30, 23, t] <- 0
      rho[30, 24, t] <- 0
      rho[30, 25, t] <- 0
      rho[30, 26, t] <- 0
      rho[30, 27, t] <- 0
      rho[30, 28, t] <- 0
      rho[30, 29, t] <- 0
      rho[30, 30, t] <- p[29, ", p_index, "]
      rho[30, 31, t] <- 0
      rho[30, 32, t] <- 1 - p[29, ", p_index, "]
  
      # State 31: age 16, BC
      rho[31,  1, t] <- 0
      rho[31,  2, t] <- 0
      rho[31,  3, t] <- 0
      rho[31,  4, t] <- 0
      rho[31,  5, t] <- 0
      rho[31,  6, t] <- 0
      rho[31,  7, t] <- 0
      rho[31,  8, t] <- 0
      rho[31,  9, t] <- 0
      rho[31, 10, t] <- 0
      rho[31, 11, t] <- 0
      rho[31, 12, t] <- 0
      rho[31, 13, t] <- 0
      rho[31, 14, t] <- 0
      rho[31, 15, t] <- 0
      rho[31, 16, t] <- 0
      rho[31, 17, t] <- 0
      rho[31, 18, t] <- 0
      rho[31, 19, t] <- 0
      rho[31, 20, t] <- 0
      rho[31, 21, t] <- 0
      rho[31, 22, t] <- 0
      rho[31, 23, t] <- 0
      rho[31, 24, t] <- 0
      rho[31, 25, t] <- 0
      rho[31, 26, t] <- 0
      rho[31, 27, t] <- 0
      rho[31, 28, t] <- 0
      rho[31, 29, t] <- 0
      rho[31, 30, t] <- 0
      rho[31, 31, t] <- p[30, ", p_index, "]
      rho[31, 32, t] <- 1 - p[30, ", p_index, "]
  
      # State 32: dead
      rho[32,  1, t] <- 0
      rho[32,  2, t] <- 0
      rho[32,  3, t] <- 0
      rho[32,  4, t] <- 0
      rho[32,  5, t] <- 0
      rho[32,  6, t] <- 0
      rho[32,  7, t] <- 0
      rho[32,  8, t] <- 0
      rho[32,  9, t] <- 0
      rho[32, 10, t] <- 0
      rho[32, 11, t] <- 0
      rho[32, 12, t] <- 0
      rho[32, 13, t] <- 0
      rho[32, 14, t] <- 0
      rho[32, 15, t] <- 0
      rho[32, 16, t] <- 0
      rho[32, 17, t] <- 0
      rho[32, 18, t] <- 0
      rho[32, 19, t] <- 0
      rho[32, 20, t] <- 0
      rho[32, 21, t] <- 0
      rho[32, 22, t] <- 0
      rho[32, 23, t] <- 0
      rho[32, 24, t] <- 0
      rho[32, 25, t] <- 0
      rho[32, 26, t] <- 0
      rho[32, 27, t] <- 0
      rho[32, 28, t] <- 0
      rho[32, 29, t] <- 0
      rho[32, 30, t] <- 0
      rho[32, 31, t] <- 0
      rho[32, 32, t] <- 1
    } #t
    ", 
#### ZETA ======================================================================

"
  for (i in 1:MS) {
    zeta[i, 1,  1] <- 1
    zeta[i, 1,  2] <- 0
    zeta[i, 1,  3] <- 0
    zeta[i, 1,  4] <- 0
    zeta[i, 1,  5] <- 0
    zeta[i, 1,  6] <- 0
    zeta[i, 1,  7] <- 0
    zeta[i, 1,  8] <- 0
    zeta[i, 1,  9] <- 0
    zeta[i, 1, 10] <- 0
    zeta[i, 1, 11] <- 0
    zeta[i, 1, 12] <- 0
    zeta[i, 1, 13] <- 0
    zeta[i, 1, 14] <- 0
    zeta[i, 1, 15] <- 0
    zeta[i, 1, 16] <- 0
    zeta[i, 1, 17] <- 0
    zeta[i, 1, 18] <- 0
    zeta[i, 1, 19] <- 0
    zeta[i, 1, 20] <- 0
    zeta[i, 1, 21] <- 0
    zeta[i, 1, 22] <- 0
    zeta[i, 1, 23] <- 0
    zeta[i, 1, 24] <- 0
    zeta[i, 1, 25] <- 0
    zeta[i, 1, 26] <- 0
    zeta[i, 1, 27] <- 0
    zeta[i, 1, 28] <- 0
    zeta[i, 1, 29] <- 0
    zeta[i, 1, 30] <- 0
    zeta[i, 1, 31] <- 0
    zeta[i, 1, 32] <- 0

    for (t in 2:n.occasions) {
      zeta[i, t,  1] <- inprod(zeta[i,(t-1),1:32], omega[1:32,  1,(t-1)] * rho[ 1,ys[i,t],(t-1)])
      zeta[i, t,  2] <- inprod(zeta[i,(t-1),1:32], omega[1:32,  2,(t-1)] * rho[ 2,ys[i,t],(t-1)])
      zeta[i, t,  3] <- inprod(zeta[i,(t-1),1:32], omega[1:32,  3,(t-1)] * rho[ 3,ys[i,t],(t-1)])
      zeta[i, t,  4] <- inprod(zeta[i,(t-1),1:32], omega[1:32,  4,(t-1)] * rho[ 4,ys[i,t],(t-1)])
      zeta[i, t,  5] <- inprod(zeta[i,(t-1),1:32], omega[1:32,  5,(t-1)] * rho[ 5,ys[i,t],(t-1)])
      zeta[i, t,  6] <- inprod(zeta[i,(t-1),1:32], omega[1:32,  6,(t-1)] * rho[ 6,ys[i,t],(t-1)])
      zeta[i, t,  7] <- inprod(zeta[i,(t-1),1:32], omega[1:32,  7,(t-1)] * rho[ 7,ys[i,t],(t-1)])
      zeta[i, t,  8] <- inprod(zeta[i,(t-1),1:32], omega[1:32,  8,(t-1)] * rho[ 8,ys[i,t],(t-1)])
      zeta[i, t,  9] <- inprod(zeta[i,(t-1),1:32], omega[1:32,  9,(t-1)] * rho[ 9,ys[i,t],(t-1)])
      zeta[i, t, 10] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 10,(t-1)] * rho[10,ys[i,t],(t-1)])
      zeta[i, t, 11] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 11,(t-1)] * rho[11,ys[i,t],(t-1)])
      zeta[i, t, 12] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 12,(t-1)] * rho[12,ys[i,t],(t-1)])
      zeta[i, t, 13] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 13,(t-1)] * rho[13,ys[i,t],(t-1)])
      zeta[i, t, 14] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 14,(t-1)] * rho[14,ys[i,t],(t-1)])
      zeta[i, t, 15] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 15,(t-1)] * rho[15,ys[i,t],(t-1)])
      zeta[i, t, 16] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 16,(t-1)] * rho[16,ys[i,t],(t-1)])
      zeta[i, t, 17] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 17,(t-1)] * rho[17,ys[i,t],(t-1)])
      zeta[i, t, 18] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 18,(t-1)] * rho[18,ys[i,t],(t-1)])
      zeta[i, t, 19] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 19,(t-1)] * rho[19,ys[i,t],(t-1)])
      zeta[i, t, 20] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 20,(t-1)] * rho[20,ys[i,t],(t-1)])
      zeta[i, t, 21] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 21,(t-1)] * rho[21,ys[i,t],(t-1)])
      zeta[i, t, 22] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 22,(t-1)] * rho[22,ys[i,t],(t-1)])
      zeta[i, t, 23] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 23,(t-1)] * rho[23,ys[i,t],(t-1)])
      zeta[i, t, 24] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 24,(t-1)] * rho[24,ys[i,t],(t-1)])
      zeta[i, t, 25] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 25,(t-1)] * rho[25,ys[i,t],(t-1)])
      zeta[i, t, 26] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 26,(t-1)] * rho[26,ys[i,t],(t-1)])
      zeta[i, t, 27] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 27,(t-1)] * rho[27,ys[i,t],(t-1)])
      zeta[i, t, 28] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 28,(t-1)] * rho[28,ys[i,t],(t-1)])
      zeta[i, t, 29] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 29,(t-1)] * rho[29,ys[i,t],(t-1)])
      zeta[i, t, 30] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 30,(t-1)] * rho[30,ys[i,t],(t-1)])
      zeta[i, t, 31] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 31,(t-1)] * rho[31,ys[i,t],(t-1)])
      zeta[i, t, 32] <- inprod(zeta[i,(t-1),1:32], omega[1:32, 32,(t-1)] * rho[32,ys[i,t],(t-1)])
    } # t

    fr[i] ~ dbin(lik[i], FR[i])
    
    lik[i]    <- sum(zeta[i, n.occasions, 1:n.states])
    loglik[i] <- log(lik[i])    # for model selection
    
  } # i
", 
#### Derived Parameters ========================================================
"
  # Derived parameters
  
  # probability of not entering before time t
  for (t in 1:(n.occasions-1)){
    qgamma[t] <- prod(gamma[1, 1:(t-1)]) 
  } # t
  
  # c is unconditional prob of entering state s at time t
  for (s in 1:31){
    for (t in 1:(n.occasions-1)){
      c[s, t] <- gamma[s + 1, t] * qgamma[t]
    }
  }

  # unconditional entry
  for (s in 1:31) {
    for (t in 1:(n.occasions-1)){
      b[s, t] <- c[s, t] / kappa      # entry probability
      B[s, t] <- c[s, t] * M         # number of entries
    } # t
  } # s
  
  ", Nsuper, "
  
  # kappa <- sum(c[1:(n.occasions-1)])  # deprecated inclusion rate
  
  # N[1, 1] <- B[1, 1]
  # N[2, 1] <- B[2, 1]

  # ## Tabulate by age AND location
  # for (t in 2:(n.occasions - 1)) {
  #   N[1, t] <- B[1, t] + phi[1] * (N[1, t-1] * (1 - psi[1]) + N[2, t-1] * psi[2])
  #   N[2, t] <- B[2, t] + phi[2] * (N[2, t-1] * (1 - psi[2]) + N[1, t-1] * psi[1])
  # }
  
  # total abundance
  # for (t in 1:(n.occasions-1)) {
  #   N_total[t] <- sum(N[2:31, t])
  # }

  
  # population growth rate
  # for (t in 1:(n.occasions-2)){
  #   lambda[t] <- sum(N_total[1:2, t+1]) / sum(N_total[1:2, t]) 
  # } # t
  
  #### Experimental Zone #####
  # reorganize as c[location, age, t]
  for (loc in 1:n.locations) {
    for (a in 1:n.ages) {  
      for (t in 1:(n.occasions-1)) {
        c[loc, a, t] <- gamma[((a-1) * 2 + loc + 1), t] * qgamma[t]
      }
    }
  }

  kappa <- sum(c[1:n.locations, 1:n.ages, 1:(n.occasions-1)])

  for (loc in 1:n.locations) {
    for (a in 1:n.ages) {
      for (t in 1:(n.occasions-1)) {
        b[loc, a, t] <- c[loc, a, t] / kappa
        B[loc, a, t] <- c[loc, a, t] * M
      }
    }
  }

  
  # N_t=1
  for (loc in 1:n.locations) {
    for (a in 1:n.ages) {
      N[loc, a, 1] <- B[loc, a, 1]
    }
  }
  
  
  # Abundance recursion
  for (t in 2:(n.occasions-1)) {
    for (loc in 1:n.locations) {
      N[loc, 1, t] <- B[loc, 1, t]   # age-2 recruits only from entry
    }
    
    # still needs phi_index and psi_index adapted
    for (a in 2:n.ages) {
      N[1, a, t] <- B[1, a, t] + (N[1, a-1, t-1] * (1 - psi[1]) + N[2, a-1, t-1] * psi[2]) * phi[a-1]
      N[2, a, t] <- B[2, a, t] + (N[2, a-1, t-1] * (1 - psi[2]) + N[1, a-1, t-1] * psi[1]) * phi[a-1]
    }
  }

  for (t in 1:(n.occasions-1)) {
    for (a in 1:n.ages) {
      N_age[a, t] <- N[1, a, t] + N[2, a, t]
    }
    N_ID[t]    <- sum(N[1, 1:n.ages, t])
    N_BC[t]    <- sum(N[2, 1:n.ages, t])
    N_total[t] <- sum(N[1:2, 1:n.ages, t])
  }

  for (t in 1:(n.occasions-2)) {
    lambda_total[t] <- N_total[t+1] / N_total[t]
    lambda_ID[t] <- N_ID[t+1] / N_ID[t]
    lambda_BC[t] <- N_BC[t+1] / N_BC[t]
  }
  
}"
    )
  
  sink(paste0("models/suite/", header))
  cat(model_file, fill = T)
  sink()
  
}


for (string in model_list) {
  make_file(string)
}


#### Write model files =========================================================

# Function to convert a combination like "AAA" to "phi(A)p(A)gamma(A)"
convert_model <- function(model) {
  paste0("phi(",   substr(model, 1, 1), ")",
         "p(",     substr(model, 2, 2), ")",
         "gamma(", substr(model, 3, 3), ")",
         "psi(",   substr(model, 4, 4), ")")
}

# Create file paths
file_paths <- paste0("models/suite/",
                     sapply(model_list, convert_model),
                     ".jags")

# Write to a text file
writeLines(file_paths, "models/suite/combinations.txt")