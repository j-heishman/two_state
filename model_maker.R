#### model_maker.R =============================================================
# 22 August 2026
# Joshua Heishman (heishman.joshua@gmail.com)
# Create model text files relfecting the two-state formulation of the Burbot
#   Jolly-Seber model.

#### Variables =================================================================

#### PHI
# A. Age-specific, time-constant, no DD (~5 ages = 5 params)
# B. Age-specific, logit-linear DD with common slope from total abundance (5 age-specific intercepts + 1 DD slope = ~6 params; approximates "Density B" from thesis)
# C. Age-specific, logit-linear DD with common slope from location-specific abundance
# D. Location-specific, age-specific survival ()

#### P
# A. location-specific detections (2 locations = 2 params)
# B. age agnostic, location agnostic, logit-linear model with effort (slope + intercept = 2 params)

#### GAMMA # entry now governed by Dirichlet process, so counting params is less straightforward
# A. age-specific, location-specific entry (~10 params)
# B. "recruitment vs immigration" - annual entry rate for ages 2-3, annual entry rate for ages 4+
  
  #### PSI
# A. age-agnostic, location specific rates, ID -> BC/ BC -> ID (2 params)
# B. logit-linear relation between location-specific rates and location-specific abundance (ID -> BC[t] ~ N_ID[t-1])


phi <- c("A", "B", "C", "D", "E")
p <- c("A", "B")
gamma <- c("A", "B", "C")
psi <- c("A", "B", "C")
dd <- c("A", "B", "C")


model_list <- expand.grid(
  phi = phi,
  p = p,
  gamma = gamma,
  psi = psi,
  dd = dd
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
    ")dd(",
    substr(modelID, 5, 5),
    ").jags"
  )
  
 
  #### Parameter Indicies ======================================================
  
  param_indexer <- function(model) {
    # phi ----------------------------------------------------------------------
    if (substr(model, 1, 1) == "A") {
      phi_index <- "phi[phiA[t]]"
      phi_prior <- "
    for (t in 1:n.phiA) {
        phi[t] ~ dbeta(1, 1)
    } # t"
      Nsuper <- "
  N[1] <- B[1]
  
  for (t in 2:(n.occasions-1)) {
    N[t] <- B[t] + phi[1] * N[t-1]
  }
  
  for (t in 1:nyears) {
    N_spring[t] <- N[SYend[t]]
  }
      "
    }
    
    if (substr(model, 1, 1) == "B") {
      phi_index <- "phi[phiB[t]]"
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
  
  for (t in 1:nyears) {
    N_spring[t] <- N[SYend[t]]
  }
")
    }
    
    if (substr(model, 1, 1) == "C") {
      phi_index <- "phi[phiC[t]]"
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
  
  for (t in 1:nyears) {
    N_spring[t] <- N[SYend[t]]
  }
")
    }
    
    if (substr(model, 1, 1) == "D") {
      phi_index <- "phi[phiD[t]]"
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
      
    for (t in 1:nyears) {
      N_spring[t] <- N[SYend[t]]
    }
    ")
    }
    
    if (substr(model, 1, 1) == "E") {
      phi_index <- "phi[phiE[t]]"
      phi_prior <- "
    for (t in 1:nsummers) {
      l.phi[t] ~ dnorm(beta.phi, tau)
      logit(phi[t]) <- l.phi[t]
    }
  
    beta.phi ~ dlogis(0, 1)
    tau  <- pow(sigma, -2)
    sigma ~ dunif(0, 5)
      

    for (t in (nsummers + 1):top.winter) {
      phi[t] ~ dbeta(1, 1)
    }
    "
      
      Nsuper <- paste0("
  
  N[1] <- B[1]
  
  for (t in 2:(n.occasions-1)) {
    N[t] <- B[t] + ", sub("t", "t-1", phi_index)," * N[t-1]
  }
  
  for (t in 1:nyears) {
    N_spring[t] <- N[SYend[t]]
  }
")
    }
    
    # p --------------------------------------------------------------------------
    if (substr(model, 2, 2) == "A") {
      p_index <- "p"
      p_prior <- "
    p ~ dbeta(1, 1)"
    }
    
    if (substr(model, 2, 2) == "B") {
      p_index <- "p[t]"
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
    
    
    # gamma ----------------------------------------------------------------------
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
    
    psi_phi <- phi_index
    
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
      
      psiAB_index <- "psiAB[phiC[t]]"
      psiBA_index <- "psiBA[phiC[t]]"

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
    
    # density ------------------------------------------------------------------
    
	if (substr(model, 5, 5) == "A") {
	  phi.age_prior <- "
	  for (t in 1:nyears) {
	    for (a in 2:(maxA-1)) {
	      phi.age[a, t] ~ dbeta(1, 1)
	    }
	  }
	"
	  phi.age_index <- "phi.age[ages[i, j-1], j]"
	  
	}
    
  if (substr(model, 5, 5) == "B") {
    phi.age_prior <- "
  for (t in 1:nyears) {
    for (a in 2:(maxA-1)) {
      l.phi.age[a, t] ~ dnorm(beta.age[1] + beta.age[2] * z.cohort[a, t], tau.age)
      logit(phi.age[a, t]) <- l.phi.age[a, t]
    }
  }
  
  for (t in 1:2) {
    beta.age[t] ~ dlogis(0, 1)
  }
  
  tau.age <- pow(sigma.age, -2)
  sigma.age ~ dunif(0, 5)
  "
    
    phi.age_index <- "phi.age[ages[i, j-1], j]"
  }
    
  if (substr(model, 5, 5) == "C") {
    phi.age_prior <- "
    for (t in 1:nyears) {
      for (a in 3:(maxA-1)) {
        phi.age[a, t] ~ dbeta(1, 1)
      }
    }
    
    for (t in 1:nyears) {
      l.phi.age[2, t] ~ dnorm(beta.age[1] + beta.age[2] * sum(cohort[3:(maxA-1), t]), tau.age)
      logit(phi.age[2, t]) <- l.phi.age[2, t]
    }
    
    for (t in 1:2) {
      beta.age[t] ~ dlogis(0, 1)
    }
    
    tau.age <- pow(sigma.age, -2)
    sigma.age ~ dunif(0, 5)
    
    "
    
    phi.age_index <- "phi.age[ages[i, j-1], j]"
    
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
        "psiBA_index" = psiBA_index,
        "phi.age_prior" = phi.age_prior,
        "phi.age_index" = phi.age_index,
        "psi_phi" = psi_phi
        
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
  psi_prior   <- params$psi_prior
  psiAB_index   <- params$psiAB_index
  psiBA_index   <- params$psiBA_index
  phi.age_prior <- params$phi.age_prior
  phi.age_index <- params$phi.age_index
  psi_phi       <- params$psi_phi
  
  
  #### MODEL =====================================================================
  
  model_file <-
    paste0(
      "# ",
      header,
      "\n\nmodel{\n\n\t# Priors\n",
      phi_prior,
      "\n",
      p_prior,
      "\n",
      gamma_prior,
      "\n",
      psi_prior,
      "\n",
      "
    ################################################################################
    #### START ABUNDANCE MODEL #####################################################
    ################################################################################
      
      
      for (t in 1:(n.occasions-1)){

      #--------------------------------------------------------
      # states (s)
      # 1 = not yet entered
      # 2 = alive
      # 3 = dead
  
      #--------------------------------------------------------

      # Probabilities of state s(t+1) given s(t)
      omega[1,1,t]   <- 1 - gamma[", gamma_inner.index, "]
      omega[1,2,t]   <- gamma[", gamma_inner.index, "]
      omega[1,3,t]   <- 0
      
      omega[2,1,t]   <- 0
      omega[2,2,t]   <- ", phi_index, "
      omega[2,3,t]   <- 1 - ", phi_index, "
      
      omega[3,1,t]   <- 0
      omega[3,2,t]   <- 0
      omega[3,3,t]   <- 1
      
      #--------------------------------------------------------
      # observations (O)
      # 1 = captured
      # 2 = not captured
      #--------------------------------------------------------
      
      # Probabilities of O(t) given s(t)
      rho[1,1,t]   <- 0
      rho[1,2,t]   <- 1
      
      rho[2,1,t]   <- ", p_index, "
      rho[2,2,t]   <- 1 - ", p_index, "
      
      rho[3,1,t]   <- 0
      rho[3,2,t]   <- 1
  } # t

  # Likelihood
  for (i in 1:MS){
    # Define latent state at first occasion
    zeta[i,1,1]  <- 1
    zeta[i,1,2]  <- 0
    zeta[i,1,3]  <- 0

    for (t in 2:(n.occasions)){
      # State process: draw s(t+1) given s(t)
      zeta[i,t,1]  <- inprod(zeta[i,(t-1),1:3], omega[1:3,1,(t-1)]  * rho[1, ys[i,t],(t-1)])
      zeta[i,t,2]  <- inprod(zeta[i,(t-1),1:3], omega[1:3,2,(t-1)]  * rho[2, ys[i,t],(t-1)])
      zeta[i,t,3]  <- inprod(zeta[i,(t-1),1:3], omega[1:3,3,(t-1)]  * rho[3, ys[i,t],(t-1)])
    } # t

    lik[i] <- sum(zeta[i,(n.occasions),1:3])
    fr[i] ~ dbin(lik[i], FR[i])
  } # i

  # Derived parameters
  for (t in 1:(n.occasions-1)){
    qgamma[t] <- 1 - ", gamma_index, " 
  } # t
  
  c[1] <- gamma[1]
  
  for (t in 2:(n.occasions-1)){
    c[t] <- ", gamma_index, " * prod(qgamma[1:(t-1)])
  } # t

  # Calculate b and B
  for (t in 1:(n.occasions-1)){
    b[t] <- c[t] / kappa      # entry probability
    B[t] <- c[t] * M         # number of entries
  } # t
  
  ", Nsuper, "
  
  kappa <- sum(c[1:(n.occasions-1)])
  
  # Calculate overall population growth rate
  for(t in 1:(nyears-1)){
    lambda[t] <- N_spring[t+1] / N_spring[t]
  } # t
  
  for (a in 2:maxA) {
    mean.cohort[a] <- mean(cohort[a, 1:nyears])
    sd.cohort[a] <- sd(cohort[a, 1:nyears])
  }

  for (t in 1:nyears) {
    for (a in 2:maxA) {
        cohort[a, t] <- props[(a-1), t] * N_spring[t]
        
        z.cohort[a, t] <- equals(sd.cohort[a], 0) * 0 + 
                         (1 - equals(sd.cohort[a], 0)) * 
                         ((cohort[a, t] - mean.cohort[a]) / (sd.cohort[a] + 1E-6))
    }
  }
  
  
  ################################################################################
  #### START SURVIVAL MODEL ######################################################
  ################################################################################
  
  # Priors
  
  ", phi.age_prior, "
  
  # p.age ~ dbeta(1, 1)
  for (t in 1:n.obs) {
    l.p.age[t] ~ dnorm(beta.p.age[1] + beta.p.age[2] * annual_nets[t], tau.p.age)
    logit(p.age[t]) <- l.p.age[t]
  }
  
  for (i in 1:2) {
    beta.p.age[i] ~ dlogis(0, 1)
  }
  
  tau.p.age <- pow(sigma.p.age, -2)
  sigma.p.age ~ dunif(0, 5)
  
  for (i in 1:n.ind) {
    z[i, f[i]] ~ dbern(1)
    
    for (j in (f[i] + 1):n.obs) {
      z[i, j] ~ dbern(", phi.age_index, " * z[i, j - 1])
      mch[i, j] ~ dbern(p.age[j] * z[i, j])
    }
  }
  
  ################################################################################
  #### START MOVEMENT MODEL ######################################################
  ################################################################################


    # Define state-transition and re-encounter probabilities
    for (t in 1:(n.occ.mvmt-1)){
      psi[1,t,1] <- ", psi_phi, " * (1 - ", psiAB_index, ")
      psi[1,t,2] <- ", psi_phi, " * ", psiAB_index, "
      psi[2,t,1] <- ", psi_phi, " * ", psiBA_index, "
      psi[2,t,2] <- ", psi_phi, " * (1 - ", psiBA_index, ")

      po[1,t] <- ", p_index, "
      po[2,t] <- ", p_index, "
    }


    # From here onwards, no changes needed regardless of which model is fitted
    # Calculate probability of non-encounter (dq) and reshape the array for the encounter
    # probabilities
    for (t in 1:(n.occ.mvmt-1)){
      for (s in 1:ns){
        dp[s,t,s] <- po[s,t]
        dq[s,t,s] <- 1-po[s,t]
      } #s
      for (s in 1:(ns-1)){
        for (m in (s+1):ns){
          dp[s,t,m] <- 0
          dq[s,t,m] <- 0
        } #s
      } #m
      for (s in 2:ns){
        for (m in 1:(s-1)){
          dp[s,t,m] <- 0
          dq[s,t,m] <- 0
        } #s
      } #m
    } #t

    # Define the multinomial likelihood
    for (t in 1:((n.occ.mvmt-1)*ns)){
      marr[t,1:(n.occ.mvmt *ns-(ns-1))] ~ dmulti(pi[t,], rel[t])
    }

    for (t in 1:(n.occ.mvmt-2)){
      U[(t-1)*ns+(1:ns),(t-1)*ns+(1:ns)] <- ones
      for (j in (t+1):(n.occ.mvmt-1)){
        U[(t-1)*ns+(1:ns),(j-1)*ns+(1:ns)] <- U[(t-1)*ns+(1:ns),(j-2)*ns+(1:ns)] %*% psi[,t,] %*%
          dq[,t,]
      } #j
    } #t
    U[(n.occ.mvmt-2)*ns+(1:ns), (n.occ.mvmt-2)*ns+(1:ns)] <- ones

    for (t in 1:(n.occ.mvmt-2)){
      # Diagonal
      pi[(t-1)*ns+(1:ns),(t-1)*ns+(1:ns)] <- U[(t-1)*ns+(1:ns),(t-1)*ns+(1:ns)] %*% psi[,t,] %*%
        dp[,t,]
      # Above main diagonal
      for (j in (t+1):(n.occ.mvmt-1)){
        pi[(t-1)*ns+(1:ns),(j-1)*ns+(1:ns)] <- U[(t-1)*ns+(1:ns),(j-1)*ns+(1:ns)] %*% psi[,j,] %*%
          dp[,j,]
      } #j
    } #t
    pi[(n.occ.mvmt-2)*ns+(1:ns),(n.occ.mvmt-2)*ns+(1:ns)] <- psi[,n.occ.mvmt-1,] %*% dp[,n.occ.mvmt-1,]

    # Below main diagonal
    for (t in 2:(n.occ.mvmt-1)){
      for (j in 1:(t-1)){
        pi[(t-1)*ns+(1:ns),(j-1)*ns+(1:ns)] <- zero
      } #j
    } #t

    # Last column: probability of non-recapture
    for (t in 1:((n.occ.mvmt-1)*ns)){
      pi[t,(n.occ.mvmt*ns-(ns-1))] <- 1-sum(pi[t,1:((n.occ.mvmt-1)*ns)])
    } #t
}"
    )
  
  sink(paste0("scripts/integrated_model/models/porsche/models/", header))
  cat(model_file, fill = T)
  sink()
  
}

# make_file("AAAAB")

for (string in model_list) {
  make_file(string)
}


#### Make model names combination file =========================================

# Function to convert a combination like "AAA" to "phi(A)p(A)gamma(A)"
convert_model <- function(model) {
  paste0("phi(",   substr(model, 1, 1), ")",
         "p(",     substr(model, 2, 2), ")",
         "gamma(", substr(model, 3, 3), ")",
         "psi(",   substr(model, 4, 4), ")",
         "dd(",    substr(model, 5, 5), ")")
}

# Create file paths
file_paths <- paste0("scripts/integrated_model/models/porsche_II/",
                     sapply(model_list, convert_model),
                     ".jags")

# Write to a text file
writeLines(file_paths, "scripts/integrated_model/models/porsche/models/combinations.txt")



