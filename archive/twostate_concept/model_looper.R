#### model_looper.R ============================================================
# 24 February 2026
# Joshua Heishman (heishman.joshua@gmail.com)
# Evaluate bias and variance of two_state.R via repeated simulation
# Includes convergence filtering and state-specific abundance assessment

library(tidyverse)

nsim <- 200
conv_threshold <- 1.1

phis      <- list()
ps        <- list()
psis      <- list()
Nsupers   <- list()
Ntotals   <- list()
Nstates   <- list()

keep_sim <- logical(nsim)

for (s in 77:nsim) {
  
  cat("Simulation", s, "of", nsim, "\n")
  
  source("two_state.R")
  
  rhat_two <- max(unlist(two$Rhat), na.rm = T)
  rhat_one <- max(unlist(one$Rhat), na.rm = T)
  
  if (rhat_two < conv_threshold && rhat_one < conv_threshold) {
    
    keep_sim[s] <- TRUE
    
    ## --- Survival -----------------------------------------------------------
    phis[[s]] <- tibble(
      sim   = s,
      model = c("two_state_1", "two_state_2", "one_state"),
      true  = c(phi1, phi2, phi1),
      est   = c(two$mean$phi, one$mean$phi)
    )
    
    ## --- Detection ----------------------------------------------------------
    ps[[s]] <- tibble(
      sim   = s,
      model = c("two_state_1", "two_state_2", "one_state"),
      true  = c(p1, p2, p1),
      est   = c(two$mean$p, one$mean$p)
    )
    
    ## --- Movement (two-state only) -----------------------------------------
    psis[[s]] <- tibble(
      sim   = s,
      param = c("psi1", "psi2"),
      true  = c(psi1, psi2),
      est   = two$mean$psi
    )
    
    ## --- Superpopulation ----------------------------------------------------
    Nsupers[[s]] <- tibble(
      sim   = s,
      model = c("two_state", "one_state"),
      true  = N,
      est   = c(two$mean$Nsuper, one$mean$Nsuper)
    )
    
    ## --- Total abundance ----------------------------------------------------
    Ntotals[[s]] <- tibble(
      sim   = s,
      time  = 1:length(two$mean$N_both),
      true  = N.total,
      two   = two$mean$N_both,
      one   = one$mean$N
    )
    
    ## --- State-specific abundance (Two-state only) --------------------------
    Nstates[[s]] <- bind_rows(
      tibble(
        sim   = s,
        state = "A",
        time  = 1:length(N.A),
        true  = N.A,
        est   = two$mean$N[1, ]
      ),
      tibble(
        sim   = s,
        state = "B",
        time  = 1:length(N.B),
        true  = N.B,
        est   = two$mean$N[2, ]
      )
    )
    
  } else {
    keep_sim[s] <- FALSE
    cat("  -> Excluded due to Rhat >= 1.1\n")
  }
}

cat("Retained", sum(keep_sim), "of", nsim, "simulations\n")

# bind retained results --------------------------------------------------------

phi_df   <- bind_rows(phis[keep_sim])
p_df     <- bind_rows(ps[keep_sim])
psi_df   <- bind_rows(psis[keep_sim])
Nsup_df  <- bind_rows(Nsupers[keep_sim])
Ntot_df  <- bind_rows(Ntotals[keep_sim])
Nstate_df<- bind_rows(Nstates[keep_sim])

# bias summaries ---------------------------------------------------------------

phi_summary <- phi_df %>%
  mutate(bias = est - true) %>%
  group_by(model) %>%
  reframe(mean_bias = mean(bias),
          var_est   = var(est))

p_summary <- p_df %>%
  mutate(bias = est - true) %>%
  group_by(model) %>%
  reframe(mean_bias = mean(bias),
          var_est   = var(est))

psi_summary <- psi_df %>%
  mutate(bias = est - true) %>%
  group_by(param) %>%
  reframe(mean_bias = mean(bias),
          var_est   = var(est))

Nsup_summary <- Nsup_df %>%
  mutate(bias = est - true) %>%
  group_by(model) %>%
  reframe(mean_bias = mean(bias),
          var_est   = var(est))

# difference between models (total abundance) --------------------------------

Ntot_diff <- Ntot_df %>%
  mutate(diff = two - one) %>%
  group_by(time) %>%
  reframe(mean_diff = mean(diff),
          var_diff  = var(diff))

# state-specific abundance bias -----------------------------------------------

Nstate_bias <- Nstate_df %>%
  mutate(bias = est - true)

# ------------------------------------------------------------------------------
# PLOTS
# ------------------------------------------------------------------------------

# Survival bias
phi_df %>%
  mutate(bias = est - true) %>%
  ggplot(aes(x = model, y = bias)) +
  geom_boxplot() +
  geom_hline(yintercept = 0, linetype = 2) +
  theme_bw() +
  labs(y = "Bias (phi)")

# Detection bias
p_df %>%
  mutate(bias = est - true) %>%
  ggplot(aes(x = model, y = bias)) +
  geom_boxplot() +
  geom_hline(yintercept = 0, linetype = 2) +
  theme_bw() +
  labs(y = "Bias (p)")

# Movement bias (two-state only)
psi_df %>%
  mutate(bias = est - true) %>%
  ggplot(aes(x = param, y = bias)) +
  geom_boxplot() +
  geom_hline(yintercept = 0, linetype = 2) +
  theme_bw() +
  labs(y = "Bias (psi)")

# Superpopulation bias
Nsup_df %>%
  ggplot(aes(x = model, y = est - true)) +
  geom_boxplot() +
  geom_hline(yintercept = 0, linetype = 2) +
  theme_bw() +
  labs(y = "Bias (Nsuper)")

# Difference between models (total abundance)
Ntot_df %>% mutate(diff2 = two - true, diff1 = one - true) %>%
  ggplot(aes(group = time)) +
  geom_boxplot(aes(x = time + 0.1, y = diff2), alpha = 0.2, fill = "blue", notch = T) +     # compare to diff1
  geom_boxplot(aes(x = time - 0.1, y = diff1), alpha = 0.2, fill = "red", notch = T) +
  geom_hline(yintercept = 0, linetype = 2) +
  theme_bw() +
  labs(y = "Bias: (N)", x = "Time")

# State-specific abundance bias
Nstate_bias %>%
  ggplot(aes(x = time, y = bias, group = time)) +
  geom_boxplot(alpha = 0.3) +
  # stat_summary(fun = mean, geom = "line", linewidth = 1.2) +
  geom_hline(yintercept = 0, linetype = 2) +
  facet_wrap(~ state) +
  theme_bw() +
  labs(y = "Bias: N_hat - N_true",
       title = "Two-State Model: State-Specific Abundance Bias")

save.image("sims_out.RData")
