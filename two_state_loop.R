#### two_state_sim_loop.R ======================================================
# 16 February 2026
# Joshua Heishman (heishman.joshua@gmail.com)

library(jagsUI)
library(tidyverse)

n.states    <- 2
n.occasions <- 10
prop_enterA <- rep(0.5, n.occasions - 1)

ni   <- 12000
nt   <- 4
nb   <- ni %/% 3
nc   <- 5
na   <- 3000
nAug <- 10
bugs <- "two_states.txt"
n.sims <- 200

# Rhat threshold for convergence
rhat_thresh <- 1.1

collapse.ch <- function(ch) {
  options(warn = -1)
  ch.char    <- apply(ch, 1, function(x) paste(x, collapse = ","))
  ch.sum.out <- t(sapply(strsplit(names(table(ch.char)), split = ","), as.numeric))
  fr.out     <- as.numeric(as.vector(table(ch.char)))
  list(ch.sum.out, fr.out)
}

pxda <- function(y, nAug) {
  y      <- collapse.ch(y)
  y[[1]] <- rbind(y[[1]], c(rep(3, dim(y[[1]])[2])))
  y[[2]] <- append(y[[2]], round(dim(y[[1]])[1] * nAug))
  y
}

results_abund   <- vector("list", n.sims)
results_phi     <- vector("list", n.sims)
results_p       <- vector("list", n.sims)
results_psi     <- vector("list", n.sims)
results_runtime <- vector("list", n.sims)   # runtime + convergence metadata

for (sim in 1:n.sims) {
  
  cat(sprintf("\n===== Simulation %d / %d =====\n", sim, n.sims))
  
  # --------------------------------------------------------------------------
  # Draw random parameters each simulation
  # --------------------------------------------------------------------------
  phiA <- runif(1, 0, 1)
  phiB <- runif(1, 0, 1)
  pA   <- runif(1, 0, 1)
  pB   <- runif(1, 0, 1)
  psiA <- runif(1, 0, 1)
  psiB <- runif(1, 0, 1)
  M    <- sample(200:1000, 1)
  
  gamma <- (x <- runif(n.occasions - 1)) / sum(x)
  
  z <- matrix(1, nrow = M, ncol = n.occasions)
  y <- matrix(0, nrow = M, ncol = n.occasions)
  
  for (i in 1:M) {
    entry_time  <- sample(1:(n.occasions - 1), 1, prob = gamma)
    entry_state <- sample(c(2, 3), 1,
                          prob = c(prop_enterA[entry_time], 1 - prop_enterA[entry_time]))
    z[i, entry_time] <- entry_state
    
    for (t in (entry_time + 1):n.occasions) {
      if (z[i, t - 1] == 2) {
        z[i, t] <- sample(c(2, 3, 4), 1,
                          prob = c(phiA * (1 - psiA), phiA * psiA, 1 - phiA))
      } else if (z[i, t - 1] == 3) {
        z[i, t] <- sample(c(2, 3, 4), 1,
                          prob = c(phiB * psiB, phiB * (1 - psiB), 1 - phiB))
      } else {
        z[i, t] <- 4
      }
    }
    
    for (t in entry_time:n.occasions) {
      if (z[i, t] == 2) {
        y[i, t] <- sample(c(1, 0), 1, prob = c(pA, 1 - pA))
      } else if (z[i, t] == 3) {
        y[i, t] <- sample(c(2, 0), 1, prob = c(pB, 1 - pB))
      }
    }
  }
  
  y          <- cbind(rep(0, nrow(y)), y)
  y[y == 0]  <- 3
  y_marginal <- pxda(y, nAug)
  
  jags.data <- list(
    "n.occasions" = n.occasions,
    "n.states"    = n.states,
    "MS"          = dim(y_marginal[[1]])[1],
    "FR"          = y_marginal[[2]],
    "M"           = sum(y_marginal[[2]]),
    "fr"          = y_marginal[[2]],
    "ys"          = y_marginal[[1]]
  )
  
  t_start <- proc.time()[["elapsed"]]
  
  out <- tryCatch(
    jags(jags.data, NULL, c("phi", "p", "psi", "N", "Nsuper"), bugs,
         n.chains = nc, n.thin = nt, n.iter = ni, n.burnin = nb, n.adapt = na,
         parallel = TRUE),
    error = function(e) { message("JAGS failed: ", e$message); NULL }
  )
  
  elapsed <- proc.time()[["elapsed"]] - t_start
  
  if (is.null(out)) {
    results_runtime[[sim]] <- data.frame(sim = sim, elapsed = elapsed,
                                         converged = FALSE, max_rhat = NA,
                                         n_nonconverged = NA)
    next
  }
  
  # --------------------------------------------------------------------------
  # Convergence check: flag any monitored scalar/vector params with Rhat >= threshold
  # --------------------------------------------------------------------------
  rhat_vals       <- out$Rhat
  # jagsUI stores Rhat as a named list mirroring the params structure;
  # unlist to get all scalar Rhats across all param elements
  rhat_vec        <- unlist(rhat_vals)
  rhat_vec        <- rhat_vec[!is.na(rhat_vec)]
  max_rhat        <- max(rhat_vec)
  n_nonconverged  <- sum(rhat_vec >= rhat_thresh)
  converged       <- max_rhat < rhat_thresh
  
  results_runtime[[sim]] <- data.frame(
    sim            = sim,
    elapsed        = elapsed,
    converged      = converged,
    max_rhat       = max_rhat,
    n_nonconverged = n_nonconverged,
    M              = M,
    phiA = phiA, phiB = phiB,
    pA = pA, pB = pB,
    psiA = psiA, psiB = psiB
  )
  
  if (!converged) {
    cat(sprintf("  [!] Sim %d: poor convergence (max Rhat = %.3f, %d params >= %.1f) — excluded\n",
                sim, max_rhat, n_nonconverged, rhat_thresh))
    next
  }
  
  # --------------------------------------------------------------------------
  # Abundance: relative bias — true N varies by sim and by draw of gamma/M
  # --------------------------------------------------------------------------
  true_N  <- rbind(colSums(z == 2)[-ncol(z)], colSums(z == 3)[-ncol(z)])
  est_N   <- rbind(out$mean$N[1, ],  out$mean$N[2, ])
  lower_N <- rbind(out$q2.5$N[1, ],  out$q2.5$N[2, ])
  upper_N <- rbind(out$q97.5$N[1, ], out$q97.5$N[2, ])
  
  results_abund[[sim]] <- data.frame(
    sim   = sim,
    state = rep(c("A", "B"), each = n.occasions - 1),
    time  = rep(1:(n.occasions - 1), 2),
    true  = c(true_N[1, ],  true_N[2, ]),
    est   = c(est_N[1, ],   est_N[2, ]),
    lower = c(lower_N[1, ], lower_N[2, ]),
    upper = c(upper_N[1, ], upper_N[2, ])
  ) |>
    mutate(
      rel_bias = (est - true) / true,
      covered  = lower <= true & true <= upper
    )
  
  # --------------------------------------------------------------------------
  # phi, p, psi: true values vary by sim — use relative bias throughout.
  #   Flag sims where true value < 0.05 for psi (relative bias unstable near 0)
  # --------------------------------------------------------------------------
  results_phi[[sim]] <- data.frame(
    sim   = sim,
    state = c("A", "B"),
    true  = c(phiA, phiB),
    est   = out$mean$phi,
    lower = out$q2.5$phi,
    upper = out$q97.5$phi
  ) |> mutate(
    rel_bias   = (est - true) / true,
    covered    = lower <= true & true <= upper,
    near_zero  = true < 0.05
  )
  
  results_p[[sim]] <- data.frame(
    sim   = sim,
    state = c("A", "B"),
    true  = c(pA, pB),
    est   = out$mean$p,
    lower = out$q2.5$p,
    upper = out$q97.5$p
  ) |> mutate(
    rel_bias  = (est - true) / true,
    covered   = lower <= true & true <= upper,
    near_zero = true < 0.05
  )
  
  results_psi[[sim]] <- data.frame(
    sim        = sim,
    transition = c("A to B", "B to A"),
    true       = c(psiA, psiB),
    est        = c(out$mean$psi[1], out$mean$psi[2]),
    lower      = c(out$q2.5$psi[1],  out$q2.5$psi[2]),
    upper      = c(out$q97.5$psi[1], out$q97.5$psi[2])
  ) |> mutate(
    rel_bias  = (est - true) / true,
    covered   = lower <= true & true <= upper,
    near_zero = true < 0.05   # flag for psi: relative bias inflates near 0
  )
}

# =============================================================================
# Runtime summary
# =============================================================================

runtime_df <- bind_rows(results_runtime)

cat("\n===== Runtime Summary =====\n")
runtime_df |>
  summarise(
    n_total        = n(),
    n_converged    = sum(converged, na.rm = TRUE),
    n_failed       = sum(is.na(converged)),
    pct_converged  = mean(converged, na.rm = TRUE) * 100,
    mean_elapsed_s = mean(elapsed, na.rm = TRUE),
    sd_elapsed_s   = sd(elapsed,   na.rm = TRUE),
    min_elapsed_s  = min(elapsed,  na.rm = TRUE),
    max_elapsed_s  = max(elapsed,  na.rm = TRUE)
  ) |> print()

cat("\nMax Rhat distribution across converged sims:\n")
runtime_df |>
  filter(converged) |>
  pull(max_rhat) |>
  summary() |>
  print()

# =============================================================================
# Summarise: relative bias, MAE, coverage
#   Exclude near_zero rows for psi (relative bias unreliable)
# =============================================================================

n_sims_needed <- function(sigma, d, conf = 0.95) {
  ceiling((qnorm(1 - (1 - conf) / 2) * sigma / d)^2)
}

summarise_rel <- function(df_list, group_var, exclude_near_zero = FALSE) {
  df <- bind_rows(df_list[!sapply(df_list, is.null)])
  if (exclude_near_zero && "near_zero" %in% names(df))
    df <- filter(df, !near_zero)
  df |>
    group_by(across(all_of(group_var))) |>
    summarise(
      n              = n(),
      mean_rel_bias  = mean(rel_bias),
      sd_rel_bias    = sd(rel_bias),
      mcse_bias      = sd_rel_bias / sqrt(n),
      mae_rel        = mean(abs(rel_bias)),
      coverage       = mean(covered),
      mcse_cov       = sqrt(coverage * (1 - coverage) / n),
      n_needed_bias  = n_sims_needed(sd_rel_bias, d = 0.05),
      n_needed_cov   = n_sims_needed(           # for coverage ±0.02
        sqrt(coverage * (1 - coverage)), d = 0.02),
      .groups = "drop"
    )
}

abund_summary <- summarise_rel(results_abund, c("state", "time"))
phi_summary   <- summarise_rel(results_phi,   "state")
p_summary     <- summarise_rel(results_p,     "state")
psi_summary   <- summarise_rel(results_psi,   "transition", exclude_near_zero = TRUE)

cat("\n--- Abundance relative bias summary ---\n");   print(abund_summary, n = Inf)
cat("\n--- Survival relative bias summary ---\n");    print(phi_summary)
cat("\n--- Detection relative bias summary ---\n");   print(p_summary)
cat("\n--- Movement relative bias summary ---\n");    print(psi_summary)

# =============================================================================
# Plots
# =============================================================================

base_theme <- theme_bw(base_family = "mono") +
  theme(
    strip.background = element_rect(fill = "#1a1a2e"),
    strip.text       = element_text(color = "white", face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#e0e0e0", linewidth = 0.3),
    plot.title       = element_text(face = "bold", size = 13),
    plot.subtitle    = element_text(size = 9, color = "#555555"),
    axis.title       = element_text(face = "bold", size = 10)
  )

n_conv <- sum(runtime_df$converged, na.rm = TRUE)

# ---- 1a. Abundance: relative bias by state x time -------------------------
p_abund_bias <- ggplot(abund_summary, aes(x = time)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_ribbon(aes(ymin = mean_rel_bias - 1.96 * mcse_bias,
                  ymax = mean_rel_bias + 1.96 * mcse_bias),
              fill = "tomato", alpha = 0.3) +
  geom_line(aes(y = mean_rel_bias),  color = "tomato3", linewidth = 0.9) +
  geom_point(aes(y = mean_rel_bias), color = "tomato3", size = 2) +
  facet_wrap(~state) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(x        = "Time",
       y        = "Mean relative bias  [(est-true)/true]",
       title    = "Abundance: Relative Bias by State and Time",
       subtitle = sprintf("Red band = ±1.96 × MCSE  |  n = %d converged simulations", n_conv)) +
  base_theme

# ---- 1b. Abundance: coverage by state x time ------------------------------
p_abund_cov <- ggplot(abund_summary, aes(x = time)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", color = "grey50") +
  geom_ribbon(aes(ymin = coverage - 1.96 * mcse_cov,
                  ymax = coverage + 1.96 * mcse_cov),
              fill = "cyan", alpha = 0.3) +
  geom_line(aes(y = coverage),  color = "cyan3", linewidth = 0.9) +
  geom_point(aes(y = coverage), color = "cyan3", size = 2) +
  facet_wrap(~state) +
  scale_y_continuous(limits = c(0, 1),
                     labels = scales::percent_format(accuracy = 1)) +
  labs(x        = "Time",
       y        = "95% CI coverage rate",
       title    = "Abundance: 95% CI Coverage by State and Time",
       subtitle = "Dashed = nominal 0.95  |  Cyan band = ±1.96 × MCSE") +
  base_theme

# ---- 2-4. phi/p/psi: relative bias boxplot + coverage annotation ----------
plot_rel <- function(df_list, group_var, x_lab, title,
                     exclude_near_zero = FALSE) {
  raw  <- bind_rows(df_list[!sapply(df_list, is.null)])
  if (exclude_near_zero && "near_zero" %in% names(raw))
    raw <- filter(raw, !near_zero)
  smry <- summarise_rel(df_list, group_var, exclude_near_zero)
  
  ggplot(raw, aes(x = .data[[group_var]], y = rel_bias)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_boxplot(fill = "cyan3", alpha = 0.5, outlier.size = 0.8,
                 outlier.alpha = 0.4, width = 0.4) +
    geom_text(data = smry,
              aes(x     = .data[[group_var]],
                  y     = Inf,
                  label = sprintf("cov=%.2f\nrel.bias=%+.3f\nMAE=%.3f",
                                  coverage, mean_rel_bias, mae_rel)),
              vjust = 1.2, size = 2.8, family = "mono", inherit.aes = FALSE) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    labs(x        = x_lab,
         y        = "Relative bias  [(est-true)/true]",
         title    = title,
         subtitle = sprintf("n = %d converged sims%s",
                            n_conv,
                            if (exclude_near_zero) "  |  true < 0.05 excluded" else "")) +
    base_theme
}

p_phi <- plot_rel(results_phi, "state",      "State",      "Survival: Relative Bias")
p_p   <- plot_rel(results_p,   "state",      "State",      "Detection: Relative Bias")
p_psi <- plot_rel(results_psi, "transition", "Transition", "Movement: Relative Bias",
                  exclude_near_zero = TRUE)

# ---- 5. Runtime distribution ----------------------------------------------
p_runtime <- ggplot(filter(runtime_df, !is.na(elapsed)),
                    aes(x = elapsed / 60)) +
  geom_histogram(aes(fill = converged), bins = 40, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = c("TRUE" = "cyan3", "FALSE" = "tomato3"),
                    labels = c("TRUE" = "Converged", "FALSE" = "Poor convergence"),
                    name   = NULL) +
  annotate("text",
           x     = Inf, y = Inf,
           label = sprintf("mean = %.1f min\nsd = %.1f min",
                           mean(runtime_df$elapsed, na.rm = TRUE) / 60,
                           sd(runtime_df$elapsed,   na.rm = TRUE) / 60),
           hjust = 1.1, vjust = 1.3, size = 3.2, family = "mono") +
  labs(x        = "Elapsed time (minutes)",
       y        = "Count",
       title    = "Per-Simulation Runtime Distribution",
       subtitle = sprintf("n = %d total  |  %d converged  |  %d poor convergence",
                          nrow(runtime_df),
                          sum(runtime_df$converged, na.rm = TRUE),
                          sum(!runtime_df$converged, na.rm = TRUE))) +
  base_theme

print(p_abund_bias)
print(p_abund_cov)
print(p_phi)
print(p_p)
print(p_psi)
print(p_runtime)

save.image("output.RData")
