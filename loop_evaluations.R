library(jagsUI)
library(tidyverse)

# =============================================================================
# Fixed parameters
# =============================================================================
nAug        <- 12
n.states    <- 2
n.occasions <- 10
N           <- 350
phi1        <- 0.75
phi2        <- 0.75
p1          <- 0.45
p2          <- 0.45
psi1        <- 0.25
psi2        <- 0.25
b_true      <- matrix(c(0.5, rep(0.32, n.occasions - 1),
                        0.6, rep(0.4,  n.occasions - 1)),
                      ncol = n.occasions, byrow = TRUE)
b_true      <- b_true / sum(b_true)

n.sims      <- 5
rhat_thresh <- 1.1

source("correct_simul.R")

# =============================================================================
# JAGS settings
# =============================================================================
ni <- 5000
nt <- 5
nb <- ni %/% 2.5
nc <- 3
na <- ni %/% 5

# =============================================================================
# Storage
# =============================================================================
results <- vector("list", n.sims)

# =============================================================================
# Helper: check convergence for a jags object
# Returns named vector of params with Rhat > threshold
# =============================================================================
check_rhat <- function(jags_obj, thresh = rhat_thresh) {
  rhat_vals <- jags_obj$Rhat
  # Rhat is a named list of arrays; flatten to vector
  flat <- unlist(rhat_vals)
  flat[!is.na(flat) & flat > thresh]
}

# =============================================================================
# Simulation loop
# =============================================================================
for (i in seq_len(n.sims)) {
  
  cat("\n============================\n")
  cat(sprintf("  Simulation %d / %d\n", i, n.sims))
  cat("============================\n")
  
  # --- Data simulation -------------------------------------------------------
  pop <- js.simul(phi1, phi2, p1, p2, psi1, psi2, b_true, N, n.occasions, n.states)
  list2env(pop, envir = environment())
  
  y_raw <- cbind(rep(0, nrow(y)), y)   # prepend dummy occasion
  
  # --- Two-state model -------------------------------------------------------
  y_two          <- y_raw
  y_two[y_two == 0] <- 3
  ym_two         <- pxda(y_two, nAug, unobs = 3)
  
  jd_two <- list(
    n.occasions = ncol(ym_two[[1]]),
    n.states    = n.states,
    MS          = nrow(ym_two[[1]]),
    FR          = ym_two[[2]],
    M           = sum(ym_two[[2]]),
    fr          = ym_two[[2]],
    ys          = ym_two[[1]]
  )
  
  two <- tryCatch(
    jags(jd_two, NULL,
         c("phi", "p", "psi", "N", "Nsuper", "b", "delta", "pi"),
         "two_states.jags", nc, na, ni, nb, nt, parallel = TRUE),
    error = function(e) { message("two-state JAGS error: ", e$message); NULL }
  )
  
  # --- One-state model -------------------------------------------------------
  y_one          <- y_raw
  y_one[y_one == 2] <- 1
  y_one[y_one == 0] <- 2   # unseen (was 0 or 3) -> 2
  y_one[y_one == 3] <- 2
  ym_one         <- pxda(y_one, nAug, unobs = 2)
  
  jd_one <- list(
    n.occasions = ncol(ym_one[[1]]),
    MS          = nrow(ym_one[[1]]),
    FR          = ym_one[[2]],
    M           = sum(ym_one[[2]]),
    fr          = ym_one[[2]],
    ys          = ym_one[[1]]
  )
  
  one <- tryCatch(
    jags(jd_one, NULL,
         c("phi", "p", "psi", "N", "Nsuper", "b", "delta", "pi"),
         "one_state.jags", nc, na, ni, nb, nt, parallel = TRUE),
    error = function(e) { message("one-state JAGS error: ", e$message); NULL }
  )
  
  # --- Convergence checks ----------------------------------------------------
  two_bad_rhats <- if (!is.null(two)) check_rhat(two) else NA
  one_bad_rhats <- if (!is.null(one)) check_rhat(one)  else NA
  
  two_converged <- !is.null(two) && length(two_bad_rhats) == 0
  one_converged <- !is.null(one) && length(one_bad_rhats) == 0
  
  if (!two_converged) {
    warning(sprintf("Sim %d: two-state model did not converge (%d params with Rhat > %.2f)",
                    i, length(two_bad_rhats), rhat_thresh))
  }
  if (!one_converged) {
    warning(sprintf("Sim %d: one-state model did not converge (%d params with Rhat > %.2f)",
                    i, length(one_bad_rhats), rhat_thresh))
  }
  
  # --- Store results ---------------------------------------------------------
  results[[i]] <- list(
    sim           = i,
    two           = two,
    one           = one,
    two_converged = two_converged,
    one_converged = one_converged,
    two_bad_rhats = two_bad_rhats,
    one_bad_rhats = one_bad_rhats,
    N.total       = N.total    # from list2env(pop, ...)
  )
  
  cat(sprintf("  Two-state converged: %s | One-state converged: %s\n",
              two_converged, one_converged))
}

# =============================================================================
# Save raw results
# =============================================================================
saveRDS(results, "simulation_results.rds")
cat("\nRaw results saved to simulation_results.rds\n")

# =============================================================================
# Convergence summary
# =============================================================================
conv_summary <- tibble(
  sim           = seq_len(n.sims),
  two_converged = map_lgl(results, "two_converged"),
  one_converged = map_lgl(results, "one_converged")
)

cat(sprintf("\nConvergence summary (Rhat threshold = %.2f):\n", rhat_thresh))
cat(sprintf("  Two-state: %d / %d converged\n",
            sum(conv_summary$two_converged), n.sims))
cat(sprintf("  One-state: %d / %d converged\n",
            sum(conv_summary$one_converged), n.sims))

# =============================================================================
# Helper: safely extract scalar posteriors from converged runs
# =============================================================================
extract_scalar <- function(results, model_name, param, converged_key) {
  keep <- map_lgl(results, converged_key)
  map_dfr(results[keep], function(r) {
    obj <- r[[model_name]]
    tibble(
      sim       = r$sim,
      model     = model_name,
      param     = param,
      estimated = obj$mean[[param]],
      lcl       = obj$q2.5[[param]],
      ucl       = obj$q97.5[[param]]
    )
  })
}

# phi -------------------------------------------------------------------------
phi_df <- bind_rows(
  map_dfr(results[map_lgl(results, "two_converged")], function(r) {
    tibble(
      sim   = r$sim, model = "Two-State",
      state = c("State 1", "State 2"),
      param = "phi",
      estimated = r$two$mean$phi,
      lcl       = r$two$q2.5$phi,
      ucl       = r$two$q97.5$phi
    )
  }),
  map_dfr(results[map_lgl(results, "one_converged")], function(r) {
    tibble(
      sim   = r$sim, model = "One-State",
      state = "Marginal",
      param = "phi",
      estimated = r$one$mean$phi,
      lcl       = r$one$q2.5$phi,
      ucl       = r$one$q97.5$phi
    )
  })
)

# p ---------------------------------------------------------------------------
p_df <- bind_rows(
  map_dfr(results[map_lgl(results, "two_converged")], function(r) {
    tibble(
      sim   = r$sim, model = "Two-State",
      state = c("State 1", "State 2"),
      param = "p",
      estimated = r$two$mean$p,
      lcl       = r$two$q2.5$p,
      ucl       = r$two$q97.5$p
    )
  }),
  map_dfr(results[map_lgl(results, "one_converged")], function(r) {
    tibble(
      sim   = r$sim, model = "One-State",
      state = "Marginal",
      param = "p",
      estimated = r$one$mean$p,
      lcl       = r$one$q2.5$p,
      ucl       = r$one$q97.5$p
    )
  })
)

# b ---------------------------------------------------------------------------
# true b: [state x occasion], marginal truth = colMeans
true_b_long <- as.data.frame(b_true) |>
  setNames(seq_len(n.occasions)) |>
  mutate(state = paste0("State ", seq_len(n.states))) |>
  pivot_longer(-state, names_to = "occasion", values_to = "true",
               names_transform = list(occasion = as.integer))

b_df <- bind_rows(
  map_dfr(results[map_lgl(results, "two_converged")], function(r) {
    b_arr <- r$two$mean$b
    if (is.null(dim(b_arr))) {
      tibble(sim = r$sim, model = "Two-State", state = "Pooled",
             occasion = seq_along(b_arr), estimated = b_arr,
             lcl = r$two$q2.5$b, ucl = r$two$q97.5$b)
    } else {
      expand.grid(state    = paste0("State ", seq_len(nrow(b_arr))),
                  occasion = seq_len(ncol(b_arr))) |>
        as_tibble() |>
        mutate(sim       = r$sim,
               model     = "Two-State",
               occasion  = as.integer(occasion),
               estimated = as.vector(t(b_arr)),
               lcl       = as.vector(t(r$two$q2.5$b)),
               ucl       = as.vector(t(r$two$q97.5$b)))
    }
  }),
  map_dfr(results[map_lgl(results, "one_converged")], function(r) {
    tibble(sim = r$sim, model = "One-State", state = "Marginal",
           occasion  = seq_along(r$one$mean$b),
           estimated = r$one$mean$b,
           lcl       = r$one$q2.5$b,
           ucl       = r$one$q97.5$b)
  })
) |>
  mutate(param = "b")

# N ---------------------------------------------------------------------------
# true N per state x occasion averaged across converged sims
N_df <- bind_rows(
  map_dfr(results[map_lgl(results, "two_converged")], function(r) {
    N_arr <- r$two$mean$N
    expand.grid(state    = paste0("State ", seq_len(nrow(N_arr))),
                occasion = seq_len(ncol(N_arr))) |>
      as_tibble() |>
      mutate(sim       = r$sim,
             model     = "Two-State",
             occasion  = as.integer(occasion),
             estimated = as.vector(t(N_arr)),
             lcl       = as.vector(t(r$two$q2.5$N)),
             ucl       = as.vector(t(r$two$q97.5$N)),
             param     = "N")
  }),
  map_dfr(results[map_lgl(results, "one_converged")], function(r) {
    tibble(sim = r$sim, model = "One-State", state = "Marginal",
           occasion  = seq_along(r$one$mean$N),
           estimated = r$one$mean$N,
           lcl       = r$one$q2.5$N,
           ucl       = r$one$q97.5$N,
           param     = "N")
  })
)

# true N: average across sims (each sim has its own realised N.total)
true_N_long <- map_dfr(results, function(r) {
  if (is.null(r$N.total)) return(NULL)
  as.data.frame(r$N.total) |>
    setNames(seq_len(ncol(r$N.total))) |>
    mutate(state = paste0("State ", seq_len(nrow(r$N.total)))) |>
    pivot_longer(-state, names_to = "occasion", values_to = "true",
                 names_transform = list(occasion = as.integer)) |>
    mutate(sim = r$sim)
}) |>
  group_by(state, occasion) |>
  summarise(true = mean(true), .groups = "drop")

# =============================================================================
# Summarise across simulations (mean estimate + 95% quantile envelope)
# =============================================================================
summarise_runs <- function(df) {
  df |>
    group_by(model, param, across(any_of(c("state", "occasion")))) |>
    summarise(
      n_sims    = n(),
      mean_est  = mean(estimated),
      lo_est    = quantile(estimated, 0.025),
      hi_est    = quantile(estimated, 0.975),
      mean_lcl  = mean(lcl),
      mean_ucl  = mean(ucl),
      .groups   = "drop"
    )
}

phi_sum <- summarise_runs(phi_df)
p_sum   <- summarise_runs(p_df)
b_sum   <- summarise_runs(b_df)
N_sum   <- summarise_runs(N_df)

# =============================================================================
# True scalar values for reference lines
# =============================================================================
true_scalars <- tibble(
  param = c("phi", "phi", "p", "p"),
  state = c("State 1", "State 2", "State 1", "State 2"),
  true  = c(phi1, phi2, p1, p2)
)

dodge <- position_dodge(width = 0.4)

# =============================================================================
# Plot 1: phi
# =============================================================================
phi_plot <- phi_sum |>
  left_join(true_scalars, by = c("param", "state")) |>
  ggplot(aes(x = state, color = model)) +
  geom_pointrange(aes(y = mean_est, ymin = lo_est, ymax = hi_est),
                  position = dodge, size = 0.6) +
  geom_point(aes(y = true), shape = 4, size = 4, color = "black",
             position = dodge) +
  geom_text(aes(y = mean_est, label = sprintf("n=%d", n_sims)),
            position = dodge, vjust = -1.2, size = 2.8, show.legend = FALSE) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = "phi", title = "Survival (phi)",
       subtitle = "Point = mean across sims | bar = 2.5–97.5% quantile | × = true value",
       color = "Model") +
  theme_bw() +
  theme(legend.position = "bottom")

# =============================================================================
# Plot 2: p
# =============================================================================
p_plot <- p_sum |>
  left_join(true_scalars, by = c("param", "state")) |>
  ggplot(aes(x = state, color = model)) +
  geom_pointrange(aes(y = mean_est, ymin = lo_est, ymax = hi_est),
                  position = dodge, size = 0.6) +
  geom_point(aes(y = true), shape = 4, size = 4, color = "black",
             position = dodge) +
  geom_text(aes(y = mean_est, label = sprintf("n=%d", n_sims)),
            position = dodge, vjust = -1.2, size = 2.8, show.legend = FALSE) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = "p", title = "Detection (p)",
       subtitle = "Point = mean across sims | bar = 2.5–97.5% quantile | × = true value",
       color = "Model") +
  theme_bw() +
  theme(legend.position = "bottom")

# =============================================================================
# Plot 3: b
# =============================================================================
b_plot <- b_sum |>
  left_join(true_b_long, by = c("state", "occasion")) |>
  ggplot(aes(x = occasion, color = model, fill = model,
             group = interaction(model, state))) +
  geom_ribbon(aes(ymin = lo_est, ymax = hi_est), alpha = 0.2, color = NA) +
  geom_line(aes(y = mean_est)) +
  geom_line(aes(y = true, group = state),
            color = "black", linetype = "dashed", na.rm = TRUE) +
  facet_wrap(~state) +
  scale_x_continuous(breaks = seq_len(n.occasions + 1)) +
  labs(x = "Occasion", y = "b",
       title = "Entry probability (b)",
       subtitle = "Line = mean across sims | ribbon = 2.5–97.5% quantile | dashed = true",
       color = "Model", fill = "Model") +
  theme_bw() +
  theme(legend.position = "bottom")

# =============================================================================
# Plot 4: N
# =============================================================================
N_plot <- N_sum |>
  left_join(true_N_long, by = c("state", "occasion")) |>
  ggplot(aes(x = occasion, color = model, fill = model,
             group = interaction(model, state))) +
  geom_ribbon(aes(ymin = lo_est, ymax = hi_est), alpha = 0.2, color = NA) +
  geom_line(aes(y = mean_est)) +
  geom_line(aes(y = true, group = state),
            color = "black", linetype = "dashed", na.rm = TRUE) +
  facet_wrap(~state) +
  scale_x_continuous(breaks = seq_len(n.occasions)) +
  labs(x = "Occasion", y = "N",
       title = "Abundance (N)",
       subtitle = "Line = mean across sims | ribbon = 2.5–97.5% quantile | dashed = mean true N",
       color = "Model", fill = "Model") +
  theme_bw() +
  theme(legend.position = "bottom")

# =============================================================================
# Convergence failure summary plot
# =============================================================================
conv_plot <- conv_summary |>
  pivot_longer(-sim, names_to = "model", values_to = "converged") |>
  mutate(model = recode(model,
                        two_converged = "Two-State",
                        one_converged = "One-State")) |>
  ggplot(aes(x = sim, y = model, fill = converged)) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_manual(values = c("TRUE" = "#2ecc71", "FALSE" = "#e74c3c"),
                    labels = c("TRUE" = "Converged", "FALSE" = "Failed")) +
  labs(x = "Simulation", y = NULL, fill = NULL,
       title = "Convergence status per simulation",
       subtitle = sprintf("Rhat threshold = %.2f", rhat_thresh)) +
  scale_x_continuous(breaks = seq_len(n.sims)) +
  theme_bw() +
  theme(legend.position = "bottom")

# =============================================================================
# Print all plots
# =============================================================================
print(conv_plot)
print(phi_plot)
print(p_plot)
print(b_plot)
print(N_plot)

# =============================================================================
# Numeric bias summary table
# =============================================================================
bias_summary <- bind_rows(
  phi_sum |>
    left_join(true_scalars, by = c("param", "state")) |>
    mutate(bias = mean_est - true, rel_bias = bias / true * 100),
  p_sum |>
    left_join(true_scalars, by = c("param", "state")) |>
    mutate(bias = mean_est - true, rel_bias = bias / true * 100)
) |>
  select(model, param, state, n_sims, mean_est, true, bias, rel_bias,
         lo_est, hi_est)

cat("\n--- Bias Summary (phi and p) ---\n")
print(bias_summary, n = Inf)
