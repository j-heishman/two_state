library(cmdstanr)
library(posterior)
library(loo)

# Data list -- note underscore naming convention for Stan
stan.data <- list(
  n_occasions = dim(y_marginal[[1]])[2],
  MS          = dim(y_marginal[[1]])[1],
  FR          = y_marginal[[2]],
  M           = sum(y_marginal[[2]]),
  ys          = y_marginal[[1]]
  # n.states and fr dropped -- n_states is hardcoded in Stan (4),
  # fr is not needed as a separate data input
)

mod <- cmdstan_model("models/two_states.stan")

fit <- mod$sample(
  data            = stan.data,
  chains          = nc,       # 3
  parallel_chains = nc,
  iter_warmup     = nb,       # 80
  iter_sampling   = ni,  # 120
  refresh         = 100,
)

# Equivalent summary to jags() output
fit$summary(c("phi", "p", "psi", "N", "Nsuper", "b"))

# LOO -- the main payoff vs JAGS
log_lik <- fit$draws("log_lik", format = "matrix")
loo_fit <- loo(log_lik, cores = parallel::detectCores())
plot(loo_fit)
