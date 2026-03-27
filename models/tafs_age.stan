// Burbot marginalized multi-state CMR model
// 32 states: 1=not-yet-entered, 2-31=alive(age2-16 x ID/BC), 32=dead
// 3 observations: 1=captured ID, 2=captured BC, 3=not captured
// Marginalized over state sequence using forward algorithm

data {
  int<lower=1> n_occasions;
  int<lower=1> MS;           // number of unique capture histories
  int<lower=1> n_ages;       // 15 (ages 2-16)
  int<lower=1> n_locations;  // 2 (ID, BC)
  int<lower=1> n_states;     // 32
  array[MS] int<lower=1> FR; // frequency of each capture history (for binomial)
  array[MS] int<lower=1> fr; // same (used as observed successes)
  array[MS, n_occasions] int<lower=1, upper=32> ys; // unique capture histories
  int<lower=1> M;            // total augmented population size
}

parameters {
  vector<lower=0, upper=1>[n_ages]     phi;  // age-specific survival (a=1 -> age2)
  vector<lower=0, upper=1>[n_locations] p;   // detection: p[1]=ID, p[2]=BC
  vector<lower=0, upper=1>[n_locations] psi; // movement: psi[1]=ID->BC, psi[2]=BC->ID

  // Dirichlet entry parameters: gamma[31, n_occasions-1]
  // Each column sums to 1 over 31 live states (not-yet-entered handled separately)
  array[n_occasions - 1] simplex[31] gamma_raw;
}

transformed parameters {
  // gamma[s, t]: probability of entering state s at occasion t
  // s in 1:31 maps to states 1:31 (state 32=dead never entered)
  // Pad gamma to full 32 dims: gamma[32, t] = 0 always
  array[n_occasions - 1] vector[32] gamma;
  for (t in 1:(n_occasions - 1)) {
    for (s in 1:31) gamma[t][s] = gamma_raw[t][s];
    gamma[t][32] = 0.0;
  }

  // omega[from, to, t] — transition matrix
  // Built as array of matrices for efficiency
  array[n_occasions - 1] matrix[32, 32] omega;
  for (t in 1:(n_occasions - 1)) {
    // Initialize all to 0
    for (s in 1:32) for (r in 1:32) omega[t][s, r] = 0.0;

    // State 1: not yet entered — can enter any live state or stay unborn
    for (s in 1:31) omega[t][1, s] = gamma[t][s];
    omega[t][1, 32] = 0.0;

    // States 2-31: alive (age a, location loc)
    // State index: s = (a-1)*2 + loc + 1, a in 1:15, loc in 1:2
    // Next age states: (a)*2 + loc + 1
    for (a in 1:(n_ages - 1)) {  // a=1..14 (ages 2-15), can survive to next age
      int s_ID = (a - 1) * 2 + 2;   // alive, age a+1, ID
      int s_BC = (a - 1) * 2 + 3;   // alive, age a+1, BC
      int ns_ID = a * 2 + 2;        // alive, age a+2, ID
      int ns_BC = a * 2 + 3;        // alive, age a+2, BC

      // From ID
      omega[t][s_ID, ns_ID] = phi[a] * (1 - psi[1]);
      omega[t][s_ID, ns_BC] = phi[a] * psi[1];
      omega[t][s_ID, 32]    = 1 - phi[a];

      // From BC
      omega[t][s_BC, ns_ID] = phi[a] * psi[2];
      omega[t][s_BC, ns_BC] = phi[a] * (1 - psi[2]);
      omega[t][s_BC, 32]    = 1 - phi[a];
    }

    // States 30, 31: age 16 (max age), all die
    omega[t][30, 32] = 1.0;
    omega[t][31, 32] = 1.0;

    // State 32: dead absorbing
    omega[t][32, 32] = 1.0;
  }

  // rho[state, obs, t]: observation probabilities
  // obs: 1..31 = captured in state s, 32 = not captured
  // For alive state s: rho[s, s, t] = p[loc], rho[s, 32, t] = 1 - p[loc]
  // State 1 (unborn): rho[1, 32, t] = 1
  // State 32 (dead):  rho[32, 32, t] = 1
  array[n_occasions - 1] matrix[32, 32] rho;
  for (t in 1:(n_occasions - 1)) {
    for (s in 1:32) for (o in 1:32) rho[t][s, o] = 0.0;

    rho[t][1, 32]  = 1.0;
    rho[t][32, 32] = 1.0;

    for (a in 1:n_ages) {
      int s_ID = (a - 1) * 2 + 2;
      int s_BC = (a - 1) * 2 + 3;
      rho[t][s_ID, s_ID] = p[1];
      rho[t][s_ID, 32]   = 1 - p[1];
      rho[t][s_BC, s_BC] = p[2];
      rho[t][s_BC, 32]   = 1 - p[2];
    }
  }

  // Forward algorithm (marginalized likelihood) for each unique capture history
  // zeta[t, s]: unnormalized forward probability of being in state s at time t
  // given all observations up to t
  array[MS] real log_lik;
  for (i in 1:MS) {
    vector[32] zeta;
    // t=1: all mass in state 1 (not yet entered)
    zeta = rep_vector(0.0, 32);
    zeta[1] = 1.0;

    for (t in 2:n_occasions) {
      vector[32] zeta_new;
      int obs = ys[i, t];
      // zeta_new[r] = sum_s zeta[s] * omega[t-1][s,r] * rho[t-1][r, obs]
      for (r in 1:32) {
        // omega is stored as omega[t][from, to], so column r is omega[t][,r]
        zeta_new[r] = dot_product(zeta, col(omega[t - 1], r)) * rho[t - 1][r, obs];
      }
      zeta = zeta_new;
    }

    log_lik[i] = log(sum(zeta));
  }
}

model {
  // Priors
  phi ~ beta(1, 1);
  p   ~ beta(1, 1);
  psi ~ beta(1, 1);
  // gamma_raw: implicit Dirichlet(1,...,1) via simplex uniform prior

  // Likelihood: binomial counts of capture histories
  // fr[i] ~ Binomial(FR[i], exp(log_lik[i]))
  for (i in 1:MS) {
    target += binomial_lpmf(fr[i] | FR[i], exp(log_lik[i]));
  }
}

generated quantities {
  // qgamma[t]: probability of not yet having entered by occasion t
  vector[n_occasions - 1] qgamma;
  qgamma[1] = 1.0;
  for (t in 2:(n_occasions - 1)) {
    qgamma[t] = qgamma[t - 1] * gamma_raw[t - 1][1]; // gamma[1,t-1] = P(stay unborn)
  }

  // c[loc, age, t]: unconditional entry probability
  array[n_locations, n_ages, n_occasions - 1] real c_entry;
  for (loc in 1:n_locations) {
    for (a in 1:n_ages) {
      for (t in 1:(n_occasions - 1)) {
        // gamma index for (loc, age a): (a-1)*2 + loc + 1, shifted by 1 for state 1
        int gidx = (a - 1) * 2 + loc + 1; // state index 2..31
        c_entry[loc, a, t] = gamma_raw[t][gidx] * qgamma[t];
      }
    }
  }

  real pi_entry = 0.0;
  for (loc in 1:n_locations)
    for (a in 1:n_ages)
      for (t in 1:(n_occasions - 1))
        pi_entry += c_entry[loc, a, t];

  // b[loc, a, t]: conditional entry proportions; B = expected counts
  array[n_locations, n_ages, n_occasions - 1] real b_entry;
  array[n_locations, n_ages, n_occasions - 1] real B_entry;
  for (loc in 1:n_locations) {
    for (a in 1:n_ages) {
      for (t in 1:(n_occasions - 1)) {
        b_entry[loc, a, t] = c_entry[loc, a, t] / pi_entry;
        B_entry[loc, a, t] = c_entry[loc, a, t] * M;
      }
    }
  }

  // Abundance recursion N[loc, age, t]
  array[n_locations, n_ages, n_occasions - 1] real N;
  for (loc in 1:n_locations)
    for (a in 1:n_ages)
      N[loc, a, 1] = B_entry[loc, a, 1];

  for (t in 2:(n_occasions - 1)) {
    for (loc in 1:n_locations)
      N[loc, 1, t] = B_entry[loc, 1, t];
    for (a in 2:n_ages) {
      N[1, a, t] = B_entry[1, a, t] + (N[1, a-1, t-1] * (1 - psi[1]) + N[2, a-1, t-1] * psi[2]) * phi[a-1];
      N[2, a, t] = B_entry[2, a, t] + (N[2, a-1, t-1] * (1 - psi[2]) + N[1, a-1, t-1] * psi[1]) * phi[a-1];
    }
  }

  array[n_ages, n_occasions - 1] real N_age;
  vector[n_occasions - 1] N_ID;
  vector[n_occasions - 1] N_BC;
  vector[n_occasions - 1] N_total;
  for (t in 1:(n_occasions - 1)) {
    for (a in 1:n_ages) N_age[a, t] = N[1, a, t] + N[2, a, t];
    N_ID[t]    = 0.0;
    N_BC[t]    = 0.0;
    for (a in 1:n_ages) {
      N_ID[t] += N[1, a, t];
      N_BC[t] += N[2, a, t];
    }
    N_total[t] = N_ID[t] + N_BC[t];
  }

  vector[n_occasions - 2] lambda_total;
  vector[n_occasions - 2] lambda_ID;
  vector[n_occasions - 2] lambda_BC;
  for (t in 1:(n_occasions - 2)) {
    lambda_total[t] = N_total[t + 1] / N_total[t];
    lambda_ID[t]    = N_ID[t + 1]    / N_ID[t];
    lambda_BC[t]    = N_BC[t + 1]    / N_BC[t];
  }

  // Log-likelihoods for LOO/WAIC — weighted by frequency
  vector[MS] loglik;
  for (i in 1:MS) loglik[i] = log_lik[i];
}
