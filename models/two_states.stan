data {
  int<lower=1> n_occasions;
  int<lower=1> MS;
  array[MS] int<lower=1> FR;
  int<lower=1> M;
  array[MS, n_occasions] int<lower=1, upper=3> ys;
}

transformed data {
  int n_states = 4;
  vector[3] alpha = rep_vector(1.0, 3);
}

parameters {
  vector<lower=0, upper=1>[2] p;
  vector<lower=0, upper=1>[2] psi;
  vector<lower=0, upper=1>[2] phi;
  array[n_occasions - 1] simplex[3] gamma;
}

transformed parameters {
  array[n_occasions - 1, n_states, n_states] real<lower=0, upper=1> omega;
  array[n_occasions - 1, n_states, 3]        real<lower=0, upper=1> rho;
  vector[MS] log_lik;
  
  for (t in 1:(n_occasions - 1)) {
    
    // from state 1: not-yet-entered
    omega[t,1,1] = gamma[t][1];
    omega[t,1,2] = gamma[t][2];
    omega[t,1,3] = gamma[t][3];
    omega[t,1,4] = 0.0;
    
    // from state 2: alive A
    omega[t,2,1] = 0.0;
    omega[t,2,2] = phi[1] * (1.0 - psi[1]);
    omega[t,2,3] = phi[1] * psi[1];
    omega[t,2,4] = 1.0 - phi[1];
    
    // from state 3: alive B
    omega[t,3,1] = 0.0;
    omega[t,3,2] = phi[2] * psi[2];
    omega[t,3,3] = phi[2] * (1.0 - psi[2]);
    omega[t,3,4] = 1.0 - phi[2];
    
    // from state 4: dead
    omega[t,4,1] = 0.0;
    omega[t,4,2] = 0.0;
    omega[t,4,3] = 0.0;
    omega[t,4,4] = 1.0;
    
    // observation matrix
    rho[t,1,1] = 0.0;       rho[t,1,2] = 0.0;    rho[t,1,3] = 1.0;
    rho[t,2,1] = p[1];      rho[t,2,2] = 0.0;    rho[t,2,3] = 1.0 - p[1];
    rho[t,3,1] = 0.0;       rho[t,3,2] = p[2];   rho[t,3,3] = 1.0 - p[2];
    rho[t,4,1] = 0.0;       rho[t,4,2] = 0.0;    rho[t,4,3] = 1.0;
  }
  
  // Forward algorithm (log-scale)
  for (i in 1:MS) {
    array[n_occasions, n_states] real log_zeta;
    
    log_zeta[1,1] = 0.0;
    for (s in 2:n_states)
      log_zeta[1,s] = negative_infinity();
    
    for (t in 2:n_occasions) {
      for (s in 1:n_states) {
        vector[n_states] lp;
        for (s_prev in 1:n_states)
          lp[s_prev] = log_zeta[t-1, s_prev]
        + log(omega[t-1, s_prev, s] + 1e-300)
        + log(rho[t-1, s, ys[i,t]] + 1e-300);
        log_zeta[t,s] = log_sum_exp(lp);
      }
    }
    
    // log(lik[i]) used both in model block and for LOO
    log_lik[i] = log_sum_exp(log_zeta[n_occasions]);
  }
}

model {
  p   ~ beta(1, 1);
  psi ~ beta(1, 1);
  phi ~ beta(1, 1);
  
  for (t in 1:(n_occasions - 1))
    gamma[t] ~ dirichlet(alpha);
  
  // binomial with FR[i] trials all "succeeding" with prob lik[i]
  for (i in 1:MS)
    target += FR[i] * log_lik[i];  // log(lik[i]^FR[i]) = FR[i] * log_lik[i]
}

generated quantities {
  vector[n_occasions - 1] qgamma;
  array[2, n_occasions - 1] real c;
  array[2, n_occasions - 1] real b;
  array[2, n_occasions - 1] real B;
  array[2, n_occasions - 1] real N;
  vector[n_occasions - 1]   N_both;
  vector[n_occasions - 2]   lambda;
  real pi_entry;
  real Nsuper;
  
  // prob of not entering before t
  qgamma[1] = 1.0;
  for (t in 2:(n_occasions - 1))
    qgamma[t] = qgamma[t-1] * gamma[t-1][1];
  
  // unconditional entry probs
  for (s in 1:2)
    for (t in 1:(n_occasions - 1))
      c[s,t] = gamma[t][s+1] * qgamma[t];
  
  {
    real pi_sum = 0.0;
    for (s in 1:2)
      for (t in 1:(n_occasions - 1))
        pi_sum += c[s,t];
        pi_entry = pi_sum;
  }
  
  for (s in 1:2)
    for (t in 1:(n_occasions - 1)) {
      b[s,t] = c[s,t] / pi_entry;
      B[s,t] = c[s,t] * M;
    }
  
  N[1,1] = B[1,1];
  N[2,1] = B[2,1];
  
  for (t in 2:(n_occasions - 1)) {
    N[1,t] = B[1,t] + phi[1] * (N[1,t-1] * (1.0 - psi[1]) + N[2,t-1] * psi[2]);
    N[2,t] = B[2,t] + phi[2] * (N[2,t-1] * (1.0 - psi[2]) + N[1,t-1] * psi[1]);
  }
  
  for (t in 1:(n_occasions - 1))
    N_both[t] = N[1,t] + N[2,t];
  
  for (t in 1:(n_occasions - 2))
    lambda[t] = N_both[t+1] / N_both[t];
  
  {
    real s = 0.0;
    for (loc in 1:2)
      for (t in 1:(n_occasions - 1))
        s += B[loc,t];
        Nsuper = s;
  }
}