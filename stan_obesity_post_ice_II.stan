data {
  int<lower=1> K;
  int<lower=1> J;
  int<lower=0> N;
  vector[J] x[N];
  vector[K] y[N];
  int<lower=0, upper=1> W[N];
  int<lower=0> num_discont;
  int discont_index[num_discont];
  int Z[N];

  int numMissPer0[K];
  int numMissPer1[K];
  vector[K] priorMiss;

  int<lower=1, upper=K> t_indiv[N];
  int<lower=0> num_discontonly;
  int<lower=0> num_discontonly_c;
  int discontonly_index[num_discontonly];
  int discontonly_index_c[num_discontonly_c];

  vector[K] t_grid;  // visit weeks e.g. 4,8,...,72

 // real<lower=0, upper=1> k_0;
 // real<lower=0, upper=1> k_1;
}

parameters {
  // matrix[K, J] beta; // (currently not used)
  cholesky_factor_corr[K] L;
  vector<lower=0>[K] tau;
  vector[K] alpha0;
  vector[K] alpha1;
  real  k_0;
  real<lower=0, upper=1> k_1;
  simplex[K] propMisPer0;
  simplex[K] propMisPer1;
 // logit-scale parameters
 // real theta_k0;
 // real theta_k1;
}

transformed parameters {
  cov_matrix[K] Sigma;
  Sigma = quad_form_diag(L * L', tau);
// map to [0,1]
// real<lower=0, upper=1> k_0 = inv_logit(theta_k0);
// real<lower=0, upper=1> k_1 = inv_logit(theta_k1);
}

model {
  // Priors
  L   ~ lkj_corr_cholesky(2);
  tau ~ cauchy(0, 2);

  alpha0 ~ normal(0, 100);
  alpha1 ~ normal(0, 100);

  k_0 ~ normal(1, 1);          // fairly flat on immediate carryover
  k_1 ~ beta(1, 1);         // INFORMATIVE prior ~0.98/week
// Weakly-informative logit-normal priors 
 // theta_k0 ~ normal(0, 2.5);
 // theta_k1 ~ normal(0, 2.5);

  propMisPer0 ~ dirichlet(priorMiss);
  propMisPer1 ~ dirichlet(priorMiss);

  // Pre-ICE likelihood
  for (n in 1:N) {
    int t_n = t_indiv[n];
    vector[t_n] mu_pre =
      W[n] * alpha1[1:t_n] +
      (1 - W[n]) * alpha0[1:t_n];

    matrix[t_n, t_n] Sigma_pre = Sigma[1:t_n, 1:t_n];

    y[n][1:t_n] ~ multi_normal(mu_pre, Sigma_pre);
  }

  // Post-ICE likelihood for treated discontinuers with observed post data
  for (z in 1:num_discontonly) {
    int n = discontonly_index[z];
    int t_n = t_indiv[n];
    int post_n = K - t_n;

    if (post_n > 0) {

      // Partition covariance
      matrix[t_n, t_n]      Sigma_11 = Sigma[1:t_n, 1:t_n];
      matrix[post_n, t_n]   Sigma_21 = Sigma[(t_n + 1):K, 1:t_n];
      matrix[t_n, post_n]   Sigma_12 = transpose(Sigma_21);
      matrix[post_n, post_n] Sigma_22 = Sigma[(t_n + 1):K, (t_n + 1):K];

      matrix[t_n, t_n] Sigma_11_inv = inverse(Sigma_11);
      matrix[post_n, post_n] Sigma_post = Sigma_22 - Sigma_21 * Sigma_11_inv * Sigma_12;
      matrix[post_n, t_n] beta_t = Sigma_21 * Sigma_11_inv;

      // per-week decay of retained effect
      vector[post_n] decay;
      for (j in 1:post_n) {
        real delta_weeks = t_grid[t_n + j] - t_grid[t_n];
        decay[j] = pow(k_1, delta_weeks); // weekly retention
      }

      // retained fraction of treatment effect at discontinuation
      vector[post_n] mu_diff = k_0 * decay * (alpha1[t_n] - alpha0[t_n]);


      // post-ICE conditional mean:
      //  - conditional expectation based on pre-ICE residuals
      //  - plus control-trajectory mean for future times
      //  - plus faded treatment benefit
      vector[post_n] mu_post = (beta_t * (y[n][1:t_n] - alpha1[1:t_n])) + mu_diff + 0;
    
      y[n][(t_n + 1):K] ~ multi_normal(mu_post, Sigma_post);
    }
  }


 // Post-ICE likelihood for non-treated discontinuers with observed post data
  for (z in 1:num_discontonly_c) {
    int n = discontonly_index_c[z];
    int t_n = t_indiv[n];
   int post_n = K - t_n;

   if (post_n > 0) {

      // Partition covariance
      matrix[t_n, t_n]      Sigma_11 = Sigma[1:t_n, 1:t_n];
      matrix[post_n, t_n]   Sigma_21 = Sigma[(t_n + 1):K, 1:t_n];
     matrix[t_n, post_n]   Sigma_12 = transpose(Sigma_21);
     matrix[post_n, post_n] Sigma_22 = Sigma[(t_n + 1):K, (t_n + 1):K];

      matrix[t_n, t_n] Sigma_11_inv = inverse(Sigma_11);
     matrix[post_n, post_n] Sigma_post = Sigma_22 - Sigma_21 * Sigma_11_inv * Sigma_12;
     matrix[post_n, t_n] beta_t = Sigma_21 * Sigma_11_inv;

     vector[post_n] mu_post = (beta_t * (y[n][1:t_n] - alpha0[1:t_n])) + 0 ;
      y[n][(t_n + 1):K] ~ multi_normal(mu_post, Sigma_post);
    }
  }

  // Missingness model
  numMissPer0 ~ multinomial(propMisPer0);
  numMissPer1 ~ multinomial(propMisPer1);
}

generated quantities {
  real MAR  = alpha1[K] - alpha0[K];
  real J2R  = propMisPer1[K] * (alpha1[K] - alpha0[K]);
  real CIR  = sum( propMisPer1 .* (alpha1 - alpha0) );

  // causal_J2R: weighted maintained effect to final visit
  real causal_J2R;
  causal_J2R = propMisPer1[K] * (alpha1[K] - alpha0[K]);

   for (t in 1:(K-1)) {
    real delta_weeks = t_grid[K] - t_grid[t];
    real decay = pow(k_1, delta_weeks);
    causal_J2R += (k_0 * decay * propMisPer1[t] * (alpha1[t] - alpha0[t])) - (propMisPer1[t]*alpha0[K]);
  }
}
