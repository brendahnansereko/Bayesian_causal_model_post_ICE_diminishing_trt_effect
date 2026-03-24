data {
  int<lower=1> K; // Number of time points
  int<lower=1> J; // Number of covariates
  int<lower=0> N; // Number of units
  vector[J] x[N]; // Covariates
  vector[K] y[N]; // Outcome matrix
  int<lower=0, upper=1> W[N]; // Treatment indicator
  int<lower=0> num_discont; // Number of discontinuators
  int discont_index[num_discont]; // Indices of discontinuators
  int Z[N]; // Group indicator
  int numMissPer0[K]; // Missing counts for group 0
  int numMissPer1[K]; // Missing counts for group 1
  vector[K] priorMiss; // Prior for missingness
  int<lower=1, upper=K> t_indiv[N]; // Individual discontinuation times
  int<lower=0> num_discontonly; // Number of discontinuities only no missing
  int<lower=0> num_discontonly_c; // Number of discontinuities only no missing
  int discontonly_index[num_discontonly]; // discontinuities only no missing
  int discontonly_index_c[num_discontonly_c]; // discontinuities only no missing
  vector[K] t_grid;  // visit weeks e.g. 4,8,...,72
//  real<lower=0, upper=1> k_0;
}


parameters {
  matrix[K, J] beta; // Covariate effects
  cholesky_factor_corr[K] L; // Cholesky factor of correlation
  vector<lower=0>[K] tau; // Scale
  vector[K] alpha0; // Control group mean
  vector[K] alpha1; // Treated group mean
 // real k_0 = 1; 
//  real k_1 = 1; 
  real d_0; 
  real d_1;  
  //  real theta_k1;
  simplex[K] propMisPer0;
  simplex[K] propMisPer1;
}


transformed parameters {
  cov_matrix[K] Sigma;
  Sigma = quad_form_diag(L * L', tau); // Full covariance
 // real k_0 = 1;
  //  real<lower=0, upper=1> k_1 = inv_logit(theta_k1);

}

model {
  // Priors
  to_vector(beta) ~ normal(0, 100);
  alpha0 ~ normal(0, 100);
  alpha1 ~ normal(0, 100);
  d_0 ~ normal(0, 1);
  d_1 ~ normal(0, 1); 
 // theta_k1 ~ normal(1, 1);    
  propMisPer0 ~ dirichlet(priorMiss);
  propMisPer1 ~ dirichlet(priorMiss);

  tau ~ normal(0, 2);         // or half-normal: normal(0,2) with <lower=0>

  // Model for non-discontinuators
  for (n in 1:N) {
  int t_n = t_indiv[n] ;
    vector[t_n] mu_pre = W[n] * alpha1[1:t_n] + (1 - W[n]) * alpha0[1:t_n];
    matrix[t_n, t_n] Sigma_pre = Sigma[1:t_n, 1:t_n];
    y[n][1:t_n] ~ multi_normal(mu_pre, Sigma_pre);
  }

// Model for discontinuators (treated / active)
for (z in 1:num_discontonly) {
  int n = discontonly_index[z];
  int t_n = t_indiv[n];
  int post_n = K - t_n;

  if (post_n > 0) {
    // Covariance submatrices
    matrix[t_n, t_n] Sigma_11 = Sigma[1:t_n, 1:t_n];
    matrix[post_n, t_n] Sigma_21 = Sigma[(t_n + 1):K, 1:t_n];
    matrix[t_n, post_n] Sigma_12 = transpose(Sigma_21);
    matrix[post_n, post_n] Sigma_22 = Sigma[(t_n + 1):K, (t_n + 1):K];
    matrix[t_n, t_n] Sigma_11_inv = inverse(Sigma_11);
    matrix[post_n, post_n] Sigma_post = Sigma_22 - Sigma_21 * Sigma_11_inv * Sigma_12;
    matrix[post_n, t_n] beta_t = Sigma_21 * Sigma_11_inv;

    // Conditional means (treated)
    vector[post_n] mu_post = (beta_t * (y[n][1:t_n] - alpha1[1:t_n]))
                            + d_1
                            + alpha1[(t_n + 1):K];

    y[n][(t_n + 1):K] ~ multi_normal(mu_post, Sigma_post);
  }
  // else: t_n == K -> nothing to impute / no post-period to model
}

// Model for discontinuators (control)
for (z in 1:num_discontonly_c) {
  int n = discontonly_index_c[z];
  int t_n = t_indiv[n];
  int post_n = K - t_n;

  if (post_n > 0) {
    // Covariance submatrices
    matrix[t_n, t_n] Sigma_11 = Sigma[1:t_n, 1:t_n];
    matrix[post_n, t_n] Sigma_21 = Sigma[(t_n + 1):K, 1:t_n];
    matrix[t_n, post_n] Sigma_12 = transpose(Sigma_21);
    matrix[post_n, post_n] Sigma_22 = Sigma[(t_n + 1):K, (t_n + 1):K];
    matrix[t_n, t_n] Sigma_11_inv = inverse(Sigma_11);
    matrix[post_n, post_n] Sigma_post = Sigma_22 - Sigma_21 * Sigma_11_inv * Sigma_12;
    matrix[post_n, t_n] beta_t = Sigma_21 * Sigma_11_inv;

    // Conditional means (control)
    vector[post_n] mu_post = (beta_t * (y[n][1:t_n] - alpha0[1:t_n]))
                            + d_0
                            + alpha0[(t_n + 1):K];

    y[n][(t_n + 1):K] ~ multi_normal(mu_post, Sigma_post);
  }
}

  // Missingness model
  numMissPer0 ~ multinomial(propMisPer0);
  numMissPer1 ~ multinomial(propMisPer1);
}

generated quantities {
  real MAR = alpha1[K] - alpha0[K];
  real J2R = propMisPer1[K] * (alpha1[K] - alpha0[K]);
  real CIR = sum(propMisPer1 .* (alpha1 - alpha0));

  real causal_J2R;
  causal_J2R = propMisPer1[K] * (alpha1[K] - alpha0[K]); // last time point contribution

  // Loop over earlier time points
 // for (t in 1:(K-1)) {
  //  int exp_k1 = K - t; // exponent for k_1
 //   causal_J2R += k_0 * propMisPer1[t] * pow(k_1, exp_k1) * (alpha1[t] - alpha0[t]);
  //}

  // Add first time point contribution if needed (matching R formula)
  //causal_J2R += propMisPer1[1] * (alpha1[K] - alpha0[K]); // analogous to prop_true[1] * (muT[6] - muC[6])
}


