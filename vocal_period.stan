data {
  int<lower=1> N_o;
  vector<lower=0>[N_o] t_o;
  vector<lower=0>[N_o] t_o_cdf;

  real<lower=0> shape;
  real<lower=0> scale;
}

parameters {
  real beta_0;              // intercept (logit scale)
  real<lower=0> beta_1;     // slope on CDF (positive: higher CDF -> higher phi_mean)

  real<lower=0> phi_precision;

  vector<lower=0, upper=1>[N_o] phi;
  
  real<lower=0, upper=1> gamma; // exponent on logistic
}

transformed parameters {
  vector<lower=0, upper=1>[N_o] phi_mean;
  vector<lower=0>[N_o] alpha_beta;
  vector<lower=0>[N_o] beta_beta;
  vector<lower=0>[N_o] t_a;

  for (i in 1:N_o) {

    // logistic regression: phi_mean = inv_logit(beta_0 + beta_1 * t_o_cdf)
    // t_o_cdf near 1 (large t_o) -> phi_mean near 1
    // t_o_cdf near 0 (small t_o) -> phi_mean near inv_logit(beta_0)
    phi_mean[i]   = inv_logit(beta_0 + beta_1 * pow(t_o_cdf[i], gamma));
    alpha_beta[i] = phi_mean[i] * phi_precision;
    beta_beta[i]  = (1 - phi_mean[i]) * phi_precision;
    t_a[i]        = t_o[i] / phi[i];
  }
}

model {
  // Priors
  beta_0 ~ normal(0, 2);
  beta_1 ~ normal(1, 5);
  phi_precision ~ gamma(20, 1);
  gamma ~ beta(5, 2);

  // Weibull likelihood from tag data only
  t_a ~ weibull(shape, scale);
}

generated quantities {
  vector[N_o] t_a_est      = t_a;
  vector[N_o] phi_est      = phi;
  vector[N_o] phi_mean_est = phi_mean;
}
