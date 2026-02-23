data {
  int<lower=1> N;
  vector<lower=0>[N] t;
}

parameters {
  real<lower=0> shape;
  real<lower=0> scale;
}

model {
  shape ~ normal(4.2, 0.5);
  scale ~ normal(2030, 200);
  t ~ weibull(shape, scale);
}
