library(tidyverse)
library(rstan)
library(MASS)
library(bayesplot)

# Read data
tag_derived <- read_csv("data/MarEcoTel_SMRT_Dataset99.csv")
pam_derived <- read_csv("data/VocalPeriod_GooseBeaked_Oregon.csv") |> 
  mutate(across(c(`End time`, `Start time`), lubridate::mdy_hms),
         click_dur_sec = as.numeric(`End time` - `Start time`, unit = "secs")) |> 
  # remove everything shorter than 6.5 minutes (half the biological minimum)
  filter(click_dur_sec >= 6.5 * 60)

# Compare distributions
p <- rbind(
  tag_derived |> 
    transmute(source = "tag", click_dur_sec),
  pam_derived |> 
    transmute(source = "pam", click_dur_sec)
) |> 
  ggplot(aes(x = click_dur_sec, color = source)) +
  geom_density(linewidth = 1.2) +
  theme_bw()
p

rbind(
  tag_derived |> 
    transmute(source = "tag", click_dur_sec),
  pam_derived |> 
    transmute(source = "pam", click_dur_sec)
) |> 
  ggplot(aes(x = click_dur_sec, color = source)) +
  stat_ecdf(linewidth = 1.2) +
  theme_bw()

# Does Weibull fit vocal period in the tag data better than Gamma?
weibull_fit <- fitdistr(tag_derived$click_dur_sec, "weibull")
gamma_fit <- fitdistr(tag_derived$click_dur_sec, "gamma")

p +
  stat_function(fun = \(x) dweibull(x, 
                                    shape = weibull_fit$estimate["shape"], 
                                    scale = weibull_fit$estimate["scale"]),
                color = "purple") +
  stat_function(fun = \(x) dgamma(x, 
                                  shape = gamma_fit$estimate["shape"], 
                                  rate = gamma_fit$estimate["rate"]),
                color = "forestgreen")
# Weibull is the better option

# Fit model to data
stan_data <- list(
  N_o = nrow(pam_derived),
  t_o = pam_derived$click_dur_sec,
  t_o_cdf = rank(pam_derived$click_dur_sec) / nrow(pam_derived),
  shape = weibull_fit$estimate["shape"],
  scale = weibull_fit$estimate["scale"]
)

vocalperiod_fit <- stan(
  file = "vocal_period.stan",
  data = stan_data,
  chains = 4,
  iter = 2000,
  warmup = 1000,
  seed = 123,
  cores = 4
)

posterior <- rstan::extract(vocalperiod_fit)

t_o       <- pam_derived$click_dur_sec
t_a_known <- tag_derived$click_dur_sec

n_draws  <- 500
draw_idx <- sample(length(posterior$beta_0), n_draws)

mcmc_trace(posterior::as_draws(vocalperiod_fit),
           pars = c("beta_0", "beta_1", "phi_precision", "gamma"))
mcmc_dens(posterior::as_draws(vocalperiod_fit),
          pars = c("beta_0", "beta_1", "phi_precision", "gamma"))

# --- 1. t_o vs estimated phi ---
phi_df <- tibble(
  t_o    = t_o,
  phi    = colMeans(posterior$phi_est),
  phi_lo = apply(posterior$phi_est, 2, quantile, 0.025),
  phi_hi = apply(posterior$phi_est, 2, quantile, 0.975)
)

ggplot(phi_df, aes(x = t_o)) +
  geom_point(aes(y = phi), color = "steelblue", size = 1.5, alpha = 0.6) +
  geom_errorbar(aes(ymin = phi_lo, ymax = phi_hi),
                color = "steelblue", alpha = 0.3, width = 0) +
  labs(title    = "Observed t_o vs estimated phi",
       subtitle = "Points = posterior mean, bars = 95% CI",
       x = "Observed duration t_o (s)", y = "Estimated phi") +
  theme_minimal()


# --- 2. t_o vs estimated t_a ---
ta_df <- tibble(
  t_o    = t_o,
  t_a    = colMeans(posterior$t_a_est),
  t_a_lo = apply(posterior$t_a_est, 2, quantile, 0.025),
  t_a_hi = apply(posterior$t_a_est, 2, quantile, 0.975)
)

ggplot(ta_df, aes(x = t_o)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray60") +
  geom_point(aes(y = t_a), color = "coral", size = 1.5, alpha = 0.6) +
  geom_errorbar(aes(ymin = t_a_lo, ymax = t_a_hi),
                color = "coral", alpha = 0.3, width = 0) +
  labs(title    = "Observed t_o vs estimated t_a",
       subtitle = "Dashed line = t_a equals t_o. Points above line = truncation",
       x = "Observed duration t_o (s)", y = "Estimated true duration t_a (s)") +
  theme_minimal()


# --- 3. Estimated t_a density vs tag-derived density ---
# Draw samples of t_a from posterior
t_a_posterior_draws <- map_dfr(draw_idx, ~tibble(
  t_a  = posterior$t_a_est[.x, ],
  draw = .x
))

ggplot() +
  geom_density(aes(x = t_a, group = draw),
               t_a_posterior_draws,
               color = alpha("coral", 0.05),
               linewidth = 0.3) +
  geom_density(data = tibble(t_a = t_a_known),
               aes(x = t_a),
               color = "black", linewidth = 1) +
  labs(title    = "Estimated t_a density vs tag-derived density",
       subtitle = "Coral = posterior draws of t_a, black = empirical tag distribution",
       x = "Vocal period (s)", y = "Density") +
  theme_minimal()

# --- 4. Estimated t_a CDF vs tag CDF ---
# Weibull CDF from tag-derived shape and scale
t_seq <- seq(0, max(colMeans(posterior$t_a_est)) * 1.2, length.out = 500)

weibull_cdf_df <- tibble(
  t   = t_seq,
  cdf = pweibull(t_seq, shape = weibull_fit$estimate["shape"],
                 scale = weibull_fit$estimate["scale"]),
  source = "Tag-derived Weibull"
)

# Empirical CDF of estimated t_a across posterior draws
t_a_ecdf_draws <- map(draw_idx, ~{
  ecdf_fn <- ecdf(posterior$t_a_est[.x, ])
  ecdf_fn(t_seq)
}) |>
  do.call(rbind, args = _)

ta_cdf_df <- tibble(
  t      = t_seq,
  cdf    = colMeans(t_a_ecdf_draws),
  cdf_lo = apply(t_a_ecdf_draws, 2, quantile, 0.025),
  cdf_hi = apply(t_a_ecdf_draws, 2, quantile, 0.975),
  source = "Estimated t_a"
)

ggplot() +
  geom_ribbon(data = ta_cdf_df,
              aes(x = t, ymin = cdf_lo, ymax = cdf_hi),
              fill = "coral", alpha = 0.3) +
  geom_line(data = ta_cdf_df,
            aes(x = t, y = cdf, color = source),
            linewidth = 1) +
  geom_line(data = weibull_cdf_df,
            aes(x = t, y = cdf, color = source),
            linewidth = 1) +
  scale_color_manual(values = c("Tag-derived Weibull" = "black",
                                "Estimated t_a"       = "coral")) +
  labs(title    = "CDF of tag-derived Weibull vs estimated t_a",
       subtitle = "Ribbon = 95% posterior CI of estimated t_a CDF",
       x = "Vocal period (s)", y = "Cumulative probability",
       color = NULL) +
  theme_minimal()
