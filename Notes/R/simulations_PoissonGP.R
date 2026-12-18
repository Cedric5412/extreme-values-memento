library(tidyverse)

set.seed(123)

#--------------------------------------------------
# 1. True parameters
#--------------------------------------------------

u <- 50        # threshold
r_u <- 5       # exceedance rate (per year)
sigma_u <- 20  # scale parameter of GP distribution
gamma <- 0.2   # shape parameter of GP distribution
m <- 40        # 40 years of observations

B <- 1000      # number of repetitions for simulation

# Return periods for which to estimate return levels 
T <- c(2, 5, 10, 20, 50, 100, 200, 500)

#--------------------------------------------------
# 2. Negative log-likelihood of GP
#--------------------------------------------------

neg.l2_sigma_gamma <- function(par, yj){
  
  sig_u <- par[1]
  gam <- par[2]
  k <- length(yj)
  
  # Check parameter constraints
  if(sig_u <= 0){
    return(Inf)
  }
  
  if(any(1 + gam * yj / sig_u <= 0)){
    return(Inf)
  }
  
  # Exponential limiting case
  if(abs(gam) < 1e-8){
    return(k * log(sig_u) + sum(yj) / sig_u)
  }
  
  # Negative log-likelihood
  k * log(sig_u) +
    (1 + 1/gam) * sum(log1p(gam * yj / sig_u))
}


#--------------------------------------------------
# 3. Maximum likelihood estimation
#--------------------------------------------------

find_mle <- function(yj){
  
  optim(
    par = c(mean(yj), 0.1), # start values for sigma_u and gamma
    fn = neg.l2_sigma_gamma,
    yj = yj,
    method = "Nelder-Mead"
  )
}


#--------------------------------------------------
# 4. Return level function
#--------------------------------------------------

return_level <- function(T, u, r_u, sig_u, gam){
  
  if(sig_u <= 0 || r_u <= 0){
    stop("Scale and exceedance rate must be positive.")
  }
  
  if(any(T <= 1)){
    stop("Return periods must be greater than 1.")
  }
  
  T_min <- 1 / (1 - exp(-r_u))
  
  if(any(T < T_min)){
    stop("Some return levels fall below the threshold.")
  }
  
  a <- -log(1 - 1/T) / r_u
  
  if(abs(gam) < 1e-8){
    z_T <- u - sig_u * log(a)
  } else {
    z_T <- u + (sig_u / gam) * (a^(-gam) - 1)
  }
  
  return(z_T)
}


#--------------------------------------------------
# 5. Simulation with repetitions
#--------------------------------------------------

# Matrices to store results
estimates <- matrix(NA, nrow = B, ncol = 3)
colnames(estimates) <- c("Rate", "Scale", "Shape")

rl_estimates <- matrix(NA, nrow = B, ncol = length(T))
colnames(rl_estimates) <- T

for(b in 1:B){
  
  # Simulate the number of exceedances
  k <- rpois(1, m * r_u)
  
  if(k == 0) next
  
  # Simulate GP excesses
  U <- runif(k)
  Y <- (sigma_u / gamma) * (U^(-gamma) - 1)
  
  # Estimate parameters
  r_hat <- k / m
  fit <- find_mle(Y)
  
  # Skip unsuccessful optimizations
  if(fit$convergence != 0) next
  
  sig_hat <- fit$par[1]
  gam_hat <- fit$par[2]
  
  # Store parameter estimates
  estimates[b, ] <- c(r_hat, sig_hat, gam_hat)
  
  # Store estimated return levels
  rl_estimates[b, ] <- return_level(
    T, u, r_hat, sig_hat, gam_hat
  )
}

# Number of successful repetitions
sum(complete.cases(estimates))


#--------------------------------------------------
# 6. Summary of parameter estimates
#--------------------------------------------------

true_par <- c(r_u, sigma_u, gamma)

par_summary <- data.frame(
  Parameter = c("Rate", "Scale", "Shape"),
  True = true_par,
  Mean = colMeans(estimates, na.rm = TRUE),
  SD = apply(estimates, 2, sd, na.rm = TRUE)
)

par_summary$Bias <- par_summary$Mean - par_summary$True

print(par_summary)


#--------------------------------------------------
# 7. Sampling distributions of parameter estimates
#--------------------------------------------------

par_df <- as.data.frame(estimates) %>%
  pivot_longer(
    cols = everything(),
    names_to = "Parameter",
    values_to = "Estimate"
  )

true_df <- data.frame(
  Parameter = c("Rate", "Scale", "Shape"),
  True = true_par
)

p_par <- ggplot(par_df, aes(x = Estimate)) +
  geom_histogram(bins = 30,
                 fill = "grey90",
                 colour = "grey50",
                 na.rm = TRUE) +
  geom_vline(data = true_df,
             aes(xintercept = True),
             colour = "red4",
             linetype = "dashed",
             linewidth = 1) +
  facet_wrap(~Parameter, scales = "free") +
  labs(
    title = "",
    x = "Estimated parameter",
    y = "Frequency"
  ) +
  theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank())

p_par

ggsave("../Plots/GP_parameter_estimates.pdf",
       plot = p_par,
       width = 10,
       height = 4,
       units = "in")


#--------------------------------------------------
# 8. Summary of estimated return levels
#--------------------------------------------------

z_true <- return_level(T, u, r_u, sigma_u, gamma)

results <- data.frame(
  T = T,
  True = z_true,
  Estimated = colMeans(rl_estimates, na.rm = TRUE),
  Lower = apply(rl_estimates, 2, quantile,
                0.025, na.rm = TRUE),
  Upper = apply(rl_estimates, 2, quantile,
                0.975, na.rm = TRUE)
)

print(results)


#--------------------------------------------------
# 9. Plot the return levels
#--------------------------------------------------

p_rl <- ggplot(results, aes(x = T)) +
  geom_ribbon(aes(ymin = Lower, ymax = Upper),
              fill = "grey80") +
  geom_line(aes(y = True, colour = "True"),
            linewidth = 1) +
  geom_line(aes(y = Estimated, colour = "Estimated"),
            linewidth = 1,
            linetype = "dashed") +
  geom_point(aes(y = True, colour = "True")) +
  geom_point(aes(y = Estimated, colour = "Estimated")) +
  scale_x_log10(breaks = T) +
  scale_colour_manual(
    values = c("True" = "navy",
               "Estimated" = "red4")
  ) +
  labs(
    title = "",
    x = "Return period (years)",
    y = "Return level (mm)",
    colour = NULL
  ) +
  theme_bw(base_size = 13) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank()
  )

p_rl

ggsave("../Plots/GP_return_levels_simulation.pdf",
       plot = p_rl,
       width = 8,
       height = 5,
       units = "in")