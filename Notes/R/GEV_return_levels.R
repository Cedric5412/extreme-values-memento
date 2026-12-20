library(tidyverse)

gev_quantile <- function(mu, sig, gam, y_p){

    if(gam != 0){
        z_p <- mu - (sig/gam) * (1 - y_p^(-gam))
    } else {
        z_p <- mu - sig * log(y_p)
    }

    return(z_p)
}

mu <- 0
sig <- 1
gam <- c(-0.2, 0, 0.2)

p <- seq(0.001, 0.999, length.out = 1000)

y_p <- -log(1 - p)
xx <- - log(y_p)

# Calculate quantiles
z1 <- gev_quantile(mu, sig, gam[1], y_p)
z2 <- gev_quantile(mu, sig, gam[2], y_p)
z3 <- gev_quantile(mu, sig, gam[3], y_p)

# Prepare data
df <- data.frame(xx, z1, z2, z3)

# Plot
p_gev <- ggplot(df, aes(x = xx)) +
    geom_line(aes(y = z1, colour = "Weibull")) +
    geom_line(aes(y = z2, colour = "Gumbel")) +
    geom_line(aes(y = z3, colour = "Frechet")) +
    labs(
        title = "",
        x = expression(-log(y_p)),
        y = expression(F^{-1}(1-p)),
        colour = "Distribution"
    ) +
    theme_bw() +
    theme(panel.grid = element_blank())

p_gev

ggsave("../Plots/GEV_quantiles.pdf",
       plot = p_gev,
       width = 8,
       height = 5,
       units = "in")