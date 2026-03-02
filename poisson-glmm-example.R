library(nimble)
library(tidyverse)

## --- small simulated dataset ---
set.seed(1)
G <- 20
m <- 10
N <- G * m
group <- rep(1:G, each = m)
x <- rnorm(N)

beta0_true <- -0.5
beta1_true <-  0.8
sigma_b_true <- 0.7
b_true <- rnorm(G, 0, sigma_b_true)

eta <- beta0_true + beta1_true * x + b_true[group]
y <- rpois(N, lambda = exp(eta))

## --- specify model to fit ---
code <- nimbleCode({
  
  # fixed effects specification
  for (j in 1:N) {
    y[j] ~ dpois(lambda[j])
    log(lambda[j]) <- beta0 + beta1 * x[j] + b[group[j]]
  }
  
  # random effects specification
  for (i in 1:G) {
    b[i] ~ dnorm(0, sd = sigma_b)
  }
  
  # priors on coefficients
  beta0 ~ dnorm(0, sd = 10)
  beta1 ~ dnorm(0, sd = 10)
  
  # half-normal prior for sigma_b via |t|
  t ~ dnorm(0, sd = 1)
  sigma_b <- abs(t)
})

# model inputs
constants <- list(N = N, G = G, group = group, x = x)
data <- list(y = y)

# initialization for mcmc
inits <- function() list(beta0 = 0, beta1 = 0, b = rep(0, G), t = 1)

## --- build + compile nimble model ---
m <- nimbleModel(code, constants = constants, data = data, inits = inits())
cm <- compileNimble(m)

## --- configure MCMC ---

# setup
conf <- configureMCMC(m, monitors = c("beta0", "beta1", "sigma_b"))

# also monitor random effects
conf$addMonitors('b')
conf$setThin(thin = 1)

# see proposal samplers (defaults to random walk)
conf$printSamplers()

# build + compile
mcmc <- buildMCMC(conf)
cmcmc <- compileNimble(mcmc, project = m, resetFunctions = T)

## --- run MCMC ---
samps <- runMCMC(cmcmc, 
                 niter = 4000, 
                 nburnin = 500, 
                 nchains = 2, 
                 setSeed = TRUE)

# posterior means for model parameters from first chain
colMeans(samps[[1]][, c("beta0", "beta1", "sigma_b")])

# draws for random effects from first chain
colMeans(samps[[1]][, paste0('b[', 1:20, ']')])

# example trace plots for first chain
plot(samps[[1]][, "beta1"], type = "l", xlab = "iteration (post-burnin)", ylab = "beta1")

# pool chains
draws <- do.call(rbind, samps)  

# posteriors
hist(draws[, "beta0"],  breaks = 40, freq = FALSE, main = "beta0",  xlab = "")
hist(draws[, "beta1"],  breaks = 40, freq = FALSE, main = "beta1",  xlab = "")
hist(draws[, "sigma_b"],breaks = 40, freq = FALSE, main = "sigma_b",xlab = "")

# posterior means of coefficients (excluding random effects)
apply(draws[, paste0('beta', 0:1)], 2, mean)

# credible intervals of coefficients (excluding random effects)
lwr <- apply(draws[, paste0('beta', 0:1)], 2, function(.x) quantile(.x, probs = 0.025))
upr <- apply(draws[, paste0('beta', 0:1)], 2, function(.x) quantile(.x, probs = 0.975))
rbind(lwr = lwr, upr = upr)

# posterior means for groupwise intercepts (beta0 + b[j])
ints <- apply(draws[, paste0('b[', 1:20, ']')], 2, mean) + 
  mean(draws[, 'beta0'])

# compare fit with data
beta0_hat  <- mean(draws[, "beta0"])
beta1_hat  <- mean(draws[, "beta1"])
b_hat      <- apply(draws[, paste0('b[', 1:20, ']')], 2, mean) |> unname()
lambda_hat <- exp(beta0_hat + beta1_hat * x + b_hat[group])
lambda_bar <- tapply(lambda_hat, group, mean)
y_bar      <- tapply(y, group, mean)

plot(y_bar, lambda_bar, pch = 19,
     xlab = "Observed group mean",
     ylab = "Fitted group mean")
abline(0, 1, lty = 2)

# estimated factors by which group rates deviate from population rate
exp(draws[, paste0('b[', 1:20, ']')]) |> colMeans() |> unname()

# ground truth
exp(b_true)

## --- application ---

# shot attempt count data
data("nba_nuggets_shots", package = "ISAR")
df_pg <- nba_nuggets_shots |>
  filter(isShotAttempted) |>
  mutate(home = as.integer(slugTeamHome == "DEN")) |>
  group_by(idGame, idPlayer, namePlayer) |>
  summarize(
    y = n(),
    home = first(home),
    mean_dist = mean(distanceShot, na.rm = TRUE),
    .groups = "drop"
  )
head(df_pg)

# Shot Attempts ~ Pois(lambda)

# fit a poisson glmm with... 
# fixed effects: beta_1 -- home (at home vs. away), beta_2 -- mean_distance (average distance of shots attempted)
# random effect: beta_est -- player (use idPlayer)
# response: y (shot attempt count per game)


y      <- df_pg$y
dist   <- df_pg$mean_dist
home   <- df_pg$home
player <- df_pg$idPlayer

player_fac <- factor(df_pg$idPlayer)
player     <- as.integer(player_fac)
G          <- nlevels(player_fac)
N          <- length(y)

code <- nimbleCode({
  
  # fixed effects specification
  for (j in 1:N) {
    y[j] ~ dpois(lambda[j])
    log(lambda[j]) <- beta0 + beta_dist * dist[j] + beta_home * home[j] + b[player[j]]
  }
  
  # random effects specification
  for (i in 1:G) {
    b[i] ~ dnorm(0, sd = sigma_b)
  }
  
  # priors on coefficients
  beta0 ~ dnorm(0, sd = 10)
  beta_dist ~ dnorm(0, sd = 10)
  beta_home ~ dnorm(0, sd = 10)
  
  # half-normal prior for sigma_b via |t|
  t ~ dnorm(0, sd = 1)
  sigma_b <- abs(t)
})

constants <- list(N = N, G = G, dist = dist, home = home, player = player)
data_list <- list(y = y)

inits <- function() list(
  beta0 = 0, beta_dist = 0, beta_home = 0,
  b = rep(0, G),
  t = 1
)

m <- nimbleModel(code, constants = constants, data = data_list, inits = inits())
cm <- compileNimble(m)

conf <- configureMCMC(m, monitors = c("beta0", "beta_dist", "beta_home", "sigma_b", "b"))
mcmc <- buildMCMC(conf)
cmcmc <- compileNimble(mcmc, project = m, resetFunctions = TRUE)

samps <- runMCMC(
  cmcmc,
  niter = 10000,
  nburnin = 500,
  nchains = 2,
  setSeed = TRUE
)

colMeans(samps[[1]][, c("beta0", "beta_home", "beta_dist", "sigma_b")])

# draws for random effects from first chain
colMeans(samps[[1]][, paste0('b[', 1:nlevels(player_fac), ']')])

# example trace plots for first chain
plot(samps[[1]][, "beta_home"], type = "l", xlab = "iteration (post-burnin)", ylab = "beta_home")
plot(samps[[1]][, "beta_dist"], type = "l", xlab = "iteration (post-burnin)", ylab = "beta_dist")

# pool chains
draws <- do.call(rbind, samps)  

# posteriors
hist(draws[, "beta0"],  breaks = 40, freq = FALSE, main = "beta0",  xlab = "")
hist(draws[, "beta_home"],  breaks = 40, freq = FALSE, main = "beta_home",  xlab = "")
hist(draws[, "beta_dist"],  breaks = 40, freq = FALSE, main = "beta_dist",  xlab = "")
hist(draws[, "sigma_b"],breaks = 40, freq = FALSE, main = "sigma_b",xlab = "")

# posterior means of coefficients (excluding random effects)
apply(draws[, c("beta0", "beta_home", "beta_dist")], 2, mean)

# credible intervals of coefficients (excluding random effects)
lwr <- apply(draws[, c("beta0", "beta_home", "beta_dist")], 2, function(.x) quantile(.x, probs = 0.025))
upr <- apply(draws[, c("beta0", "beta_home", "beta_dist")], 2, function(.x) quantile(.x, probs = 0.975))
rbind(lwr = lwr, upr = upr)

# posterior means for groupwise intercepts (beta0 + b[j])
ints <- apply(draws[, paste0('b[', 1:86, ']')], 2, mean) + 
  mean(draws[, 'beta0'])

hist(ints)
