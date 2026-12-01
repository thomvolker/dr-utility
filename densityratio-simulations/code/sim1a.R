
###############################################################################
## sim1a.R containing code to run simulation 1a
###############################################################################

# R-script accompanying the paper "A density ratio framework for evaluating the
# utility of synthetic data"
# 21-11-2026
# Thom Benjamin Volker

###############################################################################
## Simulations
###############################################################################

set.seed(123)

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
           MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")

nclust <- parallel::detectCores()
cl <- parallel::makeCluster(if (nclust > 25) nclust - 10 else 16)
parallel::clusterSetRNGStream(cl, 123)

mod_levels <- c("laplace", "lognormal", "t", "normal")
mod_labels <- c("Laplace", "Log-normal", "italic(t)", "Normal")

# parameters
nobs  <- nsyn <- 250
mu    <- 1
sigma <- sqrt(2)

sim_dat <- function(model, n, mu, sigma) {
  switch(model,
         laplace = rlaplace(n, mu, sigma),
         lognormal = rlnorm(n,
                            log(mu^2 / sqrt(mu^2 + sigma^2)),
                            sqrt(log(1 + sigma^2 / mu^2))),
         t = rt(n, 2 / (1 - 1/sigma^2)) + mu,
         normal = rnorm(n, mu, sigma))
}

# Simulate data
sims <- expand_grid(model = mod_levels, sim = 1:nsim) |>
  mutate(obs = map(model, ~sim_dat(.x, nobs, mu, sigma)),
         syn = map(obs, ~rnorm(nsyn, mean(.x), sd(.x))))

# Create evaluation data for plotting
x_eval <- seq(-3, 5, length.out = 1600)

sims$r <- map2(sims$obs, sims$syn, list) |>
  pbapply::pblapply(\(p) densityratio::ulsif(p[[1]], p[[2]], progressbar = FALSE), cl = cl)

parallel::stopCluster(cl)

sims <- sims |> 
  mutate(
    summary = map(r, ~summary(.x, test = FALSE, parallel = FALSE)),
    model = factor(model, levels = mod_levels, labels = mod_labels), 
    xpreds = list(x_eval),
    ypreds = map2(r, xpreds, \(r, x) predict(r, newdata = x))
  )

# True density ratios
true_r <- function(model, x, mu, sigma) {
  switch(model,
         laplace = dratio_lap_norm(x, mu, sigma),
         lognormal = dratio_lnorm_norm(x, mu, sigma),
         t = dratio_t_norm(x, mu, sigma),
         normal = dratio_norm_norm(x, mu, sigma)
         )
}

# True density ratio data for plotting
true_ratio <- data.frame(model = c("laplace", "lognormal", "t", "normal")) |>
  mutate(xpreds = list(x_eval),
         ypreds = map2(model, xpreds, ~true_r(.x, .y, mu, sigma)),
         model  = factor(model, levels = mod_levels, labels = mod_labels))

sims <- sims |>
  mutate(rknn = map2(obs, syn, ~knn_ratio(.x, .y, floor(sqrt(length(.x))))))

save(list = c("sims", "true_ratio"),
        file = "results/sim1a.RData")
