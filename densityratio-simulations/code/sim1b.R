
###############################################################################
## sim1b.R containing code to run simulation 1b
###############################################################################

# R-script accompanying the paper "A density ratio framework for evaluating the
# utility of synthetic data"
# 24-04-2024
# Thom Benjamin Volker

set.seed(1234)

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
           MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")

nclust <- parallel::detectCores()
cl <- parallel::makeCluster(if (nclust > 25) nclust - 5 else 16)
parallel::clusterSetRNGStream(cl, 1234)

###############################################################################
## Simulations
###############################################################################

# parameters
mu    <- 1
sigma <- sqrt(2)
mixing_probs <- (4:0)/4

parallel::clusterExport(cl, "mixing_probs")

# Simulate data
sims <- expand_grid(
  sim = 1:nsim,
  model = c("laplace", "lognormal", "t", "normal"),
  n = c(250, 500)
)

sim_dat <- function(model, n, mu, sigma, prob) {
  g <- rbinom(n, 1, prob)
  switch(model,
         laplace = rlaplace(n, mu, sigma),
         lognormal = rlnorm(n,
                            log(mu^2 / sqrt(mu^2 + sigma^2)),
                            sqrt(log(1 + sigma^2 / mu^2))),
         t = rt(n, 2 / (1 - 1/sigma^2)) + mu,
         normal = rnorm(n, mu, sigma)) * (1-g) + g * rnorm(n, mu, sigma)
}

sims <- sims |>
  mutate(
    obs = map2(model, n, \(mod, nobs) sim_dat(mod, nobs, mu, sigma, 0)),
    syns = map2(model, n, \(model, nsyn) lapply(mixing_probs, \(p) sim_dat(model, nsyn, mu, sigma, p)))
  )

sims$out <- map2(sims$obs, sims$syns, list) |>
  pbapply::pblapply(\(d) {
    sapply(d[[2]], \(s) {
      c(PE_opt = summary(densityratio::rulsif(d[[1]], s, a = 0, progressbar = FALSE))$PE,
        PE_ce = summary(densityratio::rulsif(d[[1]], s, a = 0, ncenters = 100))$PE,
        PE_base = summary(densityratio::rulsif(d[[1]], s, a = 0, sigma_quantile = 0.2, lambda = 1/length(s)))$PE,
        rel02_PE = summary(densityratio::rulsif(d[[1]], s, a = 0.2, progressbar = FALSE))$PE,
        rel05_PE = summary(densityratio::rulsif(d[[1]], s, a = 0.5, progressbar = FALSE))$PE,
        kliep_opt = summary(densityratio::kliep(d[[1]], s, progressbar = FALSE))$UKL,
        kliep_base = summary(densityratio::kliep(d[[1]], s, sigma_quantile = 0.2, cv = FALSE, progressbar = FALSE))$UKL,
        knn = kldest::kld_est_nn(d[[1]], s, k = floor(sqrt(length(d[[1]])))),
        mmd = kernlab::kmmd(as.matrix(d[[1]]), as.matrix(s))@mmdstats[2],
        spmse = synthpop::utility.tab(data.frame(x = s), data.frame(x = d[[1]]), compare.synorig = FALSE, vars = "x")$S_pMSE
      )}) |> t() |> data.frame(mixing_prob = mixing_probs)
}, cl = cl)

parallel::stopCluster(cl)

saveRDS(sims, file = "results/sim1b.RDS")

