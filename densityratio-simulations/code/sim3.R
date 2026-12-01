
################################################################################
## Data generation functions
################################################################################

set.seed(123456)

# True probs

truth <- list(
  p_g1 = t(c(3/4, 1/4)),
  p_g2 = rbind(c(2/3, 1/4, 1/24, 1/24), c(1/3, 1/3, 1/9, 2/9)),
  p_g3 = rbind(1:12, 12:1) / sum(1:12),
  mu = seq(-1, 1, length.out = 12) %x% t(seq(1, -1, length.out = 5)),
  L = lapply(list(A = 0.5 + 0.5 * diag(5), B = 0.6 + 0.4 * diag(5)), chol)
)

draw_cat <- function(g, P) {
  out <- integer(length(g))
  for (l in seq_len(nrow(P))) out[g == l] <- sample.int(ncol(P), sum(g == l), TRUE, P[l,])
  out
}

name_levels <- function(g, k) {
  factor(LETTERS[g], levels = LETTERS[seq_len(k)])
}

gen_conditional_gaussians <- function(N, par) {
  g1 <- sample.int(2, N, TRUE, par$p_g1)
  g2 <- draw_cat(g1, par$p_g2)
  g3 <- draw_cat(g1, par$p_g3)
  Z <- matrix(rnorm(N*ncol(par$mu)), N)
  X <- par$mu[g3, ] + (g1 == 1) * (Z %*% par$L[[1]]) + 
    (g1 == 2) * (Z %*% par$L[[2]])
  colnames(X) <- paste0("x", 1:ncol(X))
  data.frame(
    g1 = name_levels(g1, ncol(par$p_g1)), 
    g2 = name_levels(g2, ncol(par$p_g2)),
    g3 = name_levels(g3, ncol(par$p_g3)),
    X
  )
}

fit_conditional_gaussians <- function(N, obs) {
  contvars <- sapply(obs, is.numeric)
  mu <- sapply(obs[, contvars], \(x) tapply(x, obs$g3, mean))
  R <- obs[, contvars] - mu[as.integer(obs$g3), ]
  list(
    p_g1 = t(prop.table(table(obs$g1))),
    p_g2 = prop.table(table(obs$g1, obs$g2), 1),
    p_g3 = prop.table(table(obs$g1, obs$g3), 1),
    mu = mu,
    L = lapply(split(R, obs$g1), \(r) chol(cov(r) * N / (N - nlevels(obs$g3))))
  )
}

cat_syn1 <- function(N, par) {
  d <- gen_conditional_gaussians(N, par)
  contvars <- sapply(d, is.numeric)
  d[, !contvars] <- lapply(d[,!contvars], sample)
  d
}

cat_syn2 <- function(N, par) {
  d <- gen_conditional_gaussians(N, par)
  contvars <- sapply(d, is.numeric)
  d[, !contvars] <- d[sample(N), !contvars]
  d
}

# checks
testthat::test_that("gaussian mixture model is correct", {
  
  obs <- gen_conditional_gaussians(10000000, truth)
  testthat::expect_lt(sum((prop.table(table(obs[,1])) - c(truth$p_g1))^2), 1e-6)
  testthat::expect_lt(sum((prop.table(table(obs[,2])) - c(truth$p_g1 %*% truth$p_g2))^2), 1e-6)
  testthat::expect_lt(sum((prop.table(table(obs[,1], obs[,2])) - c(truth$p_g1) * truth$p_g2)^2), 1e-6)
  testthat::expect_lt(sum((prop.table(table(obs[,3])) - c(truth$p_g1 %*% truth$p_g3))^2), 1e-6)
  
  joint_probs <- apply(c(truth$p_g1) * truth$p_g3, 2, \(x) x * truth$p_g2, simplify = FALSE) |>
    sapply(\(x) x, simplify = "array")
  testthat::expect_lt(sum((prop.table(table(obs[,1:3])) - joint_probs)^2), 1e-6)
  
  contvars <- sapply(obs, is.numeric)
  
  testthat::expect_true(
    all(abs(by(obs[,contvars], obs$g3, colMeans) |> sapply(\(x) x) - t(truth$mu)) < 1e-2)
  )
  
  Dcentered <- obs[,contvars] - truth$mu[as.integer(obs$g3), ]
  
  testthat::expect_lt(
    max(abs(var(Dcentered[obs$g1 == "A", ]) - crossprod(truth$L[[1]]))),
    1e-2
  )
  testthat::expect_lt(
    max(abs(var(Dcentered[obs$g1 == "B", ]) - crossprod(truth$L[[2]]))),
    1e-2
  )
})



rel_pearson <- function(real, syn1, syn2, syn3, a = 0, sigma_quantile = NULL, lambda = NULL) { # nsigma and nlambda here are set to rulsif defaults
  
  sapply(list(syn1, syn2, syn3), \(syn) {
    R <- densityratio::rulsif(
      real,
      syn,
      scale = "numerator",
      a = a,
      sigma_quantile = sigma_quantile, 
      lambda = lambda,
      progressbar = FALSE
    )
    summary(R)$PE
  }) |> 
    t() |>
    as.data.frame() |>
    setNames(c("syn1", "syn2", "syn3"))
}

ukl <- function(real, syn1, syn2, syn3) {
  
  sapply(list(syn1, syn2, syn3), \(syn) {
    R <- densityratio::kliep(
      real,
      syn,
      scale = "numerator",
      progressbar = FALSE
    )
    summary(R)$UKL
  }) |> 
    t() |>
    as.data.frame() |>
    setNames(c("syn1", "syn2", "syn3"))
}

mmd <- function(real, syn1, syn2, syn3) {
  
  contvars <- sapply(real, is.numeric)
  realmu <- colMeans(real[,contvars])
  realsd <- apply(real[,contvars], 2, sd)
  real[,contvars] <- scale(real[,contvars], center = realmu, scale = realsd)
  real <- model.matrix(~ . - 1, real, contrasts.arg = lapply(real[,!contvars, drop = FALSE], contrasts, contrasts = FALSE))
  
  sapply(list(syn1, syn2, syn3), \(syn) {
    syn[,contvars] <- scale(syn[,contvars], realmu, realsd)
    kernlab::kmmd(
      real, 
      model.matrix(~ . - 1, syn, contrasts.arg = lapply(syn[,!contvars, drop = FALSE], contrasts, contrasts = FALSE))
    )@mmdstats[2]
  }) |>
    t() |>
    as.data.frame() |>
    setNames(c("syn1", "syn2", "syn3"))
  
}

spmse_cart <- function(real, syn1, syn2, syn3, cp = 1e-3) {
  
  sapply(list(syn1, syn2, syn3), \(syn) {
    synthpop::utility.gen(
      as.data.frame(syn),
      as.data.frame(real),
      print.flag = FALSE,
      cp = cp
    )$S_pMSE
  }) |>
    t() |>
    as.data.frame() |>
    setNames(c("syn1", "syn2", "syn3"))
}

spmse_logit <- function(real, syn1, syn2, syn3, maxorder = 1) {
  
  if (ncol(real)*(ncol(real) + 1)/2 + 1 > nrow(real) + nrow(syn1) & maxorder > 0) {
    return(data.frame(syn1 = NA, syn2 = NA, syn3 = NA))
  }
  sapply(list(syn1, syn2, syn3), \(syn) {
    f <- paste0("~.")
    if (maxorder >= 1) f <- paste0(f, "^", maxorder+1)
    X <- model.matrix(as.formula(f), data = as.data.frame(rbind(syn, real)))
    if (ncol(X) > nrow(X)/2) return(NA)
    y <- rep(c(1, 0), c(nrow(syn), nrow(real)))
    N <- nrow(real) + nrow(syn)
    probsyn <- nrow(syn)/N
    fit <- fastglm::fastglm(X, y, family = binomial())
    Epmse <- (fit$rank-1) * (1-probsyn)^2 * probsyn / N
    mean((fit$fitted.values - probsyn)^2) / Epmse
  }) |>
    t() |>
    as.data.frame() |>
    setNames(c("syn1", "syn2", "syn3"))
}

kl <- function(real, syn1, syn2, syn3, k) {
  
  contvars <- sapply(real, is.numeric)
  realmu <- colMeans(real[,contvars])
  realsd <- apply(real[,contvars], 2, sd)
  real[,contvars] <- scale(real[,contvars], center = realmu, scale = realsd)
  real <- model.matrix(~ . - 1, real, contrasts.arg = lapply(real[,!contvars, drop = FALSE], contrasts, contrasts = FALSE))
  
  sapply(list(syn1, syn2, syn3), \(syn) {
    syn[,contvars] <- scale(syn[,contvars], realmu, realsd)
    kldest::kld_est_nn(
      real, 
      model.matrix(~ . - 1, syn, contrasts.arg = lapply(syn[,!contvars, drop = FALSE], contrasts, contrasts = FALSE)),
      k = k
    )
  }) |>
    t() |>
    as.data.frame() |>
    setNames(c("syn1", "syn2", "syn3"))
}

################################################################################
## Synthetic data evaluation
################################################################################

N <- c(100, 1000, 2000)

set.seed(123456)

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
           MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")

nclust <- parallel::detectCores()
cl <- parallel::makeCluster(if (nclust > 25) nclust - 10 else 18)
parallel::clusterSetRNGStream(cl, 123456)


parallel::clusterExport(cl, c(
  "rel_pearson", "ukl", "mmd", "spmse_cart", "spmse_logit", "kl"
))

out <- expand_grid(
  sim = 1:nsim,
  N = N
)

out <- out |>
  mutate(
    Xreal = map(N, ~gen_conditional_gaussians(.x, truth)),
    Xsyn1 = map2(Xreal, N, ~cat_syn1(.y, fit_conditional_gaussians(.y, .x))),
    Xsyn2 = map2(Xreal, N, ~cat_syn2(.y, fit_conditional_gaussians(.y, .x))),
    Xsyn3 = map2(Xreal, N, ~gen_conditional_gaussians(.y, fit_conditional_gaussians(.y, .x))) # true model with estimated parameters
  )

out$out <- pbapply(out, 1, \(row) {
  list(
    pe_opt = rel_pearson(row$Xreal, row$Xsyn1, row$Xsyn2, row$Xsyn3, a = 0),
    pe_base = rel_pearson(row$Xreal, row$Xsyn1, row$Xsyn2, row$Xsyn3, a = 0, sigma_quantile = 0.2, lambda = 1/nrow(row$Xreal)),
    rel_pe = rel_pearson(row$Xreal, row$Xsyn1, row$Xsyn2, row$Xsyn3, a = 0.2),
    kliep = ukl(row$Xreal, row$Xsyn1, row$Xsyn2, row$Xsyn3),
    mmd = mmd(row$Xreal, row$Xsyn1, row$Xsyn2, row$Xsyn3),
    spmse_cart = spmse_cart(row$Xreal, row$Xsyn1, row$Xsyn2, row$Xsyn3),
    spmse_cart_complex = spmse_cart(row$Xreal, row$Xsyn1, row$Xsyn2, row$Xsyn3, cp = 1e-6),
    spmse_logit = spmse_logit(row$Xreal, row$Xsyn1, row$Xsyn2, row$Xsyn3, maxorder = 0),
    spmse_logit_int = spmse_logit(row$Xreal, row$Xsyn1, row$Xsyn2, row$Xsyn3, maxorder = 1),
    kl1 = kl(row$Xreal, row$Xsyn1, row$Xsyn2, row$Xsyn3, k = 1),
    kln = kl(row$Xreal, row$Xsyn1, row$Xsyn2, row$Xsyn3, k = floor(sqrt(row$N)))
  )
}, cl = cl, simplify = FALSE)

parallel::stopCluster(cl)

saveRDS(subset(out, select = -c(Xreal, Xsyn1, Xsyn2, Xsyn3)), "results/sim3.rds")