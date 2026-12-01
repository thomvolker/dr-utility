
################################################################################
## Data generation functions
################################################################################

set.seed(12345)

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
           MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")

nclust <- parallel::detectCores()
cl <- parallel::makeCluster(if (nclust > 25) nclust - 10 else 18)
parallel::clusterSetRNGStream(cl, 12345)

gen_real <- function(n, P, rho = 0.5) {
  
  if (P < 3) stop("P must be at least 4")
  Pnonlin <- ifelse(P > 5, 5, 1)
  Plin    <- P - Pnonlin
  
  Xlin  <- matrix(rnorm(n*Plin), n) %*% chol(rho + (1-rho) * diag(Plin))
  Xpoly <- sapply(1:Pnonlin, function(i) {
    Xi <- Xlin[,i]^{i+1}
    Xi + rnorm(n, 0, sd(Xi))
  })
  cbind(Xlin, Xpoly) |> unname()
}

gen_syn1 <- function(nsyn, obs) {
  
  P <- ncol(obs)
  means <- colMeans(obs)
  vars  <- diag(diag(var(obs)))
  
  matrix(rnorm(nsyn*P), nsyn) %*% chol(vars) + matrix(means, nsyn, P, byrow = TRUE)
}

gen_syn2 <- function(nsyn, obs) {
  
  P <- ncol(obs)
  means <- colMeans(obs)
  vars <- var(obs)
  
  matrix(rnorm(nsyn*P), nsyn) %*% chol(vars) + matrix(means, nsyn, P, byrow = TRUE)
}

gen_syn3 <- function(nsyn, obs) {
  
  P         <- ncol(obs)
  Pnonlin   <- ifelse(P > 5, 5, 1)
  Plin      <- P - Pnonlin
  means_lin <- colMeans(obs[,1:Plin])
  vars_lin  <- var(obs[,1:Plin])
  
  Xlin <- matrix(rnorm(nsyn*Plin), nsyn) %*% chol(vars_lin) + matrix(means_lin, nsyn, Plin, byrow = TRUE)
  Xpoly <- sapply(1:Pnonlin, function(i) {
    fit <- lm(obs[,Plin + i] ~ I(obs[,i]^{i+1}))
    cbind(1, Xlin[,i]^{i+1}) %*% coef(fit) + rnorm(nsyn, 0, sd(fit$residuals))
  })
  
  cbind(Xlin, Xpoly) |> unname()
}

################################################################################
## Evaluation functions
################################################################################

rel_pearson <- function(real, syn1, syn2, syn3, a = 0, sigma_quantile = NULL, lambda = NULL) { # nsigma and nlambda here are set to rulsif defaults
  std_means <- colMeans(real)
  std_sds  <- apply(real, 2, sd)
  real_std <- scale(real, center = std_means, scale = std_sds)

  sapply(list(syn1, syn2, syn3), \(syn) {
    R <- densityratio::rulsif(
      real_std,
      scale(syn, std_means, std_sds),
      scale = NULL,
      a = a,
      sigma_quantile = sigma_quantile,
      lambda = lambda,
      progressbar = FALSE
    )
    summary(R)$PE
  }) |> 
    t() |>
    as.data.frame() |>
    purrr::set_names(c("syn1", "syn2", "syn3"))
}

ukl <- function(real, syn1, syn2, syn3) {
  std_means <- colMeans(real)
  std_sds  <- apply(real, 2, sd)
  real_std <- scale(real, center = std_means, scale = std_sds)
  
  sapply(list(syn1, syn2, syn3), \(syn) {
    R <- densityratio::kliep(
      real_std,
      scale(syn, std_means, std_sds),
      scale = NULL,
      progressbar = FALSE
    )
    summary(R)$UKL
  }) |> 
    t() |>
    as.data.frame() |>
    purrr::set_names(c("syn1", "syn2", "syn3"))
}

mmd <- function(real, syn1, syn2, syn3) {
  std_means <- colMeans(real)
  std_sds  <- apply(real, 2, sd)
  real_std <- scale(real, center = std_means, scale = std_sds)
  sapply(list(syn1, syn2, syn3), \(syn) {
    kernlab::kmmd(
      real_std, 
      scale(syn, std_means, std_sds)
    )@mmdstats[2]
  }) |>
    t() |>
    as.data.frame() |>
    purrr::set_names(c("syn1", "syn2", "syn3"))
  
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
    purrr::set_names(c("syn1", "syn2", "syn3"))
}

spmse_logit <- function(real, syn1, syn2, syn3, maxorder = 1) {
  
  if (ncol(real)*(ncol(real) + 1)/2 + 1 > nrow(real) & maxorder == 1) {
    return(data.frame(syn1 = NA, syn2 = NA, syn3 = NA))
  }
  sapply(list(syn1, syn2, syn3), \(syn) {
    f <- paste0("~.")
    if (maxorder >= 1) f <- paste0(f, "^", maxorder+1)
    X <- model.matrix(as.formula(f), data = as.data.frame(rbind(syn, real)))
    y <- rep(c(1, 0), c(nrow(syn), nrow(real)))
    N <- nrow(real) + nrow(syn)
    probsyn <- nrow(syn)/N
    fit <- fastglm::fastglm(X, y, family = binomial())
    Epmse <- (fit$rank-1) * (1-probsyn)^2 * probsyn / N
    mean((fit$fitted.values - probsyn)^2) / Epmse
  }) |>
    t() |>
    as.data.frame() |>
    purrr::set_names(c("syn1", "syn2", "syn3"))
}

kl <- function(real, syn1, syn2, syn3, k) {
  
  realmu <- colMeans(real)
  realsd <- apply(real, 2, sd)
  real_std <- scale(real, center = realmu, scale = realsd)
  
  sapply(list(syn1, syn2, syn3), \(syn) {
    kldest::kld_est_nn(real_std, scale(syn, realmu, realsd), k = k)
  }) |>
    t() |>
    as.data.frame() |>
    purrr::set_names(c("syn1", "syn2", "syn3"))
}

################################################################################
## Synthetic data evaluation
################################################################################

set.seed(123)

N <- c(100, 1000, 2000)
P <- c(5, 25, 50)

parallel::clusterExport(cl, c(
  "rel_pearson", "ukl", "mmd", "spmse_cart", "spmse_logit", "kl"
))

out <- expand_grid(
  sim = 1:nsim,
  N = N,
  P = P
)

out <- out |>
  mutate(
    Xreal = map2(N, P, ~gen_real(.x, .y)),
    Xsyn1 = map2(Xreal, N, ~gen_syn1(.y, .x)),
    Xsyn2 = map2(Xreal, N, ~gen_syn2(.y, .x)),
    Xsyn3 = map2(Xreal, N, ~gen_syn3(.y, .x))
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


saveRDS(subset(out, select = -c(Xreal, Xsyn1, Xsyn2, Xsyn3)), "results/sim2.rds")

