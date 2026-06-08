###############################################################################
##  ssm_lib.R  --  Spherical Scale Mixtures (SSM): core library (base R only)
##  Companion code for: "Spherical Scale Mixtures: Curvature-Aware, Robust
##  Inference on the Sphere", M. Arashi & A. Bekker.
##  Geometry of S^{D-1} subset R^D ; isotropic & anisotropic SSM.
###############################################################################

## ----------------------------------------------------------------------------
## 0.  Spherical geometry on S^{D-1}
## ----------------------------------------------------------------------------
clamp <- function(z) pmax(-1, pmin(1, z))

geo_dist <- function(x, mu) acos(clamp(sum(x * mu)))      # geodesic (arc-length)

log_map <- function(x, mu) {                              # T_mu S^{D-1}
  ip <- clamp(sum(x * mu)); th <- acos(ip)
  if (th < 1e-12) return(rep(0, length(mu)))
  u <- x - mu * ip
  nu <- sqrt(sum(u * u))
  if (nu < 1e-12) return(rep(0, length(mu)))              # antipode: ill-defined
  (th / nu) * u
}

exp_map <- function(v, mu) {                              # back to the sphere
  nv <- sqrt(sum(v * v))
  if (!is.finite(nv) || nv < 1e-12) return(mu / sqrt(sum(mu * mu)))
  mu * cos(nv) + (sin(nv) / nv) * v
}

## vectorized geodesic distances from every row of X to mu
geo_dist_mat <- function(X, mu) acos(clamp(as.vector(X %*% mu)))

## vectorized log-map: rows of X to tangent vectors at mu (n x D matrix)
log_map_mat <- function(X, mu) {
  ip <- clamp(as.vector(X %*% mu)); th <- acos(ip)
  U  <- X - outer(ip, mu)
  nu <- sqrt(rowSums(U * U))
  f  <- ifelse(th < 1e-12 | nu < 1e-12, 0, th / nu)
  f * U
}

tangent_basis <- function(mu) {                           # orthonormal basis of T_mu
  D <- length(mu)
  Q <- qr.Q(qr(cbind(mu, diag(D))))
  Q[, 2:D, drop = FALSE]
}

## ----------------------------------------------------------------------------
## 1.  Normalisation constant of the isotropic spherical normal on S^{D-1}
##         Z_D(lambda) = A_{D-2} * int_0^pi exp(-lambda t^2 /2) sin^{D-2}(t) dt
## ----------------------------------------------------------------------------
A_sphere <- function(d) 2 * pi^((d + 1) / 2) / gamma((d + 1) / 2)   # area of S^d

Z_iso <- function(lambda, D) {
  Adm2 <- A_sphere(D - 2)
  if (lambda <= 1) {
    f <- function(t) exp(-lambda / 2 * t^2) * sin(t)^(D - 2)
    return(Adm2 * integrate(f, 0, pi, rel.tol = 1e-11, subdivisions = 400L)$value)
  }
  ## substitution s = sqrt(lambda) * t keeps the Gaussian core well-resolved
  sl <- sqrt(lambda)
  g  <- function(s) exp(-s^2 / 2) * (sin(s / sl))^(D - 2)
  Adm2 * (1 / sl) * integrate(g, 0, pi * sl, rel.tol = 1e-11,
                              subdivisions = 600L)$value
}

## fast spline interpolant of log Z_iso over a log-lambda grid (for a fixed D)
make_logZ <- function(D, lo = 1e-4, hi = 5e4, n = 600) {
  g  <- exp(seq(log(lo), log(hi), length.out = n))
  lz <- vapply(g, function(l) log(Z_iso(l, D)), numeric(1))
  sf <- splinefun(log(g), lz, method = "natural")
  list(logZ = function(l) sf(log(l)), lo = lo, hi = hi)
}

## high-concentration (Euclidean) surrogate:  Z_D(lambda) ~ (2 pi / lambda)^{(D-1)/2}
Z_hc <- function(lambda, D) (2 * pi / lambda)^((D - 1) / 2)

## ----------------------------------------------------------------------------
## 2.  Spherical (Frechet) variance of the isotropic spherical normal
##         v_D(lambda) = E[ d(X,mu)^2 ] = E[ theta^2 ]
## ----------------------------------------------------------------------------
sph_var <- function(lambda, D) {
  if (lambda <= 1) {
    num <- integrate(function(t) t^2 * exp(-lambda / 2 * t^2) * sin(t)^(D - 2),
                     0, pi, rel.tol = 1e-10)$value
    den <- integrate(function(t)        exp(-lambda / 2 * t^2) * sin(t)^(D - 2),
                     0, pi, rel.tol = 1e-10)$value
    return(num / den)
  }
  sl  <- sqrt(lambda)
  num <- integrate(function(s) s^2 * exp(-s^2 / 2) * (sin(s / sl))^(D - 2),
                   0, pi * sl, rel.tol = 1e-10, subdivisions = 600L)$value
  den <- integrate(function(s)       exp(-s^2 / 2) * (sin(s / sl))^(D - 2),
                   0, pi * sl, rel.tol = 1e-10, subdivisions = 600L)$value
  (1 / lambda) * num / den
}
## invert v_D(.) to obtain the spherical-normal concentration MLE
lambda_from_var <- function(v, D) {
  vmax <- sph_var(1e-4, D)            # spread as lambda -> 0 (most diffuse)
  vmin <- sph_var(5e4, D)            # spread at the largest tabulated lambda
  if (v >= vmax) return(1e-4)
  if (v <= vmin) return(5e4)
  uniroot(function(l) sph_var(l, D) - v, lower = 1e-4, upper = 5e4,
          tol = 1e-8)$root
}

## ----------------------------------------------------------------------------
## 3.  Isotropic spherical-t density  (Gamma(nu/2,nu/2) mixing of concentration)
##     value is the density wrt the Riemannian volume measure as a fn of theta
## ----------------------------------------------------------------------------
ssm_t_dens <- function(theta, lambda, D, nu, logZ = NULL) {
  if (is.null(logZ)) logZ <- make_logZ(D)$logZ
  integrand <- function(w)
    dgamma(w, nu / 2, nu / 2) * exp(-w * lambda * theta^2 / 2 - logZ(w * lambda))
  integrate(integrand, 0, Inf, rel.tol = 1e-8, subdivisions = 300L)$value
}
## spherical variance of the spherical-t  (E_W[v_D(W lambda)])
sph_var_t <- function(lambda, D, nu, M = 4000) {
  w <- rgamma(M, nu / 2, nu / 2)
  mean(vapply(w, function(ww) sph_var(ww * lambda, D), numeric(1)))
}

## cached radial log-density of the isotropic spherical-t as a function of theta
## (the density depends on x only through theta = d(x,mu); precompute once)
make_logft <- function(lambda, D, nu, logZ = NULL, ng = 300) {
  if (is.null(logZ)) logZ <- make_logZ(D)$logZ
  tg <- seq(0, pi, length.out = ng)
  lf <- vapply(tg, function(t)
    log(max(ssm_t_dens(t, lambda, D, nu, logZ), 1e-300)), numeric(1))
  sf <- splinefun(tg, lf, method = "natural")
  function(theta) sf(pmin(pi, pmax(0, theta)))
}

## ----------------------------------------------------------------------------
## 4.  Sampling
## ----------------------------------------------------------------------------
## isotropic spherical normal, concentration c (=lambda), via rejection (Alg.3)
rSN_iso <- function(n, mu, c, D = length(mu)) {
  B <- tangent_basis(mu); p <- D - 1
  s2 <- 1 / (c + (D - 2) / pi)               # proposal variance per coord
  out <- matrix(0, n, D); got <- 0
  while (got < n) {
    z  <- rnorm(p, 0, sqrt(s2)); nz <- sqrt(sum(z * z))
    if (nz > pi) next
    lr <- -0.5 * c * nz^2 + (D - 2) * log(sin(nz) / nz) +
           0.5 * (c + (D - 2) / pi) * nz^2
    if (log(runif(1)) <= lr) { got <- got + 1; out[got, ] <- exp_map(B %*% z, mu) }
  }
  out
}
## isotropic spherical-t:  draw W ~ Gamma, then SN(mu, W lambda)
rSSM_t <- function(n, mu, lambda, nu, D = length(mu)) {
  w <- rgamma(n, nu / 2, nu / 2)
  t(vapply(seq_len(n), function(i) rSN_iso(1, mu, w[i] * lambda, D)[1, ],
           numeric(D)))
}

## ----------------------------------------------------------------------------
## 5.  Location estimators
## ----------------------------------------------------------------------------
## extrinsic (von Mises-Fisher) mean
mean_vMF <- function(X) { m <- colMeans(X); m / sqrt(sum(m * m)) }

## weighted intrinsic (Frechet/Karcher) mean -- unit weights => spherical-normal MLE
mean_frechet <- function(X, w = rep(1, nrow(X)), mu0 = NULL,
                         tol = 1e-10, maxit = 200) {
  if (is.null(mu0)) mu0 <- mean_vMF(X)
  mu <- mu0; sw <- sum(w)
  if (!is.finite(sw) || sw < 1e-12) return(mu)
  for (it in seq_len(maxit)) {
    L  <- log_map_mat(X, mu)
    g  <- colSums(w * L) / sw
    if (any(!is.finite(g))) break
    mu <- exp_map(g, mu)
    if (sqrt(sum(g * g)) < tol) break
  }
  mu
}

## ----------------------------------------------------------------------------
## 6.  Spherical-t MLE by EM  (isotropic).  Returns mu, lambda, weights, nu, ll
##     E-step weights use the high-concentration surrogate (Thm: O(1/lambda));
##     set exact=TRUE for quadrature weights.
## ----------------------------------------------------------------------------
em_ssm_t <- function(X, nu = 4, D = ncol(X), tol = 1e-7, maxit = 300,
                     exact = FALSE, logZ = NULL) {
  if (exact && is.null(logZ)) logZ <- make_logZ(D)$logZ
  n   <- nrow(X); p <- D - 1
  mu  <- mean_vMF(X)
  th  <- geo_dist_mat(X, mu)
  lam <- lambda_from_var(mean(th^2), D)
  ll_old <- -Inf
  for (it in seq_len(maxit)) {
    ## E-step ---------------------------------------------------------------
    if (exact) {
      w <- vapply(th, function(t) {
        f0 <- function(x) dgamma(x, nu/2, nu/2) *
                exp(-x*lam*t^2/2 - logZ(x*lam))
        f1 <- function(x) x * f0(x)
        integrate(f1,0,Inf,rel.tol=1e-7)$value /
        integrate(f0,0,Inf,rel.tol=1e-7)$value
      }, numeric(1))
    } else {
      w <- (nu + p) / (nu + lam * th^2)
    }
    ## M-step ---------------------------------------------------------------
    mu  <- mean_frechet(X, w = w, mu0 = mu)
    th  <- geo_dist_mat(X, mu)
    lam <- n * p / sum(w * th^2)
    ## monitor approximate observed log-likelihood --------------------------
    ll <- sum(log(pmax(vapply(th, ssm_t_dens, numeric(1),
                              lambda = lam, D = D, nu = nu,
                              logZ = if (exact) logZ else NULL), 1e-300)))
    if (is.finite(ll) && abs(ll - ll_old) < tol * (abs(ll_old) + 1)) {
      ll_old <- ll; break }
    ll_old <- ll
  }
  list(mu = mu, lambda = lam, w = w, nu = nu, ll = ll_old, iter = it)
}

## spherical-normal MLE (isotropic): Frechet mean + matched concentration
mle_sn <- function(X, D = ncol(X)) {
  mu <- mean_frechet(X)
  th <- geo_dist_mat(X, mu)
  lam <- lambda_from_var(mean(th^2), D)
  list(mu = mu, lambda = lam, theta = th)
}

## ----------------------------------------------------------------------------
## 7.  Influence-function curves (location), scaled to the unit tangent dir.
##     SN  : psi_SN(theta)  = theta                (monotone, capped at pi)
##     SSMt: psi_t(theta)   = (nu+p) theta/(nu+lambda theta^2)   (redescending)
## ----------------------------------------------------------------------------
psi_sn  <- function(theta) theta
psi_t   <- function(theta, lambda, nu, p) (nu + p) * theta / (nu + lambda * theta^2)

## ----------------------------------------------------------------------------
## 8.  Mixture models on the sphere (isotropic components) via EM
##     family = "ssm_t" or "vmf"; optional uniform background component.
## ----------------------------------------------------------------------------
dvmf_log <- function(X, mu, kappa, D = ncol(X)) {
  ## log von Mises-Fisher density on S^{D-1}
  lc <- (D/2 - 1) * log(kappa) - (D/2) * log(2*pi) -
        log(besselI(kappa, D/2 - 1, expon.scaled = TRUE)) - kappa
  as.vector(lc + kappa * (X %*% mu))
}
kappa_vMF <- function(Rbar, D) {                      # Banerjee et al. (2005)
  k <- Rbar * (D - Rbar^2) / (1 - Rbar^2)
  for (i in 1:5) {                                    # 2 Newton refinements
    Ad <- besselI(k, D/2, expon.scaled=TRUE) / besselI(k, D/2 - 1, expon.scaled=TRUE)
    k  <- k - (Ad - Rbar) / (1 - Ad^2 - (D - 1)/k * Ad)
  }
  max(k, 1e-3)
}
dssm_t_log <- function(X, mu, lambda, nu, D = ncol(X), logZ = NULL,
                       logft = NULL) {
  th <- geo_dist_mat(X, mu)
  if (!is.null(logft)) return(logft(th))
  log(pmax(vapply(th, ssm_t_dens, numeric(1),
                  lambda = lambda, D = D, nu = nu, logZ = logZ), 1e-300))
}

mix_em <- function(X, K, family = c("ssm_t","vmf"), nu = 4, uniform = FALSE,
                   D = ncol(X), maxit = 200, tol = 1e-6, nstart = 4, seed = 1) {
  family <- match.arg(family); n <- nrow(X)
  logZ <- if (family == "ssm_t") make_logZ(D)$logZ else NULL
  Kc <- K + uniform; logU <- -log(A_sphere(D - 1))
  best <- NULL
  for (st in seq_len(nstart)) {
    set.seed(seed + st)
    mu  <- X[sample(n, K), , drop = FALSE]
    par <- rep(if (family == "ssm_t") 20 else 20, K)   # concentration init
    pi_ <- rep(1 / Kc, Kc)
    ll_old <- -Inf
    for (it in seq_len(maxit)) {
      ## responsibilities --------------------------------------------------
      logd <- matrix(0, n, Kc)
      for (k in 1:K)
        logd[, k] <- if (family == "ssm_t") {
          lft <- make_logft(par[k], D, nu, logZ)
          dssm_t_log(X, mu[k, ], par[k], nu, D, logft = lft)
        } else dvmf_log(X, mu[k, ], par[k], D)
      if (uniform) logd[, Kc] <- logU
      logr <- sweep(logd, 2, log(pi_), "+")
      m    <- apply(logr, 1, max)
      lse  <- m + log(rowSums(exp(logr - m)))
      R    <- exp(logr - lse)
      ll   <- sum(lse)
      ## updates -----------------------------------------------------------
      pi_  <- colMeans(R)
      for (k in 1:K) {
        rk <- R[, k]; sk <- sum(rk)
        if (sk < 1e-8) next
        if (family == "ssm_t") {
          fit <- em_ssm_t_weighted(X, rk, nu, D)        # weighted component
          mu[k, ] <- fit$mu; par[k] <- fit$lambda
        } else {
          mbar <- colSums(rk * X) / sk
          Rb   <- min(sqrt(sum(mbar*mbar)), 1 - 1e-7)
          mu[k, ] <- mbar / sqrt(sum(mbar*mbar)); par[k] <- kappa_vMF(Rb, D)
        }
      }
      if (abs(ll - ll_old) < tol * (abs(ll_old) + 1)) break
      ll_old <- ll
    }
    npar <- K * (D - 1) + K + (Kc - 1)        # means + concentrations + weights
    aic  <- -2 * ll + 2 * npar
    bic  <- -2 * ll + log(n) * npar
    if (is.null(best) || ll > best$ll)
      best <- list(mu = mu, par = par, pi = pi_, R = R, ll = ll,
                   AIC = aic, BIC = bic, K = K, family = family)
  }
  best
}

## one weighted spherical-t component fit (few EM sweeps; fixed nu)
em_ssm_t_weighted <- function(X, r, nu, D = ncol(X), maxit = 40) {
  p <- D - 1; sk <- sum(r)
  if (!is.finite(sk) || sk < 1e-6)
    return(list(mu = mean_vMF(X), lambda = 1))
  mu <- { mb <- colSums(r * X) / sk; mb / sqrt(sum(mb*mb)) }
  th <- geo_dist_mat(X, mu)
  lam <- lambda_from_var(sum(r * th^2) / sk, D)
  for (it in seq_len(maxit)) {
    w  <- (nu + p) / (nu + lam * th^2)
    rw <- r * w
    mu <- mean_frechet(X, w = rw, mu0 = mu)
    th <- geo_dist_mat(X, mu)
    lam <- min((p * sk) / sum(rw * th^2), 5e4)
  }
  list(mu = mu, lambda = lam)
}

###############################################################################
##  end of ssm_lib.R
###############################################################################
