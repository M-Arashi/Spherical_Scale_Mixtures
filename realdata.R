###############################################################################
##                                                                           ##
##   realdata.R                                                              ##
##   Reproducible REAL-DATA analyses for the paper                          ##
##     "Spherical Scale Mixtures: Robust Directional Statistics             ##
##      Beyond the Spherical Normal"  (M. Arashi and A. Bekker)             ##
##                                                                           ##
##   SELF-CONTAINED: defines the estimation library (Part I), then runs the ##
##   two real-data analyses (Part II).  Base R + 'recommended' packages      ##
##   only for the core analysis.  No simulated data are used for estimation; ##
##   this script is independent of the companion script simulation.R.        ##
##                                                                           ##
##   Data (both genuine and public):                                         ##
##     RDA1  wind direction at Newark   -- nycflights13::weather (or CSV)     ##
##     RDA2  soil cation composition    -- carData::Soils       (or CSV)     ##
##   An optional South-African deployment section (NASA POWER, ISRIC         ##
##   SoilGrids) runs the identical pipeline on live data when online.        ##
##                                                                           ##
##   To run:  Rscript realdata.R                                            ##
##   Outputs: PDF figures in ./figures/ , CSV tables in ./tables/           ##
###############################################################################

###############################################################################
##                                                                           ##
##   PART I.  ESTIMATION LIBRARY FOR SPHERICAL SCALE MIXTURES               ##
##   (identical to the library in simulation.R)                            ##
##                                                                           ##
###############################################################################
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

###############################################################################
##                                                                           ##
##   PART II.  REAL-DATA ANALYSES                                           ##
##                                                                           ##
##   RDA1: hourly wind direction at Newark (EWR), a sample on the circle S^1 ##
##   RDA2: soil exchangeable-cation composition, a sample on the sphere S^2  ##
##                                                                           ##
##   Both data sets are GENUINE and fully reproducible from public R        ##
##   packages (see "obtain the data" below).  This script is independent of ##
##   simulation.R and uses no simulated data for estimation.                 ##
##                                                                           ##
##   Output: PDF figures in ./figures/ , CSV tables in ./tables/            ##
##   Approximate runtime: 3-6 minutes on a standard laptop.                  ##
###############################################################################

set.seed(20240517)
dir.create("figures", showWarnings = FALSE)
dir.create("tables",  showWarnings = FALSE)

## fast robust spherical-t fit + exact log-likelihood (cached radial spline) --
fit_t <- function(X, nu = 4, D = ncol(X), tol = 1e-9, maxit = 200) {
  n <- nrow(X); p <- D - 1
  mu <- mean_vMF(X); th <- geo_dist_mat(X, mu)
  lam <- min(lambda_from_var(mean(th^2), D), 5e4)
  for (it in seq_len(maxit)) {
    w <- (nu + p) / (nu + lam * th^2); muo <- mu; lamo <- lam
    mu <- mean_frechet(X, w = w, mu0 = mu); th <- geo_dist_mat(X, mu)
    lam <- min(n * p / sum(w * th^2), 5e4)
    if (geo_dist(mu, muo) < tol && abs(lam - lamo) < tol*(lamo+1)) break
  }
  list(mu = mu, lambda = lam, ll = sum(make_logft(lam, D, nu)(th)))
}
perms <- function(v){ if(length(v)==1) return(list(v)); o<-list()
  for(i in seq_along(v)) for(p in perms(v[-i])) o[[length(o)+1]]<-c(v[i],p); o }
best_match <- function(truth, pred, K){ best<-Inf; bp<-NULL
  for(p in perms(seq_len(K))){ mapr<-setNames(p,as.character(seq_len(K)))
    pr2<-mapr[as.character(pred)]; e<-mean(pr2!=truth); if(e<best){best<-e;bp<-pr2} }
  list(err=best, pred=bp) }
adj_rand <- function(a,b){ t<-table(a,b); ni<-rowSums(t); nj<-colSums(t); nn<-sum(t)
  idx<-sum(choose(t,2)); ei<-sum(choose(ni,2))*sum(choose(nj,2))/choose(nn,2)
  mx<-(sum(choose(ni,2))+sum(choose(nj,2)))/2; (idx-ei)/(mx-ei) }

###############################################################################
##  Obtain the data                                                          ##
##  ----------------------------------------------------------------------- ##
##  RDA1 (wind): package 'nycflights13', object 'weather' (hourly ASOS).     ##
##      install.packages("nycflights13"); library(nycflights13); data(weather)
##  RDA2 (soil): package 'carData', object 'Soils' (Aitchison-type comp.).   ##
##      install.packages("carData"); library(carData); data(Soils)          ##
##  For convenience a CSV copy of each is bundled next to this script and    ##
##  is used as a fallback when the package is not installed.                 ##
###############################################################################
get_weather <- function() {
  if (requireNamespace("nycflights13", quietly = TRUE)) {
    e <- new.env(); data("weather", package = "nycflights13", envir = e)
    as.data.frame(e$weather)
  } else read.csv("weather.csv")
}
get_soils <- function() {
  if (requireNamespace("carData", quietly = TRUE)) {
    e <- new.env(); data("Soils", package = "carData", envir = e)
    as.data.frame(e$Soils)
  } else read.csv("Soils.csv")
}

###############################################################################
##  RDA1.  WIND DIRECTION AT NEWARK (EWR) -- circle S^1                       ##
###############################################################################
cat("\n========================= RDA1: WIND (S^1) =========================\n")
w <- get_weather()
w <- subset(w, origin=="EWR" & wind_dir>0 & wind_speed>0 & !is.na(wind_dir))
phi <- w$wind_dir * pi/180
Xw  <- cbind(cos(phi), sin(phi)); nw <- nrow(Xw); D <- 2
cat("Newark hourly wind directions, n =", nw, "\n")

## (a) single-distribution fits ---------------------------------------------
sn <- mle_sn(Xw, 2); ll_sn <- sum(-sn$lambda/2*sn$theta^2 - log(Z_iso(sn$lambda,2)))
muv <- mean_vMF(Xw); Rb <- min(sqrt(sum(colMeans(Xw)^2)), 1-1e-9); kap <- kappa_vMF(Rb,2)
ll_vm <- sum(dvmf_log(Xw, muv, kap, 2)); tt <- fit_t(Xw, 4, 2)
single <- data.frame(model = c("Spherical normal","von Mises","Spherical-t (nu=4)"),
  npar = 2, logLik = round(c(ll_sn,ll_vm,tt$ll),1),
  AIC = round(-2*c(ll_sn,ll_vm,tt$ll)+4,1),
  BIC = round(-2*c(ll_sn,ll_vm,tt$ll)+log(nw)*2,1))
cat("\nSingle-distribution fits (multimodal data; motivates mixtures):\n")
print(single, row.names = FALSE); write.csv(single, "tables/tab_wind_single.csv", row.names=FALSE)

## (b) mixtures, K = 1..4, model selection ----------------------------------
windsel <- data.frame(); fits_t <- list(); fits_v <- list()
for (K in 1:4) {
  ft <- mix_em(Xw, K, family="ssm_t", nu=4, uniform=FALSE, nstart=3, maxit=80)
  fv <- mix_em(Xw, K, family="vmf",           uniform=FALSE, nstart=3, maxit=80)
  fits_t[[K]] <- ft; fits_v[[K]] <- fv
  windsel <- rbind(windsel, data.frame(K=K, BIC_sphericalt=round(ft$BIC,1),
                                        BIC_vonMises=round(fv$BIC,1)))
}
write.csv(windsel, "tables/tab_wind_modelsel.csv", row.names = FALSE)
Kt <- which.min(windsel$BIC_sphericalt); Kv <- which.min(windsel$BIC_vonMises)
cat(sprintf("\nMixture model selection: BIC picks K=%d (spherical-t), K=%d (von Mises)\n",Kt,Kv))
print(windsel, row.names = FALSE)
bt <- fits_t[[Kt]]; dird <- (atan2(bt$mu[,2], bt$mu[,1])*180/pi) %% 360
wind_comp <- data.frame(direction_deg=round(dird,1), concentration=round(bt$par,2),
                        weight=round(bt$pi,3))
wind_comp <- wind_comp[order(wind_comp$direction_deg),]
cat("\nSelected spherical-t mixture components:\n"); print(wind_comp, row.names = FALSE)
write.csv(wind_comp, "tables/tab_wind_components.csv", row.names = FALSE)

## (c) robustness: concentration stability under uniform sensor faults ------
cat("\nRobustness stress test (uniform sensor-fault contamination):\n")
eps_lev <- c(0,0.02,0.05,0.10,0.15,0.20); Rr <- 20
conc <- array(NA, c(length(eps_lev),3,Rr), dimnames=list(NULL,c("SN","vMF","t"),NULL))
for (e in seq_along(eps_lev)) { m <- round(eps_lev[e]*nw)
  for (r in 1:Rr) { set.seed(200+r); Xc <- Xw
    if (m>0){ a<-runif(m,0,2*pi); Xc[sample(nw,m),]<-cbind(cos(a),sin(a)) }
    kp <- kappa_vMF(min(sqrt(sum(colMeans(Xc)^2)),1-1e-9), 2)
    conc[e,,r] <- c(mle_sn(Xc,2)$lambda, kp, fit_t(Xc,4,2)$lambda) } }
cm <- apply(conc, c(1,2), mean); rel <- sweep(cm, 2, cm[1,], "/")
wind_rob <- data.frame(contamination=sprintf("%.0f%%",100*eps_lev),
  SN_rel=round(rel[,1],3), vMF_rel=round(rel[,2],3), sphericalt_rel=round(rel[,3],3))
print(wind_rob, row.names = FALSE); write.csv(wind_rob, "tables/tab_wind_robust.csv", row.names=FALSE)

## (d) figures ---------------------------------------------------------------
ang <- seq(0,2*pi,length.out=721); Xg <- cbind(cos(ang),sin(ang))
mix_dens <- function(fit, fam, nu=4){ d<-numeric(length(ang))
  for(k in seq_along(fit$pi)){ thk<-geo_dist_mat(Xg, fit$mu[k,])
    dk <- if(fam=="ssm_t") exp(make_logft(fit$par[k],2,nu)(thk)) else
          exp(dvmf_log(Xg, fit$mu[k,], fit$par[k], 2)); d<-d+fit$pi[k]*dk }; d }
dens_t <- mix_dens(fits_t[[Kt]],"ssm_t"); dens_v <- mix_dens(fits_v[[Kv]],"vmf")
brks <- seq(0,2*pi,length.out=25); hh <- hist(phi, breaks=brks, plot=FALSE)
pdf("figures/fig_wind.pdf", width = 9.0, height = 4.2); par(mfrow=c(1,2))
par(mar=c(0.5,0.5,2.0,0.5)); rmax<-max(hh$density)
plot.new(); plot.window(c(-1.25,1.25),c(-1.25,1.25),asp=1)
title("(a) wind-direction rose (EWR)", cex.main=0.98, font.main=1)
for(i in seq_along(hh$density)){ a0<-brks[i];a1<-brks[i+1];rr<-0.25+0.75*hh$density[i]/rmax
  aa<-seq(a0,a1,length.out=12)
  polygon(c(0.25*cos(aa),rev(rr*cos(aa))),c(0.25*sin(aa),rev(rr*sin(aa))),
          col="#9ecae1",border="white") }
for(d in c("N","E","S","W")){ ad<-c(N=pi/2,E=0,S=-pi/2,W=pi)[d]
  text(1.12*cos(ad),1.12*sin(ad),d,cex=0.9) }
symbols(0,0,circles=0.25,add=TRUE,inches=FALSE,fg="grey70")
par(mar=c(3.6,3.8,2.0,0.8),mgp=c(2.3,0.6,0),tcl=-0.3); deg<-ang*180/pi
plot(deg,dens_t,type="n",xlab="wind direction (degrees)",ylab="density",xlim=c(0,360),
     ylim=c(0,max(dens_t,dens_v,hh$density)*1.05),
     main=sprintf("(b) fitted mixtures: t vs vMF (K=%d)",Kt),cex.main=0.95,font.main=1)
rect(hh$mids*180/pi-7.5,0,hh$mids*180/pi+7.5,hh$density,col="grey90",border="grey78")
lines(deg,dens_t,col="#d95f02",lwd=2.6); lines(deg,dens_v,col="#1b9e77",lwd=2.2,lty=2)
legend("topleft",bty="n",cex=0.82,lwd=c(2.6,2.2),lty=c(1,2),col=c("#d95f02","#1b9e77"),
       legend=c("spherical-t mixture","von Mises mixture")); dev.off()
pdf("figures/fig_wind_robust.pdf", width = 5.4, height = 4.0)
par(mar=c(3.6,3.8,1.6,0.8),mgp=c(2.3,0.6,0),tcl=-0.3)
plot(100*eps_lev, rel[,3], type="b", pch=19, col="#d95f02", lwd=2.3, ylim=c(0,1.05),
     xlab="uniform contamination (%)", ylab="concentration (relative to clean)")
lines(100*eps_lev, rel[,1], type="b", pch=15, col="#7570b3", lwd=2.3, lty=3)
lines(100*eps_lev, rel[,2], type="b", pch=17, col="#1b9e77", lwd=2.3, lty=2)
legend("bottomleft", bty="n", cex=0.85, pch=c(19,17,15), lwd=2.3, lty=c(1,2,3),
       col=c("#d95f02","#1b9e77","#7570b3"),
       legend=c("spherical-t (robust)","von Mises","spherical normal"))
title("Concentration stability under sensor faults", cex.main=0.95, font.main=1); dev.off()
cat("[figures] fig_wind.pdf, fig_wind_robust.pdf\n")

###############################################################################
##  RDA2.  SOIL EXCHANGEABLE-CATION COMPOSITION -- sphere S^2                 ##
##    3-part composition (Ca, Mg, K+Na); square-root map sends the simplex   ##
##    to the positive orthant of S^2 (Scealy & Welsh, 2011).                 ##
###############################################################################
cat("\n========================= RDA2: SOIL (S^2) =========================\n")
s <- get_soils()
comp <- cbind(Ca = s$Ca, Mg = s$Mg, KNa = s$K + s$Na); prop <- comp/rowSums(comp)
Xs <- sqrt(prop); Xs <- Xs/sqrt(rowSums(Xs^2))
depth <- factor(s$Depth, levels = c("0-10","10-30","30-60","60-90"))
truth <- as.integer(depth); ns <- nrow(Xs)
cat("Soil cation compositions, n =", ns, "across", nlevels(depth), "depth layers\n")

## (a) depth-gradient clustering, K = 4 -------------------------------------
set.seed(11)
cs_t <- mix_em(Xs, 4, family="ssm_t", nu=4, uniform=FALSE, nstart=12)
cs_v <- mix_em(Xs, 4, family="vmf",           uniform=FALSE, nstart=12)
mt <- best_match(truth, apply(cs_t$R,1,which.max), 4)
mv <- best_match(truth, apply(cs_v$R,1,which.max), 4)
ari_t <- adj_rand(truth, apply(cs_t$R,1,which.max))
ari_v <- adj_rand(truth, apply(cs_v$R,1,which.max))
coarse <- function(x) ifelse(x<=2,"shallow","deep")
acc_t <- mean(coarse(truth)==coarse(mt$pred)); acc_v <- mean(coarse(truth)==coarse(mv$pred))
soil_sel <- data.frame(family=c("Spherical-t","von Mises"),
  misclass=round(c(mt$err,mv$err),3), ARI=round(c(ari_t,ari_v),3),
  shallow_deep_acc=round(c(acc_t,acc_v),3), BIC=round(c(cs_t$BIC,cs_v$BIC),1))
cat("\nDepth-gradient clustering (K=4) vs known soil depth:\n")
print(soil_sel, row.names = FALSE); write.csv(soil_sel, "tables/tab_soil_cluster.csv", row.names=FALSE)
cat("\nspherical-t clusters vs depth (cross-tabulation):\n")
print(table(Depth=depth, Cluster=mt$pred))
grp <- data.frame()
for (g in levels(depth)) { Xg <- Xs[depth==g,,drop=FALSE]
  grp <- rbind(grp, data.frame(depth=g, n=nrow(Xg),
    Ca=round(mean(prop[depth==g,1]),3), Mg=round(mean(prop[depth==g,2]),3),
    KNa=round(mean(prop[depth==g,3]),3),
    lambda_SN=round(mle_sn(Xg,3)$lambda,1), lambda_t=round(fit_t(Xg,4,3)$lambda,1))) }
cat("\nPer-depth composition and concentration (leaching gradient):\n")
print(grp, row.names = FALSE); write.csv(grp, "tables/tab_soil_groups.csv", row.names=FALSE)

## (b) robustness: compositional mean under measurement errors --------------
cat("\nRobust compositional mean under contamination (shift from clean, degrees):\n")
mu_cl_v <- mean_vMF(Xs); mu_cl_s <- mean_frechet(Xs); mu_cl_t <- fit_t(Xs,4,3)$mu
ncont <- 0:8; shift <- array(NA, c(length(ncont),3), dimnames=list(NULL,c("vMF","SN","t")))
bad <- sqrt(c(0.02,0.02,0.96)); bad <- bad/sqrt(sum(bad^2))
for (i in seq_along(ncont)) { k <- ncont[i]; sh <- matrix(NA,30,3)
  for (r in 1:30){ set.seed(300+r); Xc <- Xs
    if (k>0){ idx<-sample(ns,k); Xc[idx,]<-matrix(bad,k,3,byrow=TRUE) }
    sh[r,] <- c(geo_dist(mean_vMF(Xc),mu_cl_v), geo_dist(mean_frechet(Xc),mu_cl_s),
                geo_dist(fit_t(Xc,4,3)$mu,mu_cl_t))*180/pi }
  shift[i,] <- colMeans(sh) }
soil_rob <- data.frame(n_contaminated=ncont, vMF=round(shift[,1],2),
                       SN=round(shift[,2],2), sphericalt=round(shift[,3],2))
print(soil_rob, row.names = FALSE); write.csv(soil_rob, "tables/tab_soil_robust.csv", row.names=FALSE)

## (c) figures ---------------------------------------------------------------
pal4 <- c("#1b9e77","#d95f02","#7570b3","#e7298a")
ctr <- colMeans(Xs); ctr <- ctr/sqrt(sum(ctr^2)); Bv <- qr.Q(qr(cbind(ctr,diag(3))))[,2:3]
P2 <- Xs %*% Bv
pdf("figures/fig_soil.pdf", width = 9.4, height = 3.6)
par(mfrow=c(1,3), mar=c(3.4,3.5,2.0,0.6), mgp=c(2.1,0.6,0), tcl=-0.3)
plot(P2, col=pal4[truth], pch=19, cex=1.3, asp=1, xlab="tangent axis 1", ylab="tangent axis 2",
     main="(a) by soil depth (truth)", cex.main=0.95, font.main=1)
legend("topright", bty="n", cex=0.75, pch=19, col=pal4, legend=paste0(levels(depth)," cm"))
plot(P2, col=pal4[mt$pred], pch=19, cex=1.3, asp=1, xlab="tangent axis 1", ylab="tangent axis 2",
     main=sprintf("(b) spherical-t clusters (ARI=%.2f)",ari_t), cex.main=0.95, font.main=1)
tern <- function(P){ x<-P[,2]+P[,3]/2; y<-P[,3]*sqrt(3)/2; cbind(x,y) }
TT <- tern(prop); plot.new(); plot.window(c(-0.05,1.05),c(-0.08,0.95),asp=1)
polygon(c(0,1,0.5),c(0,0,sqrt(3)/2),border="grey60")
text(0,-0.06,"Ca",cex=0.85); text(1,-0.06,"Mg",cex=0.85); text(0.5,sqrt(3)/2+0.05,"K+Na",cex=0.85)
points(TT, col=pal4[truth], pch=19, cex=1.05)
title("(c) composition by depth", cex.main=0.95, font.main=1); dev.off()
pdf("figures/fig_soil_robust.pdf", width = 5.4, height = 4.0)
par(mar=c(3.6,3.8,1.6,0.8), mgp=c(2.3,0.6,0), tcl=-0.3)
plot(ncont, shift[,3], type="b", pch=19, col="#d95f02", lwd=2.3, ylim=c(0,max(shift)*1.05),
     xlab="number of corrupted samples (of 48)", ylab="shift of estimated mean (deg)")
lines(ncont, shift[,1], type="b", pch=17, col="#1b9e77", lwd=2.3, lty=2)
lines(ncont, shift[,2], type="b", pch=15, col="#7570b3", lwd=2.3, lty=3)
legend("topleft", bty="n", cex=0.82, pch=c(19,17,15), lwd=2.3, lty=c(1,2,3),
       col=c("#d95f02","#1b9e77","#7570b3"),
       legend=c("spherical-t (robust)","vMF (extrinsic)","SN (Frechet)"))
title("Mean-composition stability under errors", cex.main=0.95, font.main=1); dev.off()
cat("[figures] fig_soil.pdf, fig_soil_robust.pdf\n")

###############################################################################
##                                                                           ##
##   OPTIONAL.  SOUTH AFRICAN DEPLOYMENT (live data services)               ##
##   ----------------------------------------------------------------------- ##
##   The analyses above use public, reproducible data sets so that every     ##
##   number is verifiable offline.  The two functions below run the SAME     ##
##   pipeline on live South African environmental data; they are NOT called  ##
##   by default because they require outbound internet access (and the       ##
##   relevant servers are unreachable from some restricted build networks).  ##
##   Uncomment the calls at the bottom to execute them.                      ##
##                                                                           ##
##   Sources:                                                                ##
##     * NASA POWER hourly meteorology  (https://power.larc.nasa.gov)        ##
##     * ISRIC SoilGrids REST API       (https://rest.isric.org)            ##
###############################################################################

## Cape Town surface wind direction (S^1) via NASA POWER hourly API ----------
sa_wind_capetown <- function(lat = -33.97, lon = 18.60,
                             start = "20230101", end = "20231231") {
  base <- "https://power.larc.nasa.gov/api/temporal/hourly/point"
  q <- sprintf(paste0("%s?parameters=WD10M,WS10M&community=RE",
                      "&longitude=%.4f&latitude=%.4f&start=%s&end=%s&format=JSON"),
               base, lon, lat, start, end)
  raw <- tryCatch(readLines(url(q), warn = FALSE), error = function(e) NULL)
  if (is.null(raw)) { message("NASA POWER unreachable; skipping."); return(invisible(NULL)) }
  txt <- paste(raw, collapse = "")
  ## minimal JSON field extraction (avoids a hard dependency on jsonlite)
  grab <- function(tag) {
    m <- regmatches(txt, regexpr(sprintf('"%s":\\{[^}]*\\}', tag), txt))
    if (!length(m)) return(numeric(0))
    as.numeric(regmatches(m, gregexpr("-?[0-9]+\\.?[0-9]*", m))[[1]][-(1:0)])
  }
  wd <- grab("WD10M"); wd <- wd[wd >= 0 & wd <= 360]
  if (!length(wd)) { message("No wind-direction records parsed."); return(invisible(NULL)) }
  phi <- wd * pi/180; X <- cbind(cos(phi), sin(phi))
  list(n = nrow(X),
       fit_vMF = { mu <- mean_vMF(X); list(mu = mu,
                    kappa = kappa_vMF(min(sqrt(sum(colMeans(X)^2)),1-1e-9), 2)) },
       fit_sphericalt = fit_t(X, nu = 4, D = 2))
}

## South African soil texture composition (S^2) via ISRIC SoilGrids ----------
sa_soil_texture <- function(coords = list(c(-33.93,18.86), c(-29.12,26.22),
                                          c(-25.75,28.19), c(-31.60,28.78))) {
  base <- "https://rest.isric.org/soilgrids/v2.0/properties/query"
  read_pt <- function(lat, lon) {
    q <- sprintf("%s?lon=%.4f&lat=%.4f&property=sand&property=silt&property=clay&depth=0-5cm&value=mean",
                 base, lon, lat)
    raw <- tryCatch(readLines(url(q), warn = FALSE), error = function(e) NULL)
    if (is.null(raw)) return(NULL)
    txt <- paste(raw, collapse = "")
    val <- function(p){ m <- regmatches(txt, regexpr(
      sprintf('"name":"%s".*?"mean":[0-9]+', p), txt))
      if(!length(m)) return(NA_real_)
      as.numeric(sub('.*"mean":','',m)) }
    c(sand = val("sand"), silt = val("silt"), clay = val("clay"))
  }
  M <- t(vapply(coords, function(p) read_pt(p[1], p[2]), numeric(3)))
  M <- M[stats::complete.cases(M), , drop = FALSE]
  if (!nrow(M)) { message("SoilGrids unreachable; skipping."); return(invisible(NULL)) }
  prop <- M / rowSums(M); X <- sqrt(prop); X <- X/sqrt(rowSums(X^2))
  list(n = nrow(X), composition = prop,
       mean_robust = fit_t(X, nu = 4, D = 3)$mu)
}

## ---- to deploy on live South African data, uncomment: --------------------
# print(sa_wind_capetown())
# print(sa_soil_texture())

cat("\n=== REAL-DATA ANALYSES COMPLETE: 4 figures in ./figures/, tables in ./tables/ ===\n")
cat("(South African deployment functions sa_wind_capetown(), sa_soil_texture()",
    "are defined above and ready to run with internet access.)\n")
