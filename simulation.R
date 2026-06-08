###############################################################################
##                                                                           ##
##   simulation.R                                                            ##
##   Reproducible simulation study for the paper                            ##
##     "Spherical Scale Mixtures: Robust Directional Statistics             ##
##      Beyond the Spherical Normal"  (M. Arashi and A. Bekker)             ##
##                                                                           ##
##   This script is SELF-CONTAINED: it defines the full estimation library  ##
##   (Part I) and then runs the simulation study (Part II).  It uses ONLY   ##
##   base R and the 'recommended' packages shipped with every R install     ##
##   (stats, graphics, grDevices); no CRAN download is required.            ##
##                                                                           ##
##   To run:  Rscript simulation.R                                          ##
##   Outputs: PDF figures in ./figures/ , CSV tables in ./tables/           ##
##                                                                           ##
##   NOTE.  This script contains NO real data and is independent of the     ##
##   companion script realdata.R, as required for reproducibility.          ##
##                                                                           ##
##   R version used for development: 4.3.x                                  ##
###############################################################################

###############################################################################
##                                                                           ##
##   PART I.  ESTIMATION LIBRARY FOR SPHERICAL SCALE MIXTURES               ##
##   (geometry, normalisation, samplers, estimators, mixtures)              ##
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
##   PART II.  SIMULATION STUDY                                              ##
##   Reproduces every simulation figure and table in the paper              ##
##   "Spherical Scale Mixtures".  Base R only; no external packages.        ##
##                                                                           ##
##   Output: PDF figures in ./figures/ and printed/CSV tables in ./tables/  ##
##   Approximate runtime: 2-4 minutes on a standard laptop.                  ##
###############################################################################

set.seed(20240517)
dir.create("figures", showWarnings = FALSE)
dir.create("tables",  showWarnings = FALSE)

## prebuild the log-normalisation-constant spline for S^2 (reused throughout)
logZ3 <- make_logZ(3)$logZ

## fast robust spherical-t location/scale fit (parameter-convergence EM) ------
fit_sph_t <- function(X, nu = 4, D = ncol(X), tol = 1e-8, maxit = 150) {
  n <- nrow(X); p <- D - 1
  mu <- mean_vMF(X); th <- geo_dist_mat(X, mu)
  lam <- min(lambda_from_var(mean(th^2), D), 5e4)
  for (it in seq_len(maxit)) {
    w <- (nu + p) / (nu + lam * th^2); muo <- mu; lamo <- lam
    mu <- mean_frechet(X, w = w, mu0 = mu); th <- geo_dist_mat(X, mu)
    lam <- min(n * p / sum(w * th^2), 5e4)
    if (geo_dist(mu, muo) < tol && abs(lam - lamo) < tol*(lamo+1)) break
  }
  list(mu = mu, lambda = lam, w = w, iter = it)
}

###############################################################################
## Figure 1.  Likelihood of the spherical mean: vMF vs SN vs spherical-t
##   Two observations separate along a meridian; we display the (relative)
##   log-likelihood of the mean direction over the sphere (equirectangular).
###############################################################################
lft_fig1 <- make_logft(6, 3, 4, logZ3)
mean_loglik_grid <- function(obs, model, nlon = 180, nlat = 90,
                             lambda = 6, kappa = 6) {
  lon <- seq(-pi, pi, length.out = nlon); lat <- seq(pi/2, -pi/2, length.out = nlat)
  Z <- matrix(NA_real_, nlat, nlon)
  for (i in seq_len(nlat)) { cl <- cos(lat[i]); sl <- sin(lat[i])
    for (j in seq_len(nlon)) {
      m <- c(cl*cos(lon[j]), cl*sin(lon[j]), sl)
      Z[i, j] <- if (model == "vmf") kappa * sum(obs %*% m)
        else if (model == "sn") -lambda/2 * sum(apply(obs, 1, geo_dist, mu = m)^2)
        else sum(lft_fig1(apply(obs, 1, geo_dist, mu = m)))
    } }
  Z - max(Z)
}
seps <- c(0.30, 0.65, 1.00) * pi
pal  <- colorRampPalette(c("#0d0887","#6a00a8","#b12a90","#e16462",
                           "#fca636","#f0f921"))(256)
pdf("figures/fig_likelihood_mean.pdf", width = 9, height = 5.6)
op <- par(mfrow = c(3, length(seps)), mar = c(2.1,2.4,1.8,0.6), oma = c(0,3,1.8,0),
          mgp = c(1.2,0.35,0), tcl = -0.25, cex.axis = 0.8)
rows <- c("vmf","sn","t"); rlab <- c("von Mises-Fisher","Spherical normal","Spherical-t")
for (ri in seq_along(rows)) { for (si in seq_along(seps)) {
  a <- seps[si]/2; obs <- rbind(c(sin(a),0,cos(a)), c(sin(-a),0,cos(-a)))
  Z <- mean_loglik_grid(obs, rows[ri])
  image(seq(-180,180,length=ncol(Z)), seq(-90,90,length=nrow(Z)), t(Z)[,nrow(Z):1],
        col = pal, xlab="", ylab="", axes = FALSE, useRaster = TRUE)
  axis(1, at=c(-180,0,180), cex.axis=0.75); axis(2, at=c(-90,0,90), las=1, cex.axis=0.75)
  box(col="grey55")
  obl <- t(apply(obs,1,function(p) c(atan2(p[2],p[1])*180/pi, asin(p[3])*180/pi)))
  points(obl[,1], obl[,2], pch=21, bg="white", col="black", cex=1.1, lwd=1.2)
  if (ri==1) mtext(sprintf("separation = %.2f%s", seps[si]/pi, "\u03c0"), 3, 0.4, cex=0.8)
}; mtext(rlab[ri], 2, 1.0, outer=TRUE, at=c(0.83,0.5,0.17)[ri], cex=0.85) }
mtext("Likelihood of the spherical mean (brighter = higher)", 3, 0.3, outer=TRUE,
      cex=0.95, font=2); par(op); dev.off()
cat("[fig 1] likelihood of the spherical mean\n")

###############################################################################
## Figure 2 & Table 1.  Normalisation constant and the flat-space bridge
###############################################################################
lam_grid <- exp(seq(log(0.3), log(2e3), length.out = 60))
Ztab <- lapply(2:4, function(D) data.frame(D = D, lambda = lam_grid,
  Z = vapply(lam_grid, Z_iso, numeric(1), D = D),
  Zhc = vapply(lam_grid, Z_hc, numeric(1), D = D)))
for (k in 1:3) Ztab[[k]]$relerr <- abs(Ztab[[k]]$Z - Ztab[[k]]$Zhc)/Ztab[[k]]$Z
pdf("figures/fig_Z_bridge.pdf", width = 9, height = 3.7)
par(mfrow=c(1,2), mar=c(3.6,3.8,1.6,0.8), mgp=c(2.2,0.6,0), tcl=-0.3, cex.axis=0.9)
cols <- c("#1b9e77","#7570b3","#d95f02")
plot(NA, xlim=range(lam_grid), ylim=range(sapply(Ztab,function(d)d$Z)), log="xy",
     xlab=expression(concentration~~lambda), ylab=expression(Z[D-1](lambda)))
for (k in 1:3){ d<-Ztab[[k]]; lines(d$lambda,d$Z,col=cols[k],lwd=2.2)
  lines(d$lambda,d$Zhc,col=cols[k],lwd=1.1,lty=2) }
legend("bottomleft", bty="n", cex=0.85, legend=c("D=2","D=3","D=4","exact","flat-space"),
       col=c(cols,"black","black"), lwd=c(2.2,2.2,2.2,2.2,1.1), lty=c(1,1,1,1,2))
title("(a) exact vs flat-space surrogate", cex.main=0.95, font.main=1)
plot(NA, xlim=range(lam_grid), ylim=c(1e-7,2), log="xy",
     xlab=expression(concentration~~lambda), ylab="relative error")
for (k in 1:3) lines(Ztab[[k]]$lambda, Ztab[[k]]$relerr, col=cols[k], lwd=2.2)
abline(h=1e-4, col="grey60", lty=3)
title("(b) relative error of flat-space limit", cex.main=0.95, font.main=1); dev.off()
ztab1 <- data.frame(lambda = c(1,5,20,100,500),
  Z_D3 = round(vapply(c(1,5,20,100,500), Z_iso, numeric(1), D=3), 5),
  flat_D3 = round(vapply(c(1,5,20,100,500), Z_hc, numeric(1), D=3), 5))
ztab1$rel_err <- signif(abs(ztab1$Z_D3-ztab1$flat_D3)/ztab1$Z_D3, 3)
write.csv(ztab1, "tables/tab_Z_bridge.csv", row.names = FALSE)
cat("[fig 2 / tab 1] normalisation constant bridge\n"); print(ztab1)

###############################################################################
## Figure 3.  Spherical-t vs spherical-normal: density profile and tails
###############################################################################
th_grid <- seq(1e-3, pi-1e-3, length.out = 240); lam0 <- 20
dens_sn <- exp(-lam0/2*th_grid^2 - logZ3(lam0))
dt <- sapply(c(2,4,8), function(nu){ lft<-make_logft(lam0,3,nu,logZ3); exp(lft(th_grid)) })
pdf("figures/fig_density_tail.pdf", width = 9, height = 3.7)
par(mfrow=c(1,2), mar=c(3.6,3.9,1.6,0.8), mgp=c(2.3,0.6,0), tcl=-0.3, cex.axis=0.9)
cc <- c("#000000","#1b9e77","#d95f02","#7570b3")
matplot(th_grid, cbind(dens_sn,dt), type="l", lty=1, lwd=2.1, col=cc,
        xlab=expression(geodesic~~angle~~theta), ylab="radial density")
legend("topright", bty="n", cex=0.85, col=cc, lwd=2.1,
       legend=c("spherical normal", expression(t:~nu==2), expression(t:~nu==4),
                expression(t:~nu==8)))
title(expression((a)~~lambda==20~~","~~S^2), cex.main=0.95, font.main=1)
matplot(th_grid, cbind(dens_sn,dt), type="l", lty=1, lwd=2.1, col=cc, log="y",
        xlab=expression(geodesic~~angle~~theta), ylab="radial density (log scale)")
title("(b) tail behaviour (log scale)", cex.main=0.95, font.main=1); dev.off()
cat("[fig 3] density profile and tails\n")

###############################################################################
## Figure 4.  Influence functions (redescending) and EM weights
###############################################################################
pdf("figures/fig_influence.pdf", width = 9, height = 3.7)
par(mfrow=c(1,2), mar=c(3.6,3.9,1.6,0.8), mgp=c(2.3,0.6,0), tcl=-0.3, cex.axis=0.9)
p <- 2; lam <- 20; nuv <- c(2,4,8); colv <- c("#1b9e77","#d95f02","#7570b3")
plot(th_grid, psi_sn(th_grid), type="l", lwd=2.4, col="black",
     xlab=expression(geodesic~~angle~~theta), ylab=expression(psi(theta)), ylim=c(0,pi))
for (j in seq_along(nuv)){ lines(th_grid, psi_t(th_grid,lam,nuv[j],p), lwd=2.2, col=colv[j])
  ts<-sqrt(nuv[j]/lam); points(ts, psi_t(ts,lam,nuv[j],p), pch=19, col=colv[j], cex=1.1) }
legend("topleft", bty="n", cex=0.85, col=c("black",colv), lwd=2.2,
       legend=c("spherical normal", expression(t:~nu==2), expression(t:~nu==4),
                expression(t:~nu==8)))
title("(a) location influence curves", cex.main=0.95, font.main=1)
plot(NA, xlim=c(0,pi), ylim=c(0,1.05), xlab=expression(geodesic~~angle~~theta),
     ylab=expression(normalized~~weight~~w(theta)))
for (j in seq_along(nuv)){ w<-((nuv[j]+p)/(nuv[j]+lam*th_grid^2))/((nuv[j]+p)/nuv[j])
  lines(th_grid, w, lwd=2.2, col=colv[j]) }
legend("topright", bty="n", cex=0.85, col=colv, lwd=2.2,
       legend=c(expression(nu==2),expression(nu==4),expression(nu==8)))
title("(b) normalized EM weights", cex.main=0.95, font.main=1); dev.off()
cat("[fig 4] influence functions and EM weights\n")

###############################################################################
## Figure 5 & Table 2.  HEADLINE: robust location estimation under
##   off-axis contamination (S^2).  Compares vMF (extrinsic), SN (Frechet)
##   and spherical-t (robust) location estimators.
###############################################################################
mu_true <- c(0,0,1); th_out <- 80*pi/180; out_cen <- c(sin(th_out),0,cos(th_out))
lam_true <- 20; lam_out <- 40; D <- 3; n <- 200; R <- 300; nu_fit <- 4
eps_lev <- c(0.00,0.05,0.10,0.20); est_names <- c("vMF","SN","SSM-t")
loc_err <- array(NA_real_, c(R,length(eps_lev),3), dimnames=list(NULL,NULL,est_names))
lam_est <- array(NA_real_, c(R,length(eps_lev),2), dimnames=list(NULL,NULL,c("SN","SSM-t")))
cat("[fig 5 / tab 2] running contamination Monte Carlo (R =", R, ") ...\n")
for (r in seq_len(R)) for (e in seq_along(eps_lev)) {
  m <- round(eps_lev[e]*n)
  X <- rSN_iso(n-m, mu_true, lam_true, D)
  if (m>0) X <- rbind(X, rSN_iso(m, out_cen, lam_out, D))
  ft <- fit_sph_t(X, nu_fit, D)
  loc_err[r,e,] <- c(geo_dist(mean_vMF(X),mu_true), geo_dist(mean_frechet(X),mu_true),
                     geo_dist(ft$mu,mu_true))
  lam_est[r,e,] <- c(mle_sn(X)$lambda, ft$lambda)
}
tab_mean <- apply(loc_err,c(2,3),mean); tab_sd <- apply(loc_err,c(2,3),sd)
contam <- data.frame(contamination = sprintf("%.0f%%",100*eps_lev),
  vMF = sprintf("%.4f (%.4f)", tab_mean[,1], tab_sd[,1]),
  SN  = sprintf("%.4f (%.4f)", tab_mean[,2], tab_sd[,2]),
  SSM_t = sprintf("%.4f (%.4f)", tab_mean[,3], tab_sd[,3]))
write.csv(contam, "tables/tab_contamination.csv", row.names = FALSE)
cat("  geodesic location error, mean (sd):\n"); print(contam, row.names = FALSE)
lam_med <- apply(lam_est,c(2,3),median)
cat("  median concentration estimate [true =", lam_true, "]: SN",
    round(lam_med[,1],2), "| SSM-t", round(lam_med[,2],2), "\n")
pdf("figures/fig_contam_box.pdf", width = 9, height = 4.0)
par(mar=c(3.4,3.9,1.8,0.8), mgp=c(2.4,0.6,0), tcl=-0.3, cex.axis=0.9)
boxcols <- c("#7570b3","#1b9e77","#d95f02"); at<-NULL; dat<-list(); k<-0
cent <- numeric(length(eps_lev))
for (e in seq_along(eps_lev)){ base<-(e-1)*4
  for (j in 1:3){ k<-k+1; dat[[k]]<-loc_err[,e,j]; at<-c(at,base+j) }; cent[e]<-base+2 }
boxplot(dat, at=at, col=rep(boxcols,length(eps_lev)), outpch=20, outcex=0.4,
        outcol="grey60", boxwex=0.7, xaxt="n",
        ylab=expression(geodesic~~error~~d(hat(mu),mu)), whisklty=1, staplewex=0.5, medlwd=1.6)
axis(1, at=cent, labels=sprintf("%.0f%%",100*eps_lev), cex.axis=0.95)
mtext("contamination level", 1, 2.1)
legend("topleft", bty="n", fill=boxcols, legend=est_names, cex=0.9)
abline(v=(1:(length(eps_lev)-1))*4, col="grey85")
title("Location error under off-axis contamination", font.main=2); dev.off()

###############################################################################
## Figure 6 & Table 3.  Model-based clustering on S^2; spherical-t vs vMF;
##   noise-aware information criteria recover the true number of clusters.
###############################################################################
set.seed(7)
centers <- list(c(0,0,1), c(1,0,0), c(0,1,0)); nk <- c(110,110,110)
Xc <- NULL; z <- NULL
for (k in 1:3){ Xc<-rbind(Xc, rSSM_t(nk[k],centers[[k]],50,nu=4)); z<-c(z,rep(k,nk[k])) }
nb <- round(0.06*length(z)); Ub <- matrix(rnorm(nb*3),nb,3); Ub<-Ub/sqrt(rowSums(Ub^2))
Xc <- rbind(Xc, Ub); z <- c(z, rep(0,nb))
perms <- function(v){ if(length(v)==1) return(list(v)); o<-list()
  for(i in seq_along(v)) for(p in perms(v[-i])) o[[length(o)+1]]<-c(v[i],p); o }
best_match <- function(truth,pred,K){ best<-Inf; bp<-NULL
  for(p in perms(seq_len(K))){ mapr<-setNames(p,as.character(seq_len(K)))
    pr2<-mapr[as.character(pred)]; e<-mean(pr2!=truth); if(e<best){best<-e;bp<-pr2} }
  list(err=best,pred=bp) }
cat("[fig 6 / tab 3] clustering + model selection ...\n")
clu_t <- mix_em(Xc, 3, family="ssm_t", nu=4, uniform=FALSE, nstart=3)
clu_v <- mix_em(Xc, 3, family="vmf",           uniform=FALSE, nstart=3)
keep <- z>0
mt <- best_match(z[keep], apply(clu_t$R,1,which.max)[keep], 3)
mv <- best_match(z[keep], apply(clu_v$R,1,which.max)[keep], 3)
cat(sprintf("  misclassification on true clusters: spherical-t %.4f  vMF %.4f\n",mt$err,mv$err))
cat(sprintf("  fitted concentrations  SSM-t: %s | vMF: %s\n",
            paste(round(clu_t$par,1),collapse=","), paste(round(clu_v$par,1),collapse=",")))
Kset <- 2:5; bic <- numeric(length(Kset))
for (i in seq_along(Kset)) bic[i] <- mix_em(Xc, Kset[i], family="ssm_t", nu=4,
                                            uniform=TRUE, nstart=2)$BIC
modsel <- data.frame(K = Kset, BIC = round(bic,1))
write.csv(modsel, "tables/tab_modelselection.csv", row.names = FALSE)
cat("  noise-aware BIC (spherical-t mixture): selected K =", Kset[which.min(bic)], "\n")
print(modsel, row.names = FALSE)
lab_t <- apply(clu_t$R,1,which.max)
ortho <- function(X) cbind(X[,1], X[,2], X[,3] > -0.15)
O <- ortho(Xc); palc <- c("#1b9e77","#d95f02","#7570b3")
pdf("figures/fig_cluster.pdf", width = 9, height = 4.7)
par(mfrow=c(1,2), mar=c(0.8,0.8,2.0,0.6))
for (mod in 1:2) {
  lab <- if (mod==1) apply(clu_t$R,1,which.max) else apply(clu_v$R,1,which.max)
  mm  <- best_match(z[keep], lab[keep], 3); cl <- rep("grey70",length(z))
  cl[keep] <- palc[mm$pred]; vis <- O[,3]==1
  plot(O[vis,1], O[vis,2], col=cl[vis], pch=ifelse(z[vis]==0,4,19), cex=0.7,
       axes=FALSE, xlab="", ylab="", asp=1, xlim=c(-1.05,1.05), ylim=c(-1.05,1.05),
       main=if(mod==1) sprintf("(a) spherical-t mixture (err=%.3f)",mt$err)
            else        sprintf("(b) vMF mixture (err=%.3f)",mv$err))
  symbols(0,0, circles=1, add=TRUE, inches=FALSE, fg="grey55")
}
dev.off()

###############################################################################
## Figure 7.  Rejection-sampler acceptance rate (validates Algorithm 1)
###############################################################################
acc_rate <- function(c, D, ntry = 3000) {
  B <- tangent_basis(c(rep(0,D-1),1)); p <- D-1; s2 <- 1/(c+(D-2)/pi); got <- 0
  for (i in seq_len(ntry)) { z<-rnorm(p,0,sqrt(s2)); nz<-sqrt(sum(z^2)); if(nz>pi) next
    lr <- -0.5*c*nz^2 + (D-2)*log(sin(nz)/nz) + 0.5*(c+(D-2)/pi)*nz^2
    if (log(runif(1)) <= lr) got <- got+1 }
  got/ntry
}
cgrid <- exp(seq(log(0.5), log(200), length.out = 18))
acc2 <- vapply(cgrid, acc_rate, numeric(1), D = 2)
acc3 <- vapply(cgrid, acc_rate, numeric(1), D = 3)
pdf("figures/fig_sampler.pdf", width = 5.2, height = 3.9)
par(mar=c(3.6,3.8,1.4,0.8), mgp=c(2.2,0.6,0), tcl=-0.3)
plot(cgrid, acc3, type="b", pch=19, log="x", ylim=c(0.6,1), col="#d95f02", lwd=2,
     xlab=expression(concentration~~lambda), ylab="acceptance rate")
lines(cgrid, acc2, type="b", pch=17, col="#1b9e77", lwd=2)
legend("bottomright", bty="n", legend=c("D=3","D=2"), col=c("#d95f02","#1b9e77"),
       pch=c(19,17), lwd=2, cex=0.9)
title("Rejection-sampler acceptance rate", cex.main=0.95, font.main=1); dev.off()
cat("[fig 7] sampler acceptance rate\n")

cat("\n=== SIMULATION STUDY COMPLETE: 7 figures in ./figures/, tables in ./tables/ ===\n")
