# Parameters
n = 50
theta0 = 2
y = 0.45
t = 0.5
prior_rate = 0.1

# Model: Y_i ~ Exp(theta) with rate theta, so y_bar ~ Gamma(n, n*theta). Gamma parameters are shape and rate
# Selection condition is y_bar + gamma*U/sqrt(n) < t with U ~ N(0, 1)

# Local parameter h = sqrt(n)*(theta - theta0). In the approximating model Z ~ N(h, theta0^2) with observed z
z = theta0^2*sqrt(n)*(1/theta0 - y)
grid = seq(-18, 10, length.out = 1e4)
theta_grid = theta0 + grid/sqrt(n)

# Non-selective posterior of h. The posterior of theta is Gamma(n + 1, n*y + prior_rate) under an Exp(prior_rate) prior
plain = dgamma(theta_grid, shape = n + 1, rate = n*y + prior_rate)/sqrt(n)

# Selection function

# True selection probability on the log scale, log P(y_bar + gamma*U/sqrt(n) < t)
# For gamma > 0 integrate over U by the trapezoidal rule. Scaling by the probability for gamma = 0 avoids underflow near theta = 0
# Nonpositive thresholds give zero
log_phi = function(theta, gamma, step = 0.125) {

  stopifnot(all(theta > 0), gamma >= 0)
  base = pgamma(t, shape = n, rate = n*theta, log.p = TRUE)
  if (gamma == 0) return(base)

  # trapezoidal weights for U on [-14, 14]
  u = seq(-14, 14, by = step)
  weights = dnorm(u)*step
  weights[c(1, length(u))] = weights[c(1, length(u))]/2

  total = numeric(length(theta))
  for (i in seq_along(u)) {
    cutoff = t - gamma*u[i]/sqrt(n)
    if (cutoff > 0) {
      lp = pgamma(cutoff, shape = n, rate = n*theta, log.p = TRUE)
      total = total + weights[i]*exp(lp - base)
    }
  }

  base + log(total)
}

# Posterior densities of h
Posterior_density = function(h, model, gamma) {

  if (model == "normal") {

    # approximating selective Gaussian model with a flat prior on h. The selection probability is pnorm(h/s)
    s = sqrt(theta0^2 + gamma^2*theta0^4)
    kernel = function(x) exp(dnorm(x, mean = z, sd = theta0, log = TRUE) - pnorm(x/s, log.p = TRUE))
    K = integrate(kernel, -Inf, Inf, rel.tol = 1e-10)$value
    return(kernel(h)/K)
  }

  stopifnot(model == "exponential")

  # exact model: ordinary posterior kernel divided by the selection probability
  kernel = function(theta) {
    ans = numeric(length(theta))
    ok = theta > 0
    x = theta[ok]
    ans[ok] = exp(dgamma(x, shape = n + 1, rate = n*y + prior_rate, log = TRUE) - log_phi(x, gamma))
    ans
  }
  K = integrate(kernel, 0, Inf, rel.tol = 1e-10)$value
  kernel(theta0 + h/sqrt(n))/(sqrt(n)*K)
}


# Curves

# Posterior densities without randomization (gamma = 0) and with randomization (gamma = 0.2), one column each
gammas = c(0, 0.2)
approx_hs = sapply(gammas, function(gamma) Posterior_density(grid, "normal", gamma))
exact_hs = sapply(gammas, function(gamma) Posterior_density(grid, "exponential", gamma))
stopifnot(all(is.finite(c(approx_hs, exact_hs, plain))), all(exact_hs[theta_grid <= 0, ] == 0), max(approx_hs, exact_hs, plain) < 0.2)


# Plot
pdf("Figure5.pdf", width = 8, height = 4)
par(mfrow = c(1, 2))
par(cex = 1)

plot(grid, approx_hs[, 1], type = "l", lty = 1, main = "", xlab = "h", ylab = "Posterior density", ylim = c(0, 0.2), lwd = 2)
lines(grid, exact_hs[, 1], lty = 1, col = 8, lwd = 2)
lines(grid, plain, lty = 2, lwd = 2)

plot(grid, approx_hs[, 2], type = "l", lty = 1, main = "", xlab = "h", ylab = "Posterior density", ylim = c(0, 0.2), lwd = 2)
lines(grid, exact_hs[, 2], lty = 1, col = 8, lwd = 2)
lines(grid, plain, lty = 2, lwd = 2)
dev.off()
