# Parameters
mu0 = 0
sigma20 = 1

# Settings for the Table: sample sizes (n1, n2) and selection thresholds t
settings = data.frame(n1 = rep(c(20, 50, 100, 200), each = 4), n2 = rep(c(20, 25, 50, 100), each = 4), t = rep(0:3, 4))

# Number of simulated datasets per setting
B = 1e4

# Setting for the figure, which shows dataset 1
fig_n1 = 100
fig_n2 = 50
fig_t = 1

# Grids for h = (h1, h2). Both posteriors are computed on grids by numerical integration, so there is no MCMC error
# The h1 grid is common, the h2 grids depend on n and are set in SIM
# With step = 0.1 all results agree with step = 0.025 to within 1e-6
step = 0.1
h1s = seq(-30, 16, by = step)

# Trapezoidal weights
trap = function(h){
  w = rep(step, length(h))
  w[c(1, length(h))] = step/2
  w
}

# Prior on (mu, sigma2), on the log scale
log_prior = function(mu, sigma2) -0.5*log(sigma2)


# Posterior summaries

# Marginal CDF from a marginal density on a grid: cumulative integral of its cubic spline, interpolated by a Hermite spline with slopes f
cdf = function(h, f){
  slope = splinefun(h, f, method = "natural")(h, deriv = 1)
  area = pmax(step*(head(f, -1) + tail(f, -1))/2 - step^2*diff(slope)/12, 0)
  Fh = c(0, cumsum(area))
  list(Fh = Fh/Fh[length(Fh)], F = splinefunH(h, Fh/Fh[length(Fh)], f/Fh[length(Fh)]))
}

# Quantile of a marginal CDF
quant = function(cdf_h, h, p){
  k = findInterval(p, cdf_h$Fh)
  uniroot(function(x) cdf_h$F(x) - p, h[c(k, k + 1)], tol = 1e-12)$root
}

# Marginal densities and CDFs of a posterior given by its log density on the grid h1s x h2s
# edge is the posterior mass within 2 units of the edges of the grid, which should be negligible. At the lower h2 edge of the true posterior,
# which is the cut at sigma2 = 0.02 where the density is negligible, only 0.2 units are used (band2_low), since for small n a band of 2 units
# reaches sigma2 values that carry real posterior mass
marginals = function(lp, h2s, band2_low = 2){
  p = exp(lp - max(lp))
  f1 = drop(p %*% trap(h2s))
  f2 = drop(crossprod(trap(h1s), p))
  K = sum(trap(h1s)*f1)
  f1 = f1/K
  f2 = f2/K
  F1 = cdf(h1s, f1)
  F2 = cdf(h2s, f2)
  edge = F1$F(min(h1s) + 2) + 1 - F1$F(max(h1s) - 2) + F2$F(min(h2s) + band2_low) + 1 - F2$F(max(h2s) - 2)
  list(f1 = f1, f2 = f2, F1 = F1, F2 = F2, edge = edge)
}


# Simulation for one setting
SIM = function(n1, n2, t, B){

  n = n1 + n2
  mus = mu0 + h1s/sqrt(n)

  # h2 grids. The true posterior needs sigma2 > 0 (here sigma2 >= 0.02) and, for small n, a long right tail: its upper end is where the
  # posterior of sigma2, roughly inverse gamma (n/2 - 1, n*v/2), has tail probability 1e-12 for the largest v in 1e5 datasets
  # The SLAN posterior is a Gaussian experiment in h, so it also extends below h2 = -sqrt(n)*sigma20
  v_hi = sigma20*qchisq(1 - 1e-5, n - 1)/n
  h2_max = max(35, step*ceiling(sqrt(n)*((n*v_hi/2)/qgamma(1e-12, shape = n/2 - 1) - sigma20)/step))
  h2s_true = seq(step*ceiling(sqrt(n)*(0.02 - sigma20)/step), h2_max, by = step)
  h2s_app = seq(-25, 35, by = step)
  sigma2s = sigma20 + h2s_true/sqrt(n)


  # True selection probability

  # phi(mu, sigma2) = E[pnorm(a - t*sqrt(Q/n1))] with a = sqrt(n1/sigma2)*mu and Q = n1*v1/sigma2 ~ chi-square(n1 - 1), so it depends only on a
  # Computed on the log scale, since it is far below 1e-300 in the tails, and interpolated in a
  # pt() is not used because the noncentral t upper tail loses accuracy below about 1e-10
  log_phi_a = function(a){
    lg = function(q) pnorm(a - t*sqrt(q/n1), log.p = T) + dchisq(q, df = n1 - 1, log = T)
    q_upper = qchisq(1e-30, df = n1 - 1, lower.tail = F)
    q_max = optimize(lg, c(0, q_upper), maximum = T, tol = 1e-10)$maximum
    C = lg(q_max)
    f = function(q) exp(lg(q) - C)
    C + log(integrate(f, 0, q_max, rel.tol = 1e-10, abs.tol = 0)$value + integrate(f, q_max, q_upper, rel.tol = 1e-10, abs.tol = 0)$value)
  }
  a_hs = outer(mus, sigma2s, function(mu, sigma2) sqrt(n1/sigma2)*mu)
  a_grid = seq(min(a_hs) - 0.1, max(a_hs) + 0.1, by = 0.02)
  log_phi_spline = splinefun(a_grid, sapply(a_grid, log_phi_a), method = "natural")


  # Selection probability in the approximating model

  # Given the full sample mean y and MLE variance v, B = n1*v1/(n*v) ~ Beta((n1 - 1)/2, n2/2) and (1 + U)/2 ~ Beta((n2 - 1)/2, (n2 - 1)/2) are independent,
  # and selection is U > u(B) with u(b) = (t*sqrt(n*b/n1) - q)/sqrt(n2*(1 - b)) and q = sqrt(n1)*y/sqrt(v)
  # So p_star depends on (y, v) only through q. P(q) is 0 for q <= -sqrt(n2) and 1 for q >= t*sqrt(n/n1) + sqrt(n2)
  log_P_q = function(q){

    # selection is possible only for b < b_c, where u(b_c) = 1
    g = function(b) t*sqrt(n*b/n1) - q - sqrt(n2*(1 - b))
    b_c = if (g(1) > 0) uniroot(g, c(0, 1), tol = 1e-15)$root else 1

    lg = function(b) dbeta(b, (n1 - 1)/2, n2/2, log = T) + pbeta((1 - (t*sqrt(n*b/n1) - q)/sqrt(n2*(1 - b)))/2, (n2 - 1)/2, (n2 - 1)/2, log.p = T)
    b_max = optimize(lg, c(0, b_c), maximum = T, tol = 1e-12)$maximum
    C = lg(b_max)
    f = function(b) exp(lg(b) - C)
    C + log(integrate(f, 0, b_max, rel.tol = 1e-10, abs.tol = 0)$value + integrate(f, b_max, b_c, rel.tol = 1e-10, abs.tol = 0)$value)
  }

  # Interpolate log P in s = log(q + sqrt(n2)), from q = -sqrt(n2) + 1e-4 to where P = 1
  # Near q = -sqrt(n2), log P is linear in s, so the spline's linear extrapolation covers -sqrt(n2) < q < -sqrt(n2) + 1e-4
  q_hi = t*sqrt(n/n1) + sqrt(n2)
  s_grid = seq(log(1e-4), log(q_hi + sqrt(n2)), length.out = 4000)
  log_P_spline = splinefun(s_grid, sapply(exp(s_grid) - sqrt(n2), log_P_q), method = "natural")

  # p_star(z) with y = mu0 + z1/sqrt(n) and v = sigma20 + z2/sqrt(n) - z1^2/n, extended by zero when v <= 0
  p_star = function(z1, z2){
    y = mu0 + z1/sqrt(n)
    v = sigma20 + z2/sqrt(n) - z1^2/n
    q = ifelse(v > 0, sqrt(n1)*y/sqrt(pmax(v, 1e-300)), -Inf)
    p = as.numeric(q >= q_hi)
    mid = q > -sqrt(n2) & q < q_hi
    p[mid] = exp(log_P_spline(log(q[mid] + sqrt(n2))))
    p
  }

  # phi_star(h) = E[p_star(Z)] with Z ~ N(h, FI_inv) and FI_inv = diag(sigma20, 2*sigma20^2)
  # Trapezoidal rule on a z grid that extends the h grid by 9 standard deviations on each side, so phi_star = K1 %*% P %*% t(K2)
  z1s = seq(min(h1s) - 9*sqrt(sigma20), max(h1s) + 9*sqrt(sigma20), by = step)
  z2s = seq(min(h2s_app) - 9*sqrt(2)*sigma20, max(h2s_app) + 9*sqrt(2)*sigma20, by = step)
  K1 = outer(h1s, z1s, function(h, z) dnorm(z, mean = h, sd = sqrt(sigma20)))*step
  K2 = outer(h2s_app, z2s, function(h, z) dnorm(z, mean = h, sd = sqrt(2)*sigma20))*step
  P = outer(z1s, z2s, p_star)

  # p_star jumps to 0 where v reaches 0, at z2 = b(z1) = sqrt(n)*(z1^2/n - sigma20). In the grid cell that contains b(z1),
  # use only the part of the cell above b(z1), evaluated at its midpoint, so that the jump does not spoil the trapezoidal rule
  b_z1 = sqrt(n)*(z1s^2/n - sigma20)
  l = round((b_z1 - z2s[1])/step) + 1
  k = which(l >= 1 & l <= length(z2s))
  l = l[k]
  P[cbind(k, l)] = (z2s[l] + step/2 - b_z1[k])/step*p_star(z1s[k], (b_z1[k] + z2s[l] + step/2)/2)

  phi_star = K1 %*% P %*% t(K2)
  stopifnot(min(phi_star) > 1e-250, max(phi_star) < 1 + 1e-8)


  # Parts of the log posteriors that do not depend on the data
  base_true = outer(mus, sigma2s, log_prior) + rep(-0.5*n*log(sigma2s), each = length(h1s)) - log_phi_spline(a_hs)
  base_app = -log(phi_star)

  # Simulated datasets
  res = matrix(NA, B, 16)
  colnames(res) = c("y1", "v1", "y2", "v2", "res_true_mu", "res_app_mu", "res_true_sigma2", "res_app_sigma2",
                    "lowermu", "uppermu", "lowersigma", "uppersigma", "covmu", "covsigma", "edge_true", "edge_app")
  set.seed(1123)
  for (i in 1:B){

    # Data generation
    cond = F
    while(cond == F){
      v1 = (sigma20/n1)*rchisq(1, df = n1 - 1)
      v2 = (sigma20/n2)*rchisq(1, df = n2 - 1)
      y1 = rnorm(1, mean = mu0, sd = sqrt(sigma20/n1))
      y2 = rnorm(1, mean = mu0, sd = sqrt(sigma20/n2))
      cond = (y1 > t*sqrt(v1/n1))
    }

    # Full sample mean and MLE variance, and observed z
    y = (n1*y1 + n2*y2)/n
    v = (n1*(v1 + (y - y1)^2) + n2*(v2 + (y - y2)^2))/n
    zed1 = sqrt(n)*(y - mu0)
    zed2 = sqrt(n)*(v + (y - mu0)^2 - sigma20)

    # True posterior and SLAN approximation (flat prior on h), from their log densities on the grids
    post = marginals(base_true - outer(v + (mus - y)^2, n/(2*sigma2s)), h2s_true, band2_low = 0.2)
    post_app = marginals(base_app + outer(-(h1s - zed1)^2/(2*sigma20), -(h2s_app - zed2)^2/(4*sigma20^2), "+"), h2s_app)

    # 90% intervals of the true posterior, and their probability under the approximation
    lowermu = quant(post$F1, h1s, 0.05)
    uppermu = quant(post$F1, h1s, 0.95)
    lowersigma = quant(post$F2, h2s_true, 0.05)
    uppersigma = quant(post$F2, h2s_true, 0.95)
    covmu = post_app$F1$F(uppermu) - post_app$F1$F(lowermu)
    covsigma = post_app$F2$F(uppersigma) - post_app$F2$F(lowersigma)

    res[i, ] = c(y1, v1, y2, v2, post$F1$F(0), post_app$F1$F(0), post$F2$F(0), post_app$F2$F(0),
                 lowermu, uppermu, lowersigma, uppersigma, covmu, covsigma, post$edge, post_app$edge)

    # Keep the posteriors of dataset 1 for the figure
    if (i == 1) post1 = list(true = post, app = post_app, h2s_true = h2s_true, h2s_app = h2s_app)
  }

  list(res = data.frame(n1 = n1, n2 = n2, t = t, dataset = 1:B, res), post1 = post1)
}


# Simulation for all settings. A setting that fails is reported and skipped
res = NULL
tab = NULL
for (s in 1:nrow(settings)){

  n1 = settings$n1[s]
  n2 = settings$n2[s]
  t = settings$t[s]
  cat("Setting", s, "of", nrow(settings), ": n1 =", n1, " n2 =", n2, " t =", t, "\n")
  out = tryCatch(SIM(n1, n2, t, B), error = function(e) {cat("  failed:", conditionMessage(e), "\n"); NULL})
  if (is.null(out)) next

  res = rbind(res, out$res)
  tab = rbind(tab, data.frame(n1 = n1, n2 = n2, t = t, h1 = mean(out$res$covmu), sd_h1 = sd(out$res$covmu),
                              h2 = mean(out$res$covsigma), sd_h2 = sd(out$res$covsigma),
                              max_edge = max(out$res$edge_true, out$res$edge_app)))

  # Keep dataset 1 of the figure's setting
  if (n1 == fig_n1 & n2 == fig_n2 & t == fig_t){
    post1 = out$post1
    res1 = out$res[1, ]
  }
}
write.csv(res, "Supplement_table.csv", row.names = F)


# Table

# Mean (sd) over datasets of the probability under the approximation of the true 90% intervals
# max_edge is the largest posterior mass near the edges of the grids over all datasets, which should be below 1e-8
print(tab, digits = 3)

# The same table as LaTeX rows, in the layout of the Supplement
for (s in 1:nrow(tab)){
  first = (s == 1) || (tab$n1[s] != tab$n1[s - 1])
  if (first & s > 1) cat("\\\\\n")
  label = if (first) sprintf("$(%d,%d)$", tab$n1[s], tab$n2[s]) else ""
  cat(sprintf("%s & %d & %.3f & (%.3f) & %.3f & (%.3f) \\\\\n", label, tab$t[s], tab$h1[s], tab$sd_h1[s], tab$h2[s], tab$sd_h2[s]))
}

# Numbers for the text on the figure: 90% intervals of the true posterior and their probability under the approximation
cat(sprintf("Figure (n1 = %d, n2 = %d, t = %d, dataset 1): h1 interval (%.2f, %.2f), probability %.3f; h2 interval (%.2f, %.2f), probability %.3f\n",
            fig_n1, fig_n2, fig_t, res1$lowermu, res1$uppermu, res1$covmu, res1$lowersigma, res1$uppersigma, res1$covsigma))


# Plot

# Marginal posteriors for dataset 1 of the figure's setting. Grey: true posterior, black: SLAN approximation, dotted: 90% interval of the true posterior
pdf("Supplement_figure.pdf", width = 8, height = 4)
par(mfrow = c(1, 2))
par(cex = 1)

f = cbind(post1$true$f1, post1$app$f1)
plot(h1s, f[, 1], type = "l", col = "grey60", lwd = 2, xlab = expression(h[1]), ylab = "Density", main = expression("Posterior " * h[1]), xlim = range(h1s[apply(f, 1, max) > 1e-3*max(f)]), ylim = c(0, max(f)))
lines(h1s, f[, 2], lwd = 2)
abline(v = res1$lowermu, lty = 3)
abline(v = res1$uppermu, lty = 3)

f_true = post1$true$f2
f_app = post1$app$f2
x = c(post1$h2s_true[f_true > 1e-3*max(f_true, f_app)], post1$h2s_app[f_app > 1e-3*max(f_true, f_app)])
plot(post1$h2s_true, f_true, type = "l", col = "grey60", lwd = 2, xlab = expression(h[2]), ylab = "Density", main = expression("Posterior " * h[2]), xlim = range(x), ylim = c(0, max(f_true, f_app)))
lines(post1$h2s_app, f_app, lwd = 2)
abline(v = res1$lowersigma, lty = 3)
abline(v = res1$uppersigma, lty = 3)
legend("topright", legend = c("True", "SLAN", "True 90%"), col = c("grey60", "black", "black"), lty = c(1, 1, 3), lwd = c(2, 2, 1), bty = "n", cex = 0.8, seg.len = 1.2, inset = 0.01)
dev.off()
