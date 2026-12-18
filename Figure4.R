# Gauss-Legendre quadrature
gl = function(k, a, b) {

  # nodes are the eigenvalues of the Jacobi matrix, weights come from the first row of its eigenvectors
  j = 1:(k - 1)
  J = matrix(0, k, k)
  J[cbind(j, j + 1)] = j/sqrt(4*j^2 - 1)
  e = eigen(J + t(J), symmetric = TRUE)

  # rescale from [-1, 1] to [a, b]
  list(x = (a + b)/2 + (b - a)*e$values/2,
       w = (b - a)*e$vectors[1, ]^2)
}

# p_star function. Selection probability given the full sample mean y and MLE variance v
p_star = function(y, v, t, n1, n2, beta_quad) {

  n = n1 + n2
  a = (n2 - 1)/2

  # quadrature for B = n1*v1/(n*v) ~ Beta((n1 - 1)/2, n2/2)
  b = beta_quad$x
  w = beta_quad$w*dbeta(b, (n1 - 1)/2, n2/2)
  stopifnot(abs(sum(w) - 1) < 1e-10)

  # p_star is 0 when v <= 0
  p = numeric(length(v))
  ok = v > 0
  q = sqrt(n1)*y[ok]/sqrt(v[ok])
  prob = numeric(length(q))

  # given B, the difference of subsample means enters through U with (1 + U)/2 ~ Beta(a, a), and selection is U > u
  for (j in seq_along(b)) {
    u = (t*sqrt(n*b[j]/n1) - q)/sqrt(n2*(1 - b[j]))
    prob = prob + w[j]*pbeta((1 - u)/2, a, a)
  }

  p[ok] = pmin(1, pmax(0, prob))
  p
}

# p-value. SLAN reference distribution for mu0 = 0, returned as the function z -> P(Z1 > z | selection)
p_val = function(t, n1, n2, k = 64, step = 0.01) {

  stopifnot(n1 >= 2, n2 >= 2)
  n = n1 + n2

  # quadrature for B in p_star and for z2 ~ N(0, 2)
  beta_quad = gl(k, 0, 1)
  g = gl(k, -9, 9)
  w = g$w*dnorm(g$x)
  stopifnot(abs(sum(w) - 1) < 1e-11)

  z1 = seq(-9, 9, by = step)
  z2 = sqrt(2)*g$x
  f = numeric(length(z1))

  # unnormalized density of z1 given selection, f(z1) = dnorm(z1)*E[p_star | z1], in blocks of 100 values of z1
  for (i in split(seq_along(z1), ceiling(seq_along(z1)/100))) {

    # observed (y, v) from z for (mu0, sigma2) = (0, 1)
    z = rep(z1[i], each = k)
    y = z/sqrt(n)
    v = 1 + z2/sqrt(n) - z^2/n
    p = matrix(p_star(y, v, t, n1, n2, beta_quad), nrow = k)
    f[i] = dnorm(z1[i])*drop(crossprod(w, p))
  }

  # integrate the cubic spline from right to left
  slope = splinefun(z1, f, method = "natural")(z1, deriv = 1)
  area = step*(head(f, -1) + tail(f, -1))/2 - step^2*diff(slope)/12
  stopifnot(min(area) > -1e-13)
  prob = c(rev(cumsum(rev(pmax(area, 0)))), 0)
  S = splinefun(z1, prob/prob[1], method = "natural")

  # p-value function, with z truncated to [-9, 9]
  function(z) pmax(0, pmin(1, S(pmax(-9, pmin(9, z)))))

}

# MLEs
y_bar = function(y) mean(y)
v = function(y) mean((y - mean(y))^2)

# Sample data selectively
test = function(y, t, n1, n2) {
  mean(y[1:n1]) > t*sqrt(v(y[1:n1])/n1)
}
samp = function(mu, sigma2, t, n1, n2) {

  n = n1 + n2
  cond = FALSE

  while (!cond) {
    y = rnorm(n, mean = mu, sd = sqrt(sigma2))
    cond = test(y, t, n1, n2)
  }

  return(y)
}

# Simulation. Standardized statistic z = sqrt(n)*y_bar/sd for B selected samples
SIM = function(mu, sigma2, t, n1, n2, B = 1e5) {

  n = n1 + n2
  z = numeric(B)

  for (b in 1:B) {

    set.seed(b)
    y = samp(mu, sigma2, t, n1, n2)
    z[b] = sqrt(n)*y_bar(y)/sd(y)
  }

  z

}

# Results
n1 = 100
n2 = 50
t = 1
B = 1e5

p = p_val(t, n1, n2)

z0 = SIM(mu = 0, sigma2 = 1, t = t, n1 = n1, n2 = n2, B = B)
z1 = SIM(mu = 0.15, sigma2 = 1, t = t, n1 = n1, n2 = n2, B = B)

ps0 = p(z0)
ps1 = p(z1)

# rejection rates at level 0.05
mean(ps0 <= 0.05)
mean(ps1 <= 0.05)

write.csv(data.frame(seed = 1:B, z_null = z0, z_alt = z1, p_null = ps0, p_alt = ps1), "Gaussian_pvals_100k.csv", row.names = FALSE)

# Plots
pdf("Figure4.pdf", width = 8, height = 4)
par(mfrow = c(1, 2))
par(cex = 1)
par(mar = c(4, 4, 2.4, 1), mgp = c(2.4, 0.7, 0))
plot(ecdf(ps0), col = 1, main = "Null", xlab = "p", ylab = "F(p)", lwd = 1.5, do.points = FALSE, verticals = TRUE, xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
abline(a = 0, b = 1, lty = 2, col = "grey40")
plot(ecdf(ps1), col = 1, main = "Alternative", xlab = "p", ylab = "F(p)", lwd = 1.5, do.points = FALSE, verticals = TRUE, xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
abline(a = 0, b = 1, lty = 2, col = "grey40")
dev.off()
