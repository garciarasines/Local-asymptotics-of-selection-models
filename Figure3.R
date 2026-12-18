# Parameters
t = 1
mu0 = 0
sigma20 = 1
n1 = 20
n2 = 20
n = n1 + n2
gamma1 = n1/n
gamma2 = n2/n
M = 5e5
stopifnot(n1 > 1, n2 > 1, sigma20 > 0, t > 0)

# Selection function

# Write (y, v) in terms of (z1, z2) for a true parameter (mu0, sigma20)
z_inv_1 = function(z1) mu0 + z1/sqrt(n)
z_inv_2 = function(z1, z2) sigma20 + z2/sqrt(n) - z1^2/n

# Given (y, v), let R = sqrt(n*v). Then y1 = y + sqrt(gamma2/n1)*R*u and n1*v1 = R^2*(1 - u^2)*B,
# where (1 + u)/2 ~ Beta(d, d) and B ~ Beta(a, b) are independent
a = (n1 - 1)/2
b = (n2 - 1)/2
d = (n - 2)/2

# Selection function. Selection condition is y1 > t*sqrt(v1/n1)
# In terms of (u, B) this is s > 0 and B < n1*s^2/(t^2*(1 - u^2)), with s = sqrt(n1)*y/R + sqrt(gamma2)*u
# p_star is extended by zero when v <= 0
p_star = function(z){
  y = z_inv_1(z[1])
  v = z_inv_2(z[1], z[2])
  if (v <= 0) return(0)
  R = sqrt(n*v)
  integrand = function(u){
    s = sqrt(n1)*y/R + sqrt(gamma2)*u
    bound = n1*pmax(s, 0)^2/(t^2*(1 - u^2))
    pbeta(bound, a, b)*dbeta((1 + u)/2, d, d)/2
  }
  integrate(integrand, -1, 1, rel.tol = 1e-9, abs.tol = 1e-11, subdivisions = 300)$value
}

# True selection probability

# Exact selection probability. Q = n1*v1/sigma2 ~ chi-square(n1 - 1) is independent of y1 ~ N(mu, sigma2/n1)
varphi = function(h) {
  mu = mu0 + h[1]/sqrt(n)
  sigma2 = sigma20 + h[2]/sqrt(n)
  stopifnot(sigma2 > 0)
  integrand = function(q) pnorm(sqrt(n1/sigma2)*mu - t*sqrt(q/n1))*dchisq(q, df = n1 - 1)
  integrate(integrand, 0, Inf, rel.tol = 1e-11)$value
}

varphi0 = varphi(c(0, 0))
varphi_ratio = function(h) varphi(h)/varphi0

# Independent check against the noncentral t distribution. The t statistic here uses the MLE variance
check_exact = function(h) {
  mu = mu0 + h[1]/sqrt(n)
  sigma2 = sigma20 + h[2]/sqrt(n)
  ref = pt(t*sqrt((n1 - 1)/n1), df = n1 - 1, ncp = sqrt(n1/sigma2)*mu, lower.tail = F)
  stopifnot(abs(varphi(h) - ref) < 1e-8)
}

# Asymptotic selection probability

# Z ~ N(h, FI_inv) with FI_inv = diag(sigma20, 2*sigma20^2). Use common random numbers at all h
# e1, e2: Samples of Z - h, so that Z = h + (e1, e2)
# u, B: Samples of the variables in p_star, so that given Z the selection condition is sqrt(n1)*y > R*k
# The selection indicator is extended by zero when v <= 0
set.seed(123)
e1 = rnorm(M, sd = sqrt(sigma20))
e2 = rnorm(M, sd = sqrt(2)*sigma20)
u = 2*rbeta(M, d, d) - 1
B = rbeta(M, a, b)
k = t*sqrt((1 - u^2)*B/n1) - sqrt(gamma2)*u
varphi_star = function(h){
  z1 = e1 + h[1]
  z2 = e2 + h[2]
  y = z_inv_1(z1)
  v = z_inv_2(z1, z2)
  mean((v > 0) & (sqrt(n1)*y > sqrt(pmax(n*v, 0))*k))
}

varphi_star0 = varphi_star(c(0, 0))
varphi_star_ratio = function(h) varphi_star(h)/varphi_star0


# Curves

# p_star along z1 with z2 = 0, and along z2 with z1 = 1
z1s = seq(-1, 5, length.out = 1e3)
z2 = 0
p_star_z1 = sapply(z1s, function(z1) p_star(c(z1, z2)))

z2s = seq(-1, 5, length.out = 1e3)
z1 = 1
p_star_z2 = sapply(z2s, function(z2) p_star(c(z1, z2)))
stopifnot(all(is.finite(c(p_star_z1, p_star_z2))), min(p_star_z1, p_star_z2) >= 0, max(p_star_z1, p_star_z2) <= 1 + 1e-9)

# Log selection probability ratios along h1 with h2 = 0, and along h2 with h1 = 1. The grids include 0 and 1
h1s = sort(unique(c(seq(-1, 5, length.out = 50), 0, 1)))
h2 = 0
invisible(sapply(h1s, function(h1) check_exact(c(h1, h2))))
log_ratio_h1 = log(sapply(h1s, function(h1) varphi_ratio(c(h1, h2))))
log_ratio_star_h1 = log(sapply(h1s, function(h1) varphi_star_ratio(c(h1, h2))))

h2s = sort(unique(c(seq(-1, 5, length.out = 50), 0, 1)))
h1 = 1
invisible(sapply(h2s, function(h2) check_exact(c(h1, h2))))
log_ratio_h2 = log(sapply(h2s, function(h2) varphi_ratio(c(h1, h2))))
log_ratio_star_h2 = log(sapply(h2s, function(h2) varphi_star_ratio(c(h1, h2))))

cat("Exact and Gaussian selection probabilities at h = 0:", varphi0, varphi_star0, "\n")


# Plot
pdf("Figure3.pdf", width = 6, height = 6)
par(mfrow = c(2, 2))
par(cex = 1)
par(mar = c(3.5, 3.5, 1, 0.5), mgp = c(2.2, 0.7, 0))

plot(z1s, p_star_z1, xlab = expression(z[1]), ylab = "p*", type = "l", lty = 2, lwd = 2)

plot(z2s, p_star_z2, xlab = expression(z[2]), ylab = "p*", type = "l", lty = 2, lwd = 2)

plot(h1s, log_ratio_h1, ylim = range(log_ratio_h1, log_ratio_star_h1), xlab = expression(h[1]), ylab = "r/r*", type = "l", lty = 1, lwd = 2, col = "grey60")
lines(h1s, log_ratio_star_h1, lwd = 2)

plot(h2s, log_ratio_h2, ylim = range(log_ratio_h2, log_ratio_star_h2), xlab = expression(h[2]), ylab = "r/r*", type = "l", lty = 1, lwd = 2, col = "grey60")
lines(h2s, log_ratio_star_h2, lwd = 2)
dev.off()
