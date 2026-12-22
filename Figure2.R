# Parameters
n = 40
theta = 2
t = 0.5
sigmaW = 1
y_bar = 1/theta
u = 3.8

# p_star functions
p_star = function(z, type){
  if (type == "det"){
    return(as.numeric(z > theta^2*sqrt(n)*(1/theta - t)))
  } else if (type == "carving"){
    # z >= sqrt(n)*theta corresponds to y_bar <= 0, where p_star is set to zero
    if (z >= sqrt(n)*theta) return(0)
    a = (2/theta - 2*z/(sqrt(n)*theta^2))
    # The first-half mean cannot exceed a = 2*y_bar, so selection is certain when a <= t
    if (a <= t) return(1)
    K = 2*(sqrt(n)*theta^2)^(n-1)*(gamma(n)/gamma(n/2)^2)*2^(-n)
    f = Vectorize(function(x) (x*(a-x))^(n/2 - 1))
    return(K*(integrate(f, 0, t)$value)/(sqrt(n)*theta - z)^(n-1))
  } else if (type == "rand"){
    return(exp(pnorm((sqrt(n)/sigmaW)*(t - 1/theta) + z/(sigmaW*theta^2), log.p = T)))
  } else if (type == "cond"){
    return(exp(dnorm(u - sqrt(n)/theta + z/theta^2, sd = sigmaW, log = T)))
  }
}

# Selection probability ratios
varphi = function(theta, type){
  if (type == "det"){
    return(pgamma(t, shape = n, rate = theta*n))
  } else if (type == "carving"){
    return(pgamma(t, shape = n/2, rate = theta*n/2))
  } else if (type == "rand"){
    integrand = Vectorize(function(w) pgamma(t - w/sqrt(n), shape = n, rate = n*theta)*dnorm(w, sd = sigmaW))
    return(integrate(integrand, -4*sigmaW, 4*sigmaW)$value)
  } else if (type == "cond"){
    integrand = Vectorize(function(w) exp(dgamma(u - w, shape = n, rate = sqrt(n)*theta, log = T) + dnorm(w, sd = sigmaW, log = T)))
    return(integrate(integrand, -4*sigmaW, 4*sigmaW)$value)
  }
}
varphi_ratio = function(h, type) varphi(theta + h/sqrt(n), type)/varphi(theta, type)
# Z ~ N(h, theta^2), so the range of integration is centred at h rather than at 0
# Under deterministic selection p_star jumps from 0 to 1 at z0, so the integral starts there
varphi_star = function(h, type){
  integrand = Vectorize(function(z) dnorm(z, mean = h, sd = theta)*p_star(z, type))
  lower = h - 10*theta
  if (type == "det") lower = max(lower, theta^2*sqrt(n)*(1/theta - t))
  return(integrate(integrand, lower, h + 10*theta)$value)
}
varphi_star_ratio = function(h, type) varphi_star(h, type)/varphi_star(0, type)

# Plots
hs = seq(-2, 2, length.out = 1e2)

# Exact (grey) and approximate (black) log ratios for one type of selection. The y range covers both curves
plot_type = function(type){
  r = log(sapply(hs, function(h) varphi_ratio(h, type)))
  r_star = log(sapply(hs, function(h) varphi_star_ratio(h, type)))
  plot(hs, r, type = "l", lwd = 2, xlab = "h", ylab = "r/r*", col = 8, ylim = range(r, r_star))
  lines(hs, r_star, lwd = 2)
}

pdf("Figure2.pdf", width = 6, height = 6)
par(mfrow = c(2, 2))
par(cex = 1)
par(mar = c(3.5, 3.5, 1, 0.5), mgp = c(2.2, 0.7, 0))
plot_type("det")
plot_type("carving")
plot_type("rand")
plot_type("cond")
dev.off()
