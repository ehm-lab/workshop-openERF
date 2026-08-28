################################################################################
#
# Application
#
################################################################################

library(dlnm)
library(splines)
library(viridis)

#------------------
# Data loading
#------------------

# Load the data, with appropriate classes
d <- read.csv("code/Milano.csv", check.names = "F",
  colClasses = c(date = "Date"))

#------------------
# Parameters
#------------------

#----- "Main" crossbasis parameters

# Temperature dimension
varfun <- "bs"
vardeg <- 2
varkn <- quantile(d$tmean, c(.1, .75, .9))

# Lag dimension
lag <- 21
lagfun <- "ns"
lagkn <- logknots(lag, nk = 2)

# For prediction
at <- quantile(d$tmean, 
  c(seq(0, 1, by = .1), 2:98, seq(99, 100, by = .1)) / 100)

#------------------
# Fit a model to get coefficients
#------------------

# Define crossbasis
cb <- crossbasis(d$tmean, lag = lag, 
  argvar = list(fun = varfun, knots = varkn, degree = vardeg),
  arglag = list(fun = lagfun, knots = lagkn))

# Time confounding
tc <- ns(d$date, df = round(NROW(d) * 7/365.25))

# Fit model
y <- d[["deaths_85+"]]
mod <- glm(y ~ cb + dow + tc, family = "quasipoisson", data = d)

# Reduce coefficients
cr <- crossreduce(cb, mod)

#------------------
# Plot
#------------------

# Bases
ob <- onebasis(at, fun = varfun, knots = varkn, degree = vardeg)

# layout(1:3, height = c(.45, .45, .1))
par(mfrow = c(2, 1))

# Plot
matplot(at, ob, type = "l", col = viridis(5), lty = 1, lwd = 2, 
  xlab = "Temperature", ylab = "Basis")
abline(h = 0)
abline(v = varkn, lty = 2)

# Plot with coefficients
matplot(at, t(apply(ob, 1, "*", coef(cr))), col = viridis(5), lty = 1, lwd = 2, 
  xlab = "Temperature", ylab = "Fit", type = "l",
  ylim = range(c(t(apply(ob, 1, "*", coef(cr))), coef(cr))))
points(at[apply(ob, 2, which.max)], coef(cr), pch = 16, col = viridis(5))
abline(h = 0)
lines(at, ob %*% coef(cr), lwd = 4)
points(at[apply(ob, 2, which.max)], coef(cr), pch = 16, col = viridis(5),
  cex = 1.5)
segments(x0 = at[apply(ob, 2, which.max)], y0 = 0, y1 = coef(cr), 
  col = viridis(5), lty = 2)

# Add legend
# par(mar = c(0, 0, 0, 0))
# plot.new()
# legend("center", legend = c("Bases", "Coefficients", "Fitted curve"), 
#   lwd = c(2, NA, 4), pch = c(NA, 16, NA), col = c(viridis(1), viridis(1), 1),
#   horiz = T)

dev.print(png, filename = "images/splines.png", units = "in", res = 200,
  width = 5, height = 8)


#------------------
# Other bases
#------------------

# Polynomials
polb <- onebasis(at, fun = "poly", degree = 5)

# Strata
strb <- onebasis(at, fun = "strata", df = 5, int = T)

# Plot
par(mfrow = c(1, 2))

matplot(at, polb, type = "l", col = viridis(ncol(polb)), lty = 1, lwd = 2, 
  xlab = "Temperature", ylab = "Basis", main = "Polynomials")
abline(h = 0)

matplot(at, strb, type = "l", col = viridis(ncol(strb)), lty = 1, lwd = 2, 
  xlab = "Temperature", ylab = "Basis", main = "Strata")
abline(h = 0)

dev.print(png, filename = "images/bases.png", units = "in", res = 200,
  width = 10, height = 5)


#------------------
# Illustrate covariance matrix
#------------------

# Extract vcov
v <- vcov(cr)

# Plot
library(corrplot)
corrplot(v, is.corr = F, type = "lower", method = "number", col = 1, 
  cl.pos = "n")
dev.print(png, filename = "images/vcov.png", 
  units = "in", width = 5, height = 5, res = 200)
