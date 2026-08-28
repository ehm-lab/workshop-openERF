################################################################################
#
# Example code: exporting ERFs
#
################################################################################

# Analysis packages
library(dlnm); library(splines); library(mixmeta); library(MASS)

# Convenience packages
library(arrow); library(tibble); library(dplyr)

#------------------
# Main analysis: two-stage analysis
#------------------
# Analysis can be anything as long as we get coefs (and vcov)

#----- Data

# Load the data
d <- read.csv("data/Milano.csv", check.names = "F",
  colClasses = c(date = "Date"))

# Outcome variables
yvars <- grep("deaths", names(d), value = T)
agegroups <- gsub("deaths_", "", yvars)

#----- Parameters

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

# Number of simulations
nsim <- 50

#----- First-stage

# Define crossbasis
cb <- crossbasis(d$tmean, lag = lag, 
  argvar = list(fun = varfun, knots = varkn, degree = vardeg),
  arglag = list(fun = lagfun, knots = lagkn))

# Loop over age groups
results <- vector("list", length(yvars))
for (a in seq_along(yvars)){
  
  # Extract outcome
  y <- d[[yvars[a]]]
  
  # Fit model
  mod <- glm(y ~ cb + dow + ns(d$date, df = 11*7), data = d, 
    family = "quasipoisson")
  
  # Reduce crossbasis to overall cumulative
  cr <- crossreduce(cb, mod)
  
  # Extract results
  results[[a]] <- list(coefs = coef(cr), vcov = vcov(cr))
}

#----- Second-stage

# Extract coefs and vcov
coefs <- sapply(results, "[[", "coefs") |> t()
vcovs <- lapply(results, "[[", "vcov")

# Fit meta-analysis model
metamod <- mixmeta(coefs, S = vcovs, random = ~ 1|agegroups)

# Compute BLUPs
blups <- blup(metamod, vcov = T)

#------------------
# ERF export
#------------------

# For a more comprehensive example: https://github.com/PierreMasselot/Paper--2023--LancetPH--EUcityTRM/blob/main/15_ResultsExport.R

# Create folder
if(!dir.exists("output")) dir.create("output")

#----- Export coefficients

# Coefs into data.frame
coefdf <- data.frame(agegroup = agegroups, sapply(blups, "[[", "blup") |> t())

# Export
write.csv(coefdf, "output/coefs.csv", row.names = F)

#----- Export variance-covariance

# Variance-covariance -> we only keep lower triangular matrix
vechvcov <- sapply(blups, \(x) vechMat(x$vcov)) |> t()

# Names 
trimat <- lower.tri(blups[[1]]$vcov, diag = T)
colnames(vechvcov) <-  sprintf("v%i%i", row(blups[[1]]$vcov)[trimat], 
  col(blups[[1]]$vcov)[trimat])

# Vcovs into data.frame
vcovdf <- data.frame(agegroup = agegroups, vechvcov)

# Export
write.csv(coefdf, "output/vcovs.csv", row.names = F)

#----- Simulations

# A more complete example: https://github.com/PierreMasselot/RiskExtrapolation/blob/main/28_Uncertainty.R

# Simulate fixed effects
fixsimu <- mvrnorm(nsim, coef(metamod), vcov(metamod))

# Simulate from BLUP residuals (the random effects part)
blupsres <- blup(metamod, type = "residual", vcov = T)
ransimu <- lapply(blupsres, \(x) mvrnorm(nsim, x$blup, x$vcov))

# Add fixed effects and random effects
simulated <- lapply(ransimu, "+", fixsimu)

# Put into nice data.frame
simudf <- lapply(simulated, 
    \(x) as.data.frame(x) |> rownames_to_column(var = "sim")) |>
  bind_rows(.id = "agegroup")

# Export
write.csv(simudf, "output/simulations.csv", row.names = F)

#----- Other components to potentially export

# Outcome summary
baseline <- sapply(d[yvars], summary) |> t()
basedf <- as.data.frame(baseline) |> rownames_to_column(var = "agegroup")
write.csv(basedf, "output/baseline_deaths.csv", row.names = F)

# Exposure distribution
tdist <- quantile(d$tmean, 
  c(seq(0, 1, by = .1), 2:98, seq(99, 100, by = .1)) / 100)
tdf <- enframe(tdist, name = "percentile", value = "tmean")
tdf$percentile <- gsub("%", "", tdf$percentile) |> as.numeric()
write.csv(tdf, "output/tdist.csv", row.names = F)

#----- Other ways to export 

# As a R file: no need to bother doing a nice data.frame
saveRDS(tdist, "output/tdist.RDS")

# As parquet file: useful for large files like simulations
write_parquet(simudf, "output/simulations.parquet")

#------------------
# Uploading
#------------------

# https://sandbox.zenodo.org
