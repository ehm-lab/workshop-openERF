################################################################################
#
# Example code: HIA
#
# Data available from: https://doi.org/10.5281/zenodo.10288665
#
################################################################################

library(zen4R) # To download from Zenodo
library(arrow) # To efficiently read data
library(foreach) # For nice loops. Also used for parallelisation
library(dlnm) # To rebuild basis functions
library(dplyr) # For nice data management
library(mixmeta) # For the xpndMat function
library(lubridate) # For managing dates
library(viridis) # For nice color scales
library(purrr) # For flattening lists

#---------------------------
# Download data from Zenodo (done once)
#---------------------------

# List of data to download
filelist <- c("coefs.csv", "vcov.csv", "coef_simu.csv",
  "tmean_distribution.csv", "results.zip")

# Create folder
if (!dir.exists("data/zenodo")) dir.create("data/zenodo", recursive = T)

# Look at files already there
filedl <- setdiff(filelist, list.files("data/zenodo"))

# Download missing files (often necessary to increase timeout)
if (length(filedl) > 0) download_zenodo("10.5281/zenodo.10288665", 
  path = "data/zenodo", files = filedl, timeout = 300)

#------------------------------
# Parameters of the analysis
#------------------------------

#----- Changed according to the objective

# Age groups of interest
agegrps <- c("20-44", "45-64", "65-74", "75-84", "85+")

#----- Parameters from the epi analysis (not to be changed for this dataset)
# See https://doi.org/10.5281/zenodo.10288665 for details

# ERF parameters
varfun <- "bs" # Type of spline basis
varper <- c(10,75,90) # Percentile defining knots
vardegree <- 2 # Degree of spline

# Acceptable MMP range (can be changed)
mmprange <- c(25, 99)

#------------------------------
# Data loading
#------------------------------

#----- Temperature data for cities under evaluation

# Get new data
newtemp <- read.csv("data/tmean_bavaria_2225.csv")

# Cities that are in this dataset
cities <- unique(newtemp$URAU_CODE) |> sort()

#----- Loading information from Zenodo
# For each, keeping only the cities

# Loading spline bases coefficients: define ERFs
coefs <- read.csv("data/zenodo/coefs.csv") |> subset(URAU_CODE %in% cities)

# Loading variance-covariance matrices of coefficients: define uncertainty
# /!\ This table only contains the lower triangular part. Expanded later
vcovs <- read.csv("data/zenodo/vcov.csv") |> subset(URAU_CODE %in% cities)

# Loading generated coefficients from their distribution
# Useful to perform Monte-Carlo simulations for, e.g., health impact assessment
coefsim <- read_csv_arrow("data/zenodo/coef_simu.csv") |> subset(URAU_CODE %in% cities)

# Metadata to have details on cities and agegroups
metadata <- read.csv(unz("data/zenodo/results.zip", "cityage.csv")) |> 
  subset(URAU_CODE %in% cities) 

# temperature distribution
tdist <- read.csv("data/zenodo/tmean_distribution.csv", check.names = F) |> 
  subset(URAU_CODE %in% cities) 

#------------------------------
# Perform HIA
#------------------------------

# Loop through cities and agegroups
hia_res <- 
  foreach(city = cities, .final = function(x){names(x) <- cities; x}) %:%
  foreach(a = agegrps, .final = function(x){ names(x) <- agegrps; x}) %do% 
{
  
  # Extract coefficients
  coefi <- subset(coefs, URAU_CODE == city & agegroup == a) |>
    select(matches("b[[:digit:]]")) |>
    unlist()
  
  # Extract variance covariance
  vi <- subset(vcovs, URAU_CODE == city & agegroup == a) |>
    select(matches("v[[:digit:]]{2}")) |>
    unlist() |>
    xpndMat()
  
  # Simulated coefficients
  simi <- subset(coefsim, URAU_CODE == city & agegroup == a) |>
    select(matches("b[[:digit:]]")) |>
    as.matrix()
  
  # Description of city and age group
  metai <- subset(metadata, URAU_CODE == city & agegroup == a)
 
  # Temperature: ref distribution and HIA time series
  tdi <- subset(tdist, URAU_CODE == city)[-1] |> unlist()
  tnewi <- subset(newtemp, URAU_CODE == city)
  
  #----- Compute daily AN for this city and age-group
  
  # Knots (based on reference distribution)
  kni <- tdi[sprintf("%.1f%%", varper)]
  
  # Apply basis to new time series
  bvar <- onebasis(tnewi$tmean, fun = varfun, degree = vardegree, knots = kni,
    Boundary.knots = range(tdi))
  
  # Centre on MMT
  cenvec <- onebasis(metai$mmt, fun = varfun, degree = vardegree, 
    knots = kni, Boundary.knots = range(tdi))
  bvarcen <- scale(bvar, center = cenvec, scale = F)
  
  # Compute daily RR and AF
  rrday <- exp(bvarcen %*% coefi) # plot(tnewi$tmean, rrday)
  afday <- (rrday - 1)/rrday
  # afday <- (1 - exp(-bvarcen %*% coefi)) # This is an alternative computation
  
  # Compute daily AN 
  anday <- afday * metai$death / 365.25
  
  # Aggregate heat-related AN
  heatind <- tnewi$tmean > metai$mmt
  anyear <- tapply(anday[heatind], year(tnewi$date[heatind]), sum)
  
  #----- Simulated AN
  # Similar idea

  # Compute daily AN
  rrsim <- exp(bvarcen %*% t(simi))
  afsim <- (rrsim - 1)/rrsim
  ansim <- afsim * metai$death / 365.25
  
  # Aggregate annually each replication
  anyearsim <- apply(ansim[heatind,], 2, tapply, year(tnewi$date)[heatind], sum)
   
  #----- Also create crosspred object for plotting
  cpi <- crosspred(bvar, coef = coefi, vcov = vi, cen = metai$mmt, at = tdi,
    model.link = "log")
  
  #----- Return everything
  list(an = anyear, sims = anyearsim, erf = cpi, desc = metai)
}

#------------------------------
# Compute results for the three cities
#------------------------------

#----- Aggregate total results

# Sum ANs and simulation
fullAN <- lapply(hia_res, lapply, "[[", "an") |> list_flatten() |>
  Reduce(f = "+")
  
# Compute eCIs
simAN <- lapply(hia_res, lapply, "[[", "sims") |> list_flatten() |>
  Reduce(f = "+")
ciAN <- apply(simAN, 1, quantile, c(.025, .975)) |> t()
colnames(ciAN) <- c("low", "high")

# Compute historical totals
anhist <- sum(metadata$excess_heat_est)

#----- Plot

# Get years
years <- as.integer(rownames(fullAN))

# Plot estimated and CI
plot(years, fullAN, type = "b", col = 2, xlab = "Year", 
  ylab = "AN", pch = 16, lwd = 2, ylim = range(c(ciAN, anhist)), xaxt = "n")
axis(1, at = years)
segments(x0 = years, y0 = ciAN[,1], y1 = ciAN[,2], col = 2)

# Add historical level
abline(h = anhist, lty = 2)  


#------------------------------
# A look at ERFs
#------------------------------

# Color
pal <- viridis(length(agegrps), direction = -1)

# For cities
par(mfrow = rev(n2mfrow(length(cities))))

# Over cities
for (res in hia_res){
  
  # Initialise
  plot(res[[1]]$erf, ptype = "overall", col = pal[1], lwd = 2, 
    ci.arg = list(col = adjustcolor(pal[1], alpha = .2)),
    xlab = "Temperature", ylab = "RR", main = res[[1]]$desc$LABEL)
  
  # Add other age groups
  for (a in seq_along(agegrps)[-1]) lines(res[[a]]$erf, ptype = "overall", 
    col = pal[a], lwd = 2, ci = "area", 
    ci.arg = list(col = adjustcolor(pal[a], alpha = .2)))
  
  # Add legend
  legend("topleft", legend = agegrps, lwd = 2, col = pal, bty = "n")
}