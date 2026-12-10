library("gamlss2")
library("gamlss.dist")
library("topmodels")
library("WeatherGermany")
library("stars")

data("storms", package = "WeatherGermany")
data("ElevationGermany", package = "WeatherGermany")

## -------------------------------------------------------------------
## Task 1: Analyze data with a distributional regression model
## -------------------------------------------------------------------

air <- subset(airquality, complete.cases(Ozone, Temp, Wind))

## Model both location and scale. The vertical bar separates the
## predictors for the two distribution parameters.
f <- Ozone ~ s(Temp) + s(Wind) | s(Temp)

m_NO <- gamlss2(f, data = air, family = Normal)
m_GA <- gamlss2(f, data = air, family = Gamma)

model_comparison <- data.frame(
  model = c("Normal", "Gamma"),
  AIC = c(AIC(m_NO), AIC(m_GA)),
  BIC = c(BIC(m_NO), BIC(m_GA))
)
print(model_comparison)

## Check quantile residuals.
plot(m_GA, which = "resid")

## with topmodels
rootogram(m_GA)
wormplot(m_GA)

## Conditional quantiles over temperature, holding wind fixed.
nd <- data.frame(
  Temp = seq(min(air$Temp), max(air$Temp), length.out = 100),
  Wind = median(air$Wind)
)
nd$dist <- predict(m_GA, newdata = nd)
nd$q <- quantile(nd$dist, probs = c(0.05, 0.5, 0.95))

plot(
  Ozone ~ Temp,
  data = air,
  pch = 19,
  col = gray(0.1, alpha = 0.3),
  xlab = "Temperature (degrees F)",
  ylab = "Ozone (ppb)"
)
matlines(
  nd$Temp,
  nd$q,
  lwd = 2,
  lty = c(2, 1, 2),
  col = 4
)

## Probabilities.
nd_hot <- data.frame(Temp = c(70, 80, 90), Wind = min(air$Wind))
dist_hot <- predict(m_GA, newdata = nd_hot)
pr_hot <- 1 - cdf(dist_hot, 90)
print(data.frame(nd_hot, Pr_Ozone_above_90 = pr_hot))


## -------------------------------------------------------------------
## Task 2: Write a new response family
## -------------------------------------------------------------------

## Hyperbolic-secant location-scale distribution. Here sigma is the standard
## deviation. Analytical score and Hessian functions are deliberately
## omitted: distributions3 constructs numerical derivatives for us.
HyperbolicSecant <- function(mu = 0, sigma = 1)
{
  if(!is.numeric(mu)) 
    mu <- as.numeric(mu)
  if(!is.numeric(sigma)) 
    sigma <- as.numeric(sigma)
  stopifnot(`parameter lengths do not match (only scalars are allowed to be recycled)` = length(mu) == length(sigma) | length(mu) == 1 | length(sigma) == 1, 
    `parameter 'sigma' must be in [0, Inf]` = all(sigma >= 0, na.rm = TRUE))
  d <- data.frame(mu = mu, sigma = sigma)
  class(d) <- c("HyperbolicSecant", "distribution")
  d
}

log_cosh <- function(x) {
  abs(x) + log1p(exp(-2 * abs(x))) - log(2)
}

dHyperbolicSecant <- function(par, y, log = FALSE, ...) {
  z <- pi * (y - par$mu) / (2 * par$sigma)
  log_pdf <- -log(2 * par$sigma) - log_cosh(z)
  if(log) log_pdf else exp(log_pdf)
}

pHyperbolicSecant <- function(par, y, lower.tail = TRUE, log.p = FALSE, ...) {
  z <- pi * (y - par$mu) / (2 * par$sigma)
  p <- ifelse(
    z < 0,
    2 / pi * atan(exp(z)),
    1 - 2 / pi * atan(exp(-z))
  )
  if(!lower.tail) p <- 1 - p
  if(log.p) log(p) else p
}

qHyperbolicSecant <- function(par, p, lower.tail = TRUE, log.p = FALSE, ...) {
  if(log.p) p <- exp(p)
  if(!lower.tail) p <- 1 - p
  par$mu + 2 * par$sigma / pi * log(tan(pi * p / 2))
}

rHyperbolicSecant <- function(par, n, ...) {
  p <- runif(n)
  par$mu + 2 * par$sigma / pi * log(tan(pi * p / 2))
}

pdf.HyperbolicSecant <- function(d, x, drop = TRUE, elementwise = NULL, ...) 
{
  FUN <- function(at, d) dHyperbolicSecant(d, y = at, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "density",
    drop = drop, elementwise = elementwise)
}

cdf.HyperbolicSecant <- function(d, x, drop = TRUE, elementwise = NULL, ...) 
{
  FUN <- function(at, d) pHyperbolicSecant(d, y = at, ...)
  apply_dpqr(d = d, FUN = FUN, at = x, type = "probability", 
    drop = drop, elementwise = elementwise)
}

quantile.HyperbolicSecant <- function(x, probs, drop = TRUE,
  elementwise = NULL, ...) 
{
  FUN <- function(at, d) qHyperbolicSecant(d, p = at, ...)
  apply_dpqr(d = x, FUN = FUN, at = probs, type = "quantile", 
    drop = drop, elementwise = elementwise)
}

random.HyperbolicSecant <- function(x, n = 1L, drop = TRUE, ...) 
{
  FUN <- function(at, d) rHyperbolicSecant(d, n = at, ...)
  apply_dpqr(d = x, FUN = FUN, at = n, type = "random", drop = drop)
}

mean.HyperbolicSecant <- function(x, ...) setNames(x$mu, names(x))
variance.HyperbolicSecant <- function(x, ...) setNames(x$sigma^2, names(x))

support.HyperbolicSecant <- function(d, drop = TRUE, ...) 
{
  min <- rep(-Inf, length(d))
  max <- rep(Inf, length(d))
  make_support(min, max, d, drop = drop)
}

family.HyperbolicSecant <- function(object, links = NULL, initialize = NULL, ...) 
{
  if(is.null(links)) 
    links <- c(mu = "identity", sigma = "log")
  if(is.null(initialize)) {
    initialize <- list(mu = function(y, ...) y/2 + mean(y)/2, 
      sigma = function(y, ...) 0 * y + sd(y))
  }
  if(isFALSE(initialize)) 
    initialize <- NULL
  NextMethod(object, links = links, initialize = initialize,
    valid_response = function(x) is.numeric(x) && all(is.finite(x)), ...)
}

normalizing_constant <- integrate(
  function(y) dHyperbolicSecant(list(mu = 0, sigma = 1), y),
  lower = -Inf,
  upper = Inf
)$value

p_check <- seq(0.01, 0.99, length.out = 99)
q_check <- qHyperbolicSecant(list(mu = 0.4, sigma = 1.3), p_check)
p_back <- pHyperbolicSecant(list(mu = 0.4, sigma = 1.3), q_check)

plot(p_back, p_check)
abline(0, 1)

## Simulate a response whose location and scale both depend on x.
set.seed(1328)

n <- 300
x <- runif(n, -2, 2)

dist <- HyperbolicSecant(
  mu = 10 + 2 * sin(pi * x / 2),
  sigma = exp(-0.5 + 0.3 * x)
)

y <- random(dist, 1)

d <- data.frame(x = x, y = y)

m <- gamlss2(
  y ~ s(x) | s(x),
  data = d,
  family = HyperbolicSecant,
  criterion = "bic"
)

nd <- data.frame(x = seq(-2, 2, length.out = 80))
nd$dist <- predict(m, newdata = nd)
nd$q <- quantile(nd$dist, probs = seq(0.01, 0.99, by = 0.01))

plot(x, y)
matlines(nd$x, nd$q, lwd = 2, lty = 1,
  col = adjustcolor(4, 0.3))
lines(nd$x, mean(nd$dist), lwd = 2)


## -------------------------------------------------------------------
## Task 3: Implement a simple special model term
## -------------------------------------------------------------------

## The function name user() is a registered hook in gamlss2. Our
## object receives its own class so S3 dispatch can find our methods.
user <- function(x, degree = 2) {
  variable <- deparse(substitute(x))
  term <- list(
    x = as.numeric(x),
    variable = variable,
    degree = degree,
    term = variable,
    label = sprintf("user(%s, degree = %s)", variable, degree)
  )
  class(term) <- c("special", "tutorial_poly")
  term
}

## Fit the term to the current working response z using working weights w.
special_fit.tutorial_poly <- function(x, z, w, ...) {
  X <- outer(x$x, seq_len(x$degree), `^`)
  X <- cbind("(Intercept)" = 1, X)
  fit <- lm.wfit(X, z, w)
  XWX <- crossprod(X * w, X)
  V <- chol2inv(chol(XWX))
  center <- colMeans(X)
  fitted_values <- drop(X %*% fit$coefficients)
  shift <- drop(center %*% fit$coefficients)

  rval <- list(
    fitted.values = fitted_values - shift,
    coefficients = fit$coefficients,
    vcov = V,
    center = center,
    variable = x$variable,
    degree = x$degree,
    shift = shift,
    edf = x$degree
  )
  class(rval) <- "tutorial_poly_fitted"
  rval
}

## Predict the fitted contribution for new data.
special_predict.tutorial_poly_fitted <- function(
    x, data, se.fit = FALSE, level = 0.95, ...) {
  new_x <- data[[x$variable]]
  X <- outer(new_x, seq_len(x$degree), `^`)
  X <- cbind("(Intercept)" = 1, X)
  X <- sweep(X, 2L, x$center, FUN = "-")
  p <- drop(X %*% x$coefficients)
  if(se.fit) {
    se <- sqrt(pmax(0, rowSums((X %*% x$vcov) * X)))
    critical <- qnorm(1 - (1 - level) / 2)
    p <- data.frame(
      fit = p,
      lower = p - critical * se,
      upper = p + critical * se
    )
  }
  p
}

## Test the term on a cubic signal.
set.seed(6020)
n <- 250
x <- runif(n, -1, 1)
mu <- 1 + 1.2 * x - 0.8 * x^2 + 0.5 * x^3
y <- mu + rnorm(n, sd = 0.25)
d <- data.frame(y = y, x = x)

m <- gamlss2(
  y ~ user(x, degree = 3),
  data = d,
  family = Normal
)

coef(m, full = TRUE)
plot(m)

nd <- data.frame(x = seq(-1, 1, length.out = 100))

plot(x, y)
lines(nd$x, mean(predict(m, newdata = nd)), col = 4, lwd = 2)


## -------------------------------------------------------------------
## Task 4: Count Regression for Severe Storms
## -------------------------------------------------------------------

## load the storms data
data("storms", package = "WeatherGermany")
data("ElevationGermany", package = "WeatherGermany")

## subset without Zugspitze
d <- subset(storms, alt < 2900)

## visualize count distribution
tab <- prop.table(table(d$counts))
barplot(tab * 100, xlab = "#Storms", ylab = "Frequencies (%)")

## find a suitable count distribution
ff <- find_family(d$count,
  families = available_families(type = "discrete"))

print(ff)

## fit a NBI model and inspect the rootogram
m1 <- gamlss2(counts ~ 1, data = d, family = NBI)
rootogram(m1)

## full model formula
f <- counts ~ s(alt) + s(lon, lat, k = 100) | .

## estimate spatial count model
m2 <- gamlss2(f, data = d, family = NBI, maxit = 100)
m3 <- gamlss2(f, data = d, family = NBI, maxit = 100, criterion = "bic")

## compare estimated alt effects
plot(c(m2, m3))

## check model with rootogram
rootogram(m2)
rootogram(m3)

## and wormplots
wormplot(m2)
points(wormplot(m3, plot = FALSE), col = 2)

## predict probability of more than 2 counts
nd <- as.data.frame(ElevationGermany)
nd <- na.omit(nd)
names(nd) <- c("lon", "lat", "alt")

dist2 <- predict(m2, newdata = nd)
dist3 <- predict(m3, newdata = nd)

nd$prob2 <- 1 - cdf(dist2, 2)
nd$prob3 <- 1 - cdf(dist3, 2)

nd_sf <- st_as_sf(nd,
  coords = c("lon", "lat"),
  crs = st_crs(ElevationGermany))

plot(nd_sf)

