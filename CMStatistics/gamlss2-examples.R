library("gamlss2")

## -------------------------------------------------------------------
## Task 1: Analyze data with a distributional regression model
## -------------------------------------------------------------------

air <- subset(airquality, complete.cases(Ozone, Temp, Wind))

## Model both location and scale. The vertical bar separates the
## predictors for the two distribution parameters.
f <- Ozone ~ s(Temp) + s(Wind) | s(Temp)

m_NO <- gamlss2(f, data = air, family = NO)
m_GA <- gamlss2(f, data = air, family = GA)

model_comparison <- data.frame(
  model = c("Normal", "Gamma"),
  AIC = c(AIC(m_NO), AIC(m_GA)),
  BIC = c(BIC(m_NO), BIC(m_GA))
)
print(model_comparison)

## Check quantile residuals.
plot(m_GA, which = "resid")

## Conditional quantiles over temperature, holding wind fixed.
nd <- data.frame(
  Temp = seq(min(air$Temp), max(air$Temp), length.out = 100),
  Wind = median(air$Wind)
)
q <- quantile(
  m_GA,
  newdata = nd,
  probs = c(0.05, 0.5, 0.95)
)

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
  q,
  lwd = 2,
  lty = c(2, 1, 2),
  col = 4
)

## Probabilities.
nd_hot <- data.frame(Temp = c(70, 80, 90), Wind = min(air$Wind))
par_hot <- predict(m_GA, newdata = nd_hot)
pr_hot <- 1 - family(m_GA)$cdf(par_hot, y = 90)
print(data.frame(nd_hot, Pr_Ozone_above_90 = pr_hot))


## -------------------------------------------------------------------
## Task 2: Write a new response family
## -------------------------------------------------------------------

## Hyperbolic-secant location-scale family. Here sigma is the standard
## deviation. Analytical score and Hessian functions are deliberately
## omitted: gamlss2 constructs numerical derivatives for us.
HS <- function(...) {
  log_cosh <- function(x) {
    abs(x) + log1p(exp(-2 * abs(x))) - log(2)
  }

  fam <- list(
    family = "Hyperbolic Secant",
    names = c("mu", "sigma"),
    links = c(mu = "identity", sigma = "log"),

    pdf = function(par, y, log = FALSE, ...) {
      z <- pi * (y - par$mu) / (2 * par$sigma)
      log_pdf <- -log(2 * par$sigma) - log_cosh(z)
      if(log) log_pdf else exp(log_pdf)
    },

    cdf = function(par, y, lower.tail = TRUE, log.p = FALSE, ...) {
      z <- pi * (y - par$mu) / (2 * par$sigma)
      p <- ifelse(
        z < 0,
        2 / pi * atan(exp(z)),
        1 - 2 / pi * atan(exp(-z))
      )
      if(!lower.tail) p <- 1 - p
      if(log.p) log(p) else p
    },

    quantile = function(par, p, lower.tail = TRUE, log.p = FALSE, ...) {
      if(log.p) p <- exp(p)
      if(!lower.tail) p <- 1 - p
      par$mu + 2 * par$sigma / pi * log(tan(pi * p / 2))
    },

    random = function(par, n, ...) {
      p <- runif(n)
      par$mu + 2 * par$sigma / pi * log(tan(pi * p / 2))
    },

    support = c(-Inf, Inf),
    mean = function(par, ...) par$mu,
    variance = function(par, ...) par$sigma^2,

    initialize = list(
      mu = function(y, ...) rep(median(y), length(y)),
      sigma = function(y, ...) rep(sd(y), length(y))
    ),

    valid.response = function(x) is.numeric(x) && all(is.finite(x))
  )

  class(fam) <- "gamlss2.family"
  fam
}

## Check the distribution functions before fitting a model.
hs <- HS()

normalizing_constant <- integrate(
  function(y) hs$pdf(list(mu = 0, sigma = 1), y),
  lower = -Inf,
  upper = Inf
)$value

p_check <- seq(0.01, 0.99, length.out = 99)
q_check <- hs$quantile(list(mu = 0.4, sigma = 1.3), p_check)
p_back <- hs$cdf(list(mu = 0.4, sigma = 1.3), q_check)

plot(p_back, p_check)
abline(0, 1)

## Simulate a response whose location and scale both depend on x.
set.seed(1328)
n <- 300
x <- runif(n, -2, 2)
mu <- 0.5 + sin(pi * x / 2)
sigma <- exp(-0.5 + 0.3 * x)
y <- hs$random(list(mu = mu, sigma = sigma), n)
d <- data.frame(y = y, x = x)

m <- gamlss2(
  y ~ s(x) | s(x),
  data = d,
  family = HS
)

nd <- data.frame(x = seq(-2, 2, length.out = 80))
par <- predict(m, newdata = nd)
q <- quantile(m, newdata = nd, probs = seq(0.01, 0.99, by = 0.01))

plot(x, y)
matlines(nd$x, q, lwd = 2, lty = 1,
  col = adjustcolor(4, 0.3))
lines(nd$x, mean(m, newdata = nd), lwd = 2)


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
  family = NO
)

coef(m, full = TRUE)
plot(m)

nd <- data.frame(x = seq(-1, 1, length.out = 100))

plot(x, y)
lines(nd$x, mean(m, newdata = nd), col = 4, lwd = 2)

