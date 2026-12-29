# ==============================================================================
#
# Copas-Jackson worst-case bound and Henmi-Copas CI
#
# ==============================================================================

## sensitivity with p
cjh.pb <- function(dat = example1, p) {
  data <- data.frame(y = dat$y, si2 = dat$v)
  # meta-analysis without PB
  ma1 <- metafor::rma.uni(yi = y, vi = si2, data = data, method = "ML")
  theta.hat <- as.vector(ma1$b)
  w <- 1 / (data$si2 + ma1$tau2)
  sigma <- sqrt(data$si2 + ma1$tau2)
  wbar <- mean(w)
  N <- nrow(data)
  precision <- 1 / sqrt(data$si2 + ma1$tau2)

  ## Copas Jackson  worst-case bound
  u <- qnorm(p)
  bias <- with(data, 1 / p * dnorm(u) * sum(precision) / sum(precision^2))
  b.CJ.max <- theta.hat + bias
  b.CJ.min <- theta.hat - bias
  b.UB <- theta.hat + bias + qnorm(0.975) * ma1$se
  b.LB <- theta.hat - bias - qnorm(0.975) * ma1$se
  ## Henmi worst case CI
  optimci <- function(data, lambda, p, band = c("ub", "lb")) {
    band <- match.arg(band)

    e <- sapply(1:N, function(i) {
      e.function <- function(e) {
        pnorm(lambda * sigma[i] - e) + pnorm(-lambda * sigma[i] - e) - p
      }
      e <- uniroot(e.function, interval = c(-2, 2), extendInt = "downX")$root
      return(e)
    })

    B1 <- (1 / p) *
      mean(1 / sigma * (dnorm(lambda * sigma + e) - dnorm(lambda * sigma - e)))
    B2 <- mean(
      1 /
        sigma^2 *
        (1 +
          (1 / p) *
            ((lambda * sigma + e) *
              dnorm(lambda * sigma + e) -
              (lambda * sigma - e) * dnorm(lambda * sigma - e)))
    )

    if (band == "lb") {
      C <- -B1 - 1 / sqrt(N) * qnorm(0.975) * sqrt(B2 - B1^2)
    } else {
      C <- -B1 + 1 / sqrt(N) * qnorm(0.975) * sqrt(B2 - B1^2)
    }

    return(C)
  }

  ## optimization
  U <- optimize(
    optimci,
    interval = c(-10, 10),
    maximum = T,
    data = data,
    p = p,
    band = "ub"
  )$objective
  L <- optimize(
    optimci,
    interval = c(-10, 10),
    maximum = F,
    data = data,
    p = p,
    band = "lb"
  )$objective
  UB <- theta.hat + 1 / wbar * U
  LB <- theta.hat + 1 / wbar * L

  ## Henmi t statistics
  optimt <- function(data, lambda, p) {
    e <- sapply(1:N, function(i) {
      e.function <- function(e) {
        pnorm(lambda * sigma[i] - e) + pnorm(-lambda * sigma[i] - e) - p
      }
      e <- uniroot(e.function, interval = c(-2, 2), extendInt = "downX")$root
      return(e)
    })

    B1 <- (1 / p) *
      mean(1 / sigma * (dnorm(lambda * sigma + e) - dnorm(lambda * sigma - e)))
    B2 <- mean(
      1 /
        sigma^2 *
        (1 +
          (1 / p) *
            ((lambda * sigma + e) *
              dnorm(lambda * sigma + e) -
              (lambda * sigma - e) * dnorm(lambda * sigma - e)))
    )

    t <- abs(sqrt(N) * (wbar * theta.hat - B1) / sqrt(B2 - B1^2))

    return(t)
  }

  ## optimization
  t <- optimize(
    optimt,
    interval = c(-10, 10),
    maximum = F,
    data = data,
    p = p
  )$objective
  pv <- pnorm(-t) * 2

  result <- c(
    p = p,
    bias = bias,
    bias_L = b.CJ.min,
    bias_U = b.CJ.max,
    ci_L = LB,
    ci_U = UB,
    ci_cL = b.LB,
    ci_cU = b.UB,
    Tmin = t,
    P = pv
  )

  return(result)
}

# cjh.t = function(data = example1, p){
#
#   # META-ANALYSIS WITHOUT PB
#   ma1 <- rma.uni(yi = y, vi = si2, data = data, method = "ML")
#   theta.hat = as.vector(ma1$b)
#   w = 1/data$si2
#   sigma = sqrt(data$si2)
#   wbar = mean(w)
#   N = nrow(data)
#   precision = data$precision
#
#
#   ## HENMI-t
#   optimt = function(data, lambda, p){
#
#     e = sapply(1:N, function(i){
#       e.function = function(e) {pnorm(lambda*sigma[i]-e)+pnorm(-lambda*sigma[i]-e)-p}
#       e = uniroot(e.function, interval = c(-2,2), extendInt="downX")$root
#       return(e)
#     })
#
#     B1 = (1/p)*mean(1/sigma*(dnorm(lambda*sigma+e)-dnorm(lambda*sigma-e)))
#     B2 = mean(1/sigma^2*(1+(1/p)*((lambda*sigma+e)*dnorm(lambda*sigma+e)-(lambda*sigma-e)*dnorm(lambda*sigma-e))))
#
#     t = abs(sqrt(N)*(wbar*theta.hat-B1)/sqrt(B2-B1^2))
#
#     return(t)
#   }
#
#   ## optimization
#   t = optimize(optimt, interval=c(-10, 10), maximum = F, data=data, p=p)$objective
#   pv = pnorm(-t)*2
#
#   result = c(p = p, t.min = t, pv = pv)
#
#   return(result)
#
# }

## sensitivity with M
cjh.pb.M <- function(data = example1, M) {
  # META-ANALYSIS WITHOUT PB
  ma1 <- rma.uni(yi = y, vi = si2, data = data, method = "ML")
  theta.hat <- as.vector(ma1$b)
  w <- 1 / data$si2
  sigma <- sqrt(data$si2)
  wbar <- mean(w)
  N <- nrow(data)
  precision <- data$precision
  S <- N + M
  p <- N / S

  ## COPAS BIAS
  u <- qnorm(p)
  b.CJ.max <- with(data, {
    1 / p * dnorm(u) * sum(precision) / sum(precision^2)
  }) +
    theta.hat
  b.CJ.min <- with(
    data,
    -{
      1 / p * dnorm(u) * sum(precision) / sum(precision^2)
    }
  ) +
    theta.hat

  ## HENMI-CI
  optimci <- function(data, lambda, p, band = c("ub", "lb")) {
    band <- match.arg(band)

    e <- sapply(1:N, function(i) {
      e.function <- function(e) {
        pnorm(lambda * sigma[i] - e) + pnorm(-lambda * sigma[i] - e) - p
      }
      e <- uniroot(e.function, interval = c(-2, 2), extendInt = "downX")$root
      return(e)
    })

    B1 <- (1 / p) *
      mean(1 / sigma * (dnorm(lambda * sigma + e) - dnorm(lambda * sigma - e)))
    B2 <- mean(
      1 /
        sigma^2 *
        (1 +
          (1 / p) *
            ((lambda * sigma + e) *
              dnorm(lambda * sigma + e) -
              (lambda * sigma - e) * dnorm(lambda * sigma - e)))
    )

    if (band == "lb") {
      C <- -B1 - 1 / sqrt(N) * qnorm(0.975) * sqrt(B2 - B1^2)
    } else {
      C <- -B1 + 1 / sqrt(N) * qnorm(0.975) * sqrt(B2 - B1^2)
    }

    return(C)
  }

  ## optimization
  U <- optimize(
    optimci,
    interval = c(-10, 10),
    maximum = T,
    data = data,
    p = p,
    band = "ub"
  )$objective
  L <- optimize(
    optimci,
    interval = c(-10, 10),
    maximum = F,
    data = data,
    p = p,
    band = "lb"
  )$objective
  UB <- theta.hat + 1 / wbar * U
  LB <- theta.hat + 1 / wbar * L

  result <- c(p = p, b.min = b.CJ.min, b.max = b.CJ.max, ci.lb = LB, ci.ub = UB)

  return(result)
}

## T statistic and p value
cjh.t.M <- function(data = example1, M) {
  # META-ANALYSIS WITHOUT PB
  ma1 <- rma.uni(yi = y, vi = si2, data = data, method = "ML")
  theta.hat <- as.vector(ma1$b)
  w <- 1 / data$si2
  sigma <- sqrt(data$si2)
  wbar <- mean(w)
  N <- nrow(data)
  precision <- data$precision
  S <- N + M
  p <- N / S

  ## HENMI-t
  optimt <- function(data, lambda, p) {
    e <- sapply(1:N, function(i) {
      e.function <- function(e) {
        pnorm(lambda * sigma[i] - e) + pnorm(-lambda * sigma[i] - e) - p
      }
      e <- uniroot(e.function, interval = c(-2, 2), extendInt = "downX")$root
      return(e)
    })

    B1 <- (1 / p) *
      mean(1 / sigma * (dnorm(lambda * sigma + e) - dnorm(lambda * sigma - e)))
    B2 <- mean(
      1 /
        sigma^2 *
        (1 +
          (1 / p) *
            ((lambda * sigma + e) *
              dnorm(lambda * sigma + e) -
              (lambda * sigma - e) * dnorm(lambda * sigma - e)))
    )

    t <- abs(sqrt(N) * (wbar * theta.hat - B1) / sqrt(B2 - B1^2))

    return(t)
  }

  ## optimization
  t <- optimize(
    optimt,
    interval = c(-10, 10),
    maximum = F,
    data = data,
    p = p
  )$objective
  pv <- pnorm(-t) * 2

  result <- c(p = p, t.min = t, pv = pv)

  return(result)
}
