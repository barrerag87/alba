# Autor: Rodrigo Barrera
# Replicacion minima de la tabla Lalonde del articulo ALBA.

set.seed(1987)

packages <- c("MatchIt", "quadprog", "cluster", "optmatch")

missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing) > 0) {
  install.packages(missing, dependencies = TRUE, quiet = TRUE)
}

invisible(lapply(packages, library, character.only = TRUE))

# -----------------------------------------------------------------------------
# Datos y especificacion
# -----------------------------------------------------------------------------

data("lalonde", package = "MatchIt")
dat <- as.data.frame(lalonde)

if ("race" %in% names(dat)) {
  race <- tolower(as.character(dat$race))
  dat$black <- as.integer(race == "black")
  dat$hispan <- as.integer(race %in% c("hispan", "hispanic"))
}

xvars <- c("age", "educ", "black", "hispan", "married", "nodegree", "re74", "re75")
yvar <- "re78"
wvar <- "treat"
ps_formula <- reformulate(xvars, response = wvar)

# -----------------------------------------------------------------------------
# Utilidades
# -----------------------------------------------------------------------------

wmean <- function(x, w) sum(x * w) / sum(w)

balance <- function(weights) {
  treated <- dat[[wvar]] == 1
  control <- !treated
  smd <- vapply(xvars, function(v) {
    numerator <- wmean(dat[[v]][treated], weights[treated]) -
      wmean(dat[[v]][control], weights[control])
    numerator / sd(dat[[v]][treated])
  }, numeric(1))
  c(mean_smd = mean(abs(smd)), max_smd = max(abs(smd)))
}

ess_control <- function(weights) {
  w <- weights[dat[[wvar]] == 0]
  w <- w[w > 0]
  sum(w)^2 / sum(w^2)
}

standardize <- function(x) {
  z <- scale(as.matrix(x))
  z[!is.finite(z)] <- 0
  z
}

solve_simplex_qp <- function(Q, b) {
  m <- length(b)
  fit <- quadprog::solve.QP(
    Dmat = 2 * Q + 1e-8 * diag(m),
    dvec = -b,
    Amat = cbind(rep(1, m), diag(m)),
    bvec = c(1, rep(0, m)),
    meq = 1
  )
  lambda <- pmax(fit$solution, 0)
  lambda / sum(lambda)
}

# -----------------------------------------------------------------------------
# Representacion aumentada y distancias
# -----------------------------------------------------------------------------

make_phi <- function() {
  X <- as.matrix(dat[, xvars])
  Xz <- standardize(X)
  X2 <- Xz^2

  pairs <- combn(seq_len(ncol(Xz)), 2)
  Xint <- vapply(seq_len(ncol(pairs)), function(k) {
    Xz[, pairs[1, k]] * Xz[, pairs[2, k]]
  }, numeric(nrow(Xz)))

  ps_fit <- glm(ps_formula, data = dat, family = binomial())
  ehat <- pmin(pmax(predict(ps_fit, type = "response"), 1e-6), 1 - 1e-6)

  m0_formula <- re78 ~ age + educ + black + hispan + married + nodegree + re74 + re75 +
    I(age^2) + I(educ^2) + I(re74^2) + I(re75^2) + age:educ + re74:re75
  m0_fit <- lm(m0_formula, data = dat[dat[[wvar]] == 0, ])
  m0hat <- as.numeric(predict(m0_fit, newdata = dat))

  list(
    Phi = standardize(cbind(Xz, X2, Xint, ehat, m0hat)),
    m0hat = m0hat
  )
}

mahalanobis_tc <- function(treated, controls) {
  X <- standardize(dat[, xvars])
  S <- cov(X) + 1e-6 * diag(ncol(X))
  Sinv <- solve(S)
  Xc <- X[controls, , drop = FALSE]

  t(vapply(treated, function(i) {
    delta <- sweep(Xc, 2, X[i, ], "-")
    sqrt(pmax(rowSums((delta %*% Sinv) * delta), 0))
  }, numeric(length(controls))))
}

gower_tc <- function(treated, controls) {
  X <- dat[, xvars]
  for (v in c("black", "hispan", "married", "nodegree")) X[[v]] <- factor(X[[v]])
  as.matrix(cluster::daisy(X, metric = "gower"))[treated, controls, drop = FALSE]
}

# -----------------------------------------------------------------------------
# ALBA
# -----------------------------------------------------------------------------

alba <- function(metric = c("mahalanobis", "gower"),
                 M = 60,
                 rho_grid = c(0, 0.01, 0.05, 0.10),
                 eta_grid = c(1e-4, 1e-3, 1e-2)) {
  metric <- match.arg(metric)
  augmented <- make_phi()
  Phi <- augmented$Phi
  m0hat <- augmented$m0hat

  treated <- which(dat[[wvar]] == 1)
  controls <- which(dat[[wvar]] == 0)
  distances <- if (metric == "mahalanobis") {
    mahalanobis_tc(treated, controls)
  } else {
    gower_tc(treated, controls)
  }

  candidates <- lapply(seq_along(treated), function(r) {
    nearest <- order(distances[r, ])[seq_len(M)]
    cost <- distances[r, nearest]^2
    list(
      controls = controls[nearest],
      cost = cost / mean(cost)
    )
  })

  evaluate <- function(rho, eta) {
    weights <- numeric(nrow(dat))
    weights[treated] <- 1
    y0hat <- numeric(length(treated))

    for (r in seq_along(treated)) {
      i <- treated[r]
      j <- candidates[[r]]$controls
      Phic <- Phi[j, , drop = FALSE]
      Q <- Phic %*% t(Phic) + eta * diag(M)
      b <- rho * candidates[[r]]$cost - 2 * as.numeric(Phic %*% Phi[i, ])
      lambda <- solve_simplex_qp(Q, b)

      weights[j] <- weights[j] + lambda
      y0hat[r] <- m0hat[i] + sum(lambda * (dat[[yvar]][j] - m0hat[j]))
    }

    bal <- balance(weights)
    list(
      att = mean(dat[[yvar]][treated] - y0hat),
      weights = weights,
      mean_smd = unname(bal["mean_smd"]),
      max_smd = unname(bal["max_smd"]),
      ess = ess_control(weights),
      rho = rho,
      eta = eta
    )
  }

  grid <- expand.grid(rho = rho_grid, eta = eta_grid)
  fits <- lapply(seq_len(nrow(grid)), function(k) evaluate(grid$rho[k], grid$eta[k]))
  fits[[which.min(vapply(fits, `[[`, numeric(1), "mean_smd"))]]
}

# -----------------------------------------------------------------------------
# Tabla
# -----------------------------------------------------------------------------

summary_row <- function(method, weights, att = NULL) {
  treated <- dat[[wvar]] == 1
  control <- !treated
  if (is.null(att)) {
    att <- wmean(dat[[yvar]][treated], weights[treated]) -
      wmean(dat[[yvar]][control], weights[control])
  }
  bal <- balance(weights)
  data.frame(
    Method = method,
    ATT = att,
    Mean_SMD = unname(bal["mean_smd"]),
    Max_SMD = unname(bal["max_smd"]),
    ESS = ess_control(weights),
    n_T = sum(weights[treated] > 0),
    stringsAsFactors = FALSE
  )
}

fit_mah <- alba("mahalanobis")
fit_gow <- alba("gower")

matching <- list(
  "PS nearest 1:1 caliper" = MatchIt::matchit(
    ps_formula, data = dat, method = "nearest", distance = "glm",
    estimand = "ATT", ratio = 1, replace = FALSE,
    caliper = 0.2, std.caliper = TRUE
  ),
  "Mahalanobis nearest 1:1" = MatchIt::matchit(
    ps_formula, data = dat, method = "nearest", distance = "mahalanobis",
    estimand = "ATT", ratio = 1, replace = FALSE
  ),
  "Optimal pair PS 1:1" = MatchIt::matchit(
    ps_formula, data = dat, method = "optimal", distance = "glm",
    estimand = "ATT", ratio = 1
  ),
  "PS nearest 1:1" = MatchIt::matchit(
    ps_formula, data = dat, method = "nearest", distance = "glm",
    estimand = "ATT", ratio = 1, replace = FALSE
  )
)

table_results <- rbind(
  summary_row("ALBA--Mahalanobis", fit_mah$weights, fit_mah$att),
  summary_row("ALBA--Gower", fit_gow$weights, fit_gow$att),
  do.call(rbind, lapply(names(matching), function(name) {
    summary_row(name, matching[[name]]$weights)
  })),
  summary_row("Unmatched", rep(1, nrow(dat)))
)

row.names(table_results) <- NULL
print(table_results, digits = 5)

write.csv(table_results, "alba_lalonde_table.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
