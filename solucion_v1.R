# Solucion v1 (R base, sin paquetes externos).
# Uso: en evaluar_ejemplo.R cambiar source("funciones_dummy.R") por source("solucion_v1.R").
#
# Idea:
#  - getPred: media con encogimiento tipo James-Stein hacia la media comun, y
#    covarianza = mezcla (muestral + EWMA) encogida hacia un objetivo de
#    correlacion constante. Usa train + todo el test ya revelado.
#  - Optimizadores: ascenso de gradiente proyectado sobre el simplex
#    (pesos >= 0, suma 1) con busqueda de linea.

# ---------------------------------------------------------------- Prediccion

#' Covarianza ponderada con pesos w (suman 1) alrededor de la media ponderada.
.cov_pond <- function(X, w) {
  m <- colSums(X * w)
  Xc <- sweep(X, 2, m)
  crossprod(Xc * sqrt(w))
}

#' Asegura simetria y semidefinida positiva (suelo en autovalores).
.psd <- function(S, piso = 1e-10) {
  S <- (S + t(S)) / 2
  e <- eigen(S, symmetric = TRUE)
  v <- pmax(e$values, piso * max(e$values, 1e-12))
  S2 <- e$vectors %*% (v * t(e$vectors))
  (S2 + t(S2)) / 2
}

#' Predice media y covarianza del dia siguiente.
#' @param X_train Tabla o matriz con columnas X1..X5.
#' @param X_test_past Rendimientos de prueba ya observados (puede ser NULL o vacio).
#' @return list(mu_hat, Sigma_hat)
getPred <- function(X_train, X_test_past = NULL) {
  activos <- paste0("X", 1:5)
  X <- as.matrix(X_train[, activos, drop = FALSE])
  if (!is.null(X_test_past) && NROW(X_test_past) > 0)
    X <- rbind(X, as.matrix(X_test_past[, activos, drop = FALSE]))
  n <- nrow(X); p <- ncol(X)

  ## --- Covarianza: mezcla muestral/EWMA y encogimiento a correlacion constante
  lambda <- 0.985
  w_ewma <- lambda^((n - 1):0); w_ewma <- w_ewma / sum(w_ewma)
  S_ew <- .cov_pond(X, w_ewma) * n / (n - 1)
  S_mu <- stats::cov(X)
  S <- 0.5 * S_mu + 0.5 * S_ew

  sd_i <- sqrt(diag(S))
  R <- S / outer(sd_i, sd_i)
  rbar <- (sum(R) - p) / (p * (p - 1))
  Rtar <- matrix(rbar, p, p); diag(Rtar) <- 1
  Target <- Rtar * outer(sd_i, sd_i)
  delta <- 0.2                       # intensidad de encogimiento
  Sigma <- .psd((1 - delta) * S + delta * Target)

  ## --- Media: James-Stein hacia la media comun (los rendimientos diarios son muy ruidosos)
  m <- colMeans(X)
  m0 <- mean(m)
  d <- m - m0
  Sinv <- tryCatch(solve(Sigma / n), error = function(e) NULL)
  if (is.null(Sinv)) {
    k <- 0.3
  } else {
    q <- drop(crossprod(d, Sinv %*% d))
    k <- max(0, 1 - (p - 3) / max(q, 1e-12))
  }
  k <- min(max(k, 0.1), 0.8)         # nunca confiar ni ignorar del todo la media muestral
  mu <- m0 + k * d
  mu <- 0.5 * mu                     # encogimiento extra hacia 0 (mu diaria ~ pequena)

  list(mu_hat = as.numeric(mu), Sigma_hat = Sigma)
}

# ------------------------------------------------------------- Optimizacion

#' Proyeccion euclidea sobre el simplex {w >= 0, sum(w) = 1} (Duchi et al.).
.proj_simplex <- function(v) {
  n <- length(v)
  u <- sort(v, decreasing = TRUE)
  css <- cumsum(u)
  rho <- max(which(u - (css - 1) / seq_len(n) > 0))
  theta <- (css[rho] - 1) / rho
  pmax(v - theta, 0)
}

#' Maximiza f sobre el simplex con gradiente proyectado y busqueda de linea.
#' @param f Funcion objetivo f(w) (a maximizar).
#' @param g Gradiente de f.
#' @param w0 Punto inicial factible.
.max_simplex <- function(f, g, w0, iter = 500, tol = 1e-12) {
  w <- w0; fw <- f(w); step <- 1
  for (it in seq_len(iter)) {
    gr <- g(w)
    ok <- FALSE
    for (bt in 1:40) {
      wn <- .proj_simplex(w + step * gr)
      fn <- f(wn)
      if (is.finite(fn) && fn >= fw + 1e-4 * sum(gr * (wn - w))) { ok <- TRUE; break }
      step <- step / 2
    }
    if (!ok) break
    done <- max(abs(wn - w)) < tol
    w <- wn; fw <- fn
    if (done) break
    step <- step * 1.5
  }
  w
}

#' Normaliza el resultado para cumplir exactamente las restricciones.
.limpia <- function(w) {
  w <- pmax(as.numeric(w), 0)
  if (!all(is.finite(w)) || sum(w) <= 0) return(rep(0.2, 5))
  w / sum(w)
}

#' Pesos MV con gamma = 30 (problema concavo: un unico optimo).
getAlphaMV <- function(mu, Sigma) {
  gam <- 30
  f <- function(w) sum(w * mu) - gam * drop(crossprod(w, Sigma %*% w)) / 2
  g <- function(w) mu - gam * drop(Sigma %*% w)
  # paso inicial acorde a la curvatura
  .limpia(.max_simplex(f, g, rep(0.2, 5)))
}

#' Pesos Log penalizada con gamma = 30.
#' Varias salidas (igual, MV, vertices) para evitar optimos locales.
getAlphaLog <- function(mu, Sigma) {
  gam <- 30
  f <- function(w) {
    a <- 1 + sum(w * mu)
    if (a <= 0) return(-Inf)
    log(a) - gam * drop(crossprod(w, Sigma %*% w)) / (2 * a^2)
  }
  g <- function(w) {
    a <- 1 + sum(w * mu)
    v <- drop(crossprod(w, Sigma %*% w))
    mu / a - gam * drop(Sigma %*% w) / a^2 + gam * v * mu / a^3
  }
  inicios <- list(rep(0.2, 5), getAlphaMV(mu, Sigma))
  sols <- lapply(inicios, function(w0) .limpia(.max_simplex(f, g, w0)))
  vals <- vapply(sols, f, numeric(1))
  sols[[which.max(vals)]]
}

# ------------------------------------------------------------------ Inciso 3

#' Criterio del inciso 3: crecimiento logaritmico con penalizacion de riesgo
#' moderada (gamma = 5). Mas agresivo que Log(30) para buscar rentabilidad
#' acumulada, pero sin llegar a gamma = 1 porque mu_hat es muy ruidosa.
utilidadU <- function(w, mu, Sigma) {
  gamma <- 5
  a <- 1 + sum(w * mu)
  if (a <= 0) return(-Inf)
  log(a) - gamma * drop(crossprod(w, Sigma %*% w)) / (2 * a^2)
}

#' Pesos que maximizan utilidadU sobre el simplex.
getAlphaU <- function(mu, Sigma) {
  gamma <- 5
  f <- function(w) utilidadU(w, mu, Sigma)
  g <- function(w) {
    a <- 1 + sum(w * mu)
    v <- drop(crossprod(w, Sigma %*% w))
    mu / a - gamma * drop(Sigma %*% w) / a^2 + gamma * v * mu / a^3
  }
  inicios <- list(rep(0.2, 5), getAlphaMV(mu, Sigma))
  sols <- lapply(inicios, function(w0) .limpia(.max_simplex(f, g, w0)))
  vals <- vapply(sols, f, numeric(1))
  sols[[which.max(vals)]]
}
