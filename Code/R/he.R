# Haseman-Elston estimates of the rhythmic model as MINQUE(0): the method-of-moments
# estimator that regresses all products of covariate-adjusted expression, diagonal
# included, on the three covariance matrices of the model.
#
# Model: y = X b + g + r + e,  Var(y) = s2_g K + s2_r K o T + s2_e I.
# With Q an orthonormal basis of the columns of X and P = I - QQ', the residuals
# y~ = P y have E[y~ y~'] = s2_g A1 + s2_r A2 + s2_e P, where A1 = P K P and
# A2 = P (K o T) P. Taking E[y~' A_k y~] = tr(A_k E[y~ y~']) for A_k in
# (A1, A2, P) gives three linear equations in (s2_g, s2_r, s2_e):
#   S theta = q,  S_kl = tr(A_k A_l),  q_k = y~' A_k y~,
# solved exactly. Because P A_k P = A_k and P is idempotent, tr(A_k P) = tr(A_k),
# tr(P P) = n - rank(X) and y~' P y~ = y~' y~. The estimate is unbiased for
# (s2_g, s2_r, s2_e) whatever their true values (no iteration, no constraint, no
# convergence failure); it is also the first Fisher-scoring REML step from
# s2_g = s2_r = 0. h2 = s2 / (s2_g + s2_r + s2_e), as GCTA's V(G)/Vp.
# Projecting K (not only y) matters when X has many columns relative to n: with
# 18 covariates and 75 donors, tr(P) = 57, not 75.

# Q: orthonormal basis of the columns of X (n x rank)
covariate_basis <- function(X) {
  qx <- qr(X)
  qr.Q(qx)[, seq_len(qx$rank), drop = FALSE]
}

# P A P for symmetric A without forming P (O(n^2 rank) instead of O(n^3))
project_kernel <- function(A, Q) {
  AQ <- A %*% Q
  A - tcrossprod(Q, AQ) - tcrossprod(AQ, Q) + Q %*% crossprod(Q, AQ) %*% t(Q)
}

# y: expression (n), Q: covariate_basis(X), K: local GRM, KT: K o T (n x n, same donor order)
he_minque0 <- function(y, Q, K, KT) {
  ry <- drop(y - Q %*% crossprod(Q, y))
  A1 <- project_kernel(K, Q)
  A2 <- project_kernel(KT, Q)
  S <- matrix(0, 3, 3)
  S[1, 1] <- sum(A1 * A1); S[2, 2] <- sum(A2 * A2); S[1, 2] <- S[2, 1] <- sum(A1 * A2)
  S[1, 3] <- S[3, 1] <- sum(diag(A1)); S[2, 3] <- S[3, 2] <- sum(diag(A2))
  S[3, 3] <- length(ry) - ncol(Q)
  q <- c(sum(ry * (A1 %*% ry)), sum(ry * (A2 %*% ry)), sum(ry^2))
  th <- tryCatch(solve(S, q), error = \(e) rep(NA_real_, 3))
  vp <- sum(th)
  tibble::tibble(h2_mes = th[1] / vp, h2_rhy = th[2] / vp,
                 var_g = th[1], var_r = th[2], var_e = th[3], vp = vp)
}
