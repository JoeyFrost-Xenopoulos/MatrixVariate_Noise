# #' Pseudo-Log-Likelihood
# #'
# #' Computes the total pseudo-log-likelihood (sum over observations, not average)
# #' directly from the current parameter vector.
# #'
# #' @param x_list List of matrices.
# #' @param params Current parameters.
# #' @param g Number of Gaussian components.
# #' @param k Noise constant density.
# #' @return Numeric scalar: total log-likelihood (sum over all observations).
# #' @noRd
rimle_loglik <- function(x_list, params, g, k) {
	n <- length(x_list)
	ll <- numeric(n)
	for (i in seq_len(n)) {
		dens <- params$pi0 * k
		for (comp in seq_len(g)) {
			dens <- dens + params$pi[comp] *
				rimle_mv_density(x_list[[i]], params$M[[comp]],
						 params$U[[comp]], params$V[[comp]])
		}
		ll[i] <- log(max(dens, .Machine$double.xmin))
	}
	sum(ll)
}

#' Validate Global Kronecker Eigenratio Constraint
#'
#' Checks whether the global eigenratio constraint
#' max_g λ_max(V_g)/λ_max(U_g) / min_g λ_min(V_g)/λ_min(U_g) ≤ γ
#' is satisfied. Emits a warning if violated.
#'
#' @param params Current parameters.
#' @param g Number of Gaussian components.
#' @param gamma Eigenratio bound.
#' @return Invisible NULL.
#' @noRd
rimle_check_eigenratio_constraint <- function(params, g, gamma) {
	if (g <= 0) return(invisible(NULL))

	all_products <- numeric(0)
	global_ratio <- Inf
	for (comp in seq_len(g)) {
		u_eigs <- pmax(eigen(params$U[[comp]], symmetric = TRUE, only.values = TRUE)$values, 1e-10)
		v_eigs <- pmax(eigen(params$V[[comp]], symmetric = TRUE, only.values = TRUE)$values, 1e-10)
		all_products <- c(all_products, as.numeric(outer(u_eigs, v_eigs)))
	}
	if (length(all_products) > 0) {
		global_ratio <- max(all_products, na.rm = TRUE) / min(all_products, na.rm = TRUE)
	}
	tol <- 1e-8

	if (!is.finite(global_ratio) ||
		global_ratio > gamma * (1 + tol)) {
		message(sprintf(
			"global_ratio = %.17g, gamma = %.17g, excess = %.3e",
			global_ratio,
			gamma,
			global_ratio - gamma
		))
	}

	invisible(NULL)
}

#' E-Step for RIMLE ECM Algorithm
#'
#' Computes pseudo-posterior probabilities z_g for all components including
#' the improper noise component.
#'
#' @param x_list List of matrices.
#' @param params Current parameters.
#' @param g Number of Gaussian components.
#' @param n Number of observations.
#' @param k Noise constant density.
#' @return Updated params with z and Zg.
#' @noRd
rimle_e_step <- function(x_list, params, g, n, k) {
	log_density_gauss <- matrix(NA_real_, n, g)
	for (comp in seq_len(g)) {
		for (i in seq_len(n)) {
			log_density_gauss[i, comp] <- log(params$pi[comp]) +
				rimle_mv_log_density(x_list[[i]], params$M[[comp]],
						     params$U[[comp]], params$V[[comp]])
		}
	}

	log_density_noise <- log(params$pi0) + log(k)
	log_density <- cbind(log_density_gauss, matrix(log_density_noise, n, 1))

	z <- matrix(0, n, g + 1)
	for (i in seq_len(n)) {
		normalizer <- rimle_log_sum_exp(log_density[i, ])
		z[i, ] <- exp(log_density[i, ] - normalizer)
	}

	params$z <- z
	params$Zg <- colSums(z)
	params
}

#' Update V Holding U Fixed (CM1 Inner Step)
#'
#' @param x_list List of matrices.
#' @param params Current parameters.
#' @param g Number of components.
#' @param n Number of observations.
#' @param gamma_V Conditional gamma bound for V.
#' @return Updated V list.
#' @noRd
rimle_cm1_update_v <- function(x_list, params, g, n, gamma_V) {
	V_list <- vector("list", g)
	Zg <- params$Zg[seq_len(g)]

	for (comp in seq_len(g)) {
		S_V <- matrix(0, ncol(x_list[[1]]), ncol(x_list[[1]]))
		for (i in seq_len(n)) {
			centered <- x_list[[i]] - params$M[[comp]]
			S_V <- S_V + params$z[i, comp] * t(centered) %*%
				solve(make_spd(params$U[[comp]]), centered)
		}
		S_V <- S_V / (nrow(x_list[[1]]) * Zg[comp])
		V_list[[comp]] <- make_spd(S_V)
	}

	eig_values_list <- lapply(V_list, function(V) {
		eigen(V, symmetric = TRUE, only.values = TRUE)$values
	})
	all_V_eigs <- unlist(eig_values_list)

	if (max(all_V_eigs, na.rm = TRUE) / min(all_V_eigs, na.rm = TRUE) <= gamma_V) {
		return(list(mat = V_list, eigs = eig_values_list))
	}

	eig_full_list <- lapply(V_list, function(V) eigen(V, symmetric = TRUE))
	m_star <- rimle_compute_m_star(eig_values_list, Zg, gamma_V)

	post_shrinkage_eigs <- vector("list", g)
	for (comp in seq_len(g)) {
		sh <- rimle_shrinkage(eig_full_list[[comp]]$values, m_star, gamma_V)
		post_shrinkage_eigs[[comp]] <- sh
		V_list[[comp]] <- eig_full_list[[comp]]$vectors %*% diag(sh) %*%
			t(eig_full_list[[comp]]$vectors)
	}

	list(mat = V_list, eigs = post_shrinkage_eigs)
}

#' Update U Holding V Fixed (CM1 Inner Step)
#'
#' @param x_list List of matrices.
#' @param params Current parameters.
#' @param g Number of components.
#' @param n Number of observations.
#' @param gamma_U Conditional gamma bound for U.
#' @return Updated U list.
#' @noRd
rimle_cm1_update_u <- function(x_list, params, g, n, gamma_U) {
	U_list <- vector("list", g)
	Zg <- params$Zg[seq_len(g)]

	for (comp in seq_len(g)) {
		S_U <- matrix(0, nrow(x_list[[1]]), nrow(x_list[[1]]))
		for (i in seq_len(n)) {
			centered <- x_list[[i]] - params$M[[comp]]
			S_U <- S_U + params$z[i, comp] *
				(centered %*% solve(make_spd(params$V[[comp]]), t(centered)))
		}
		S_U <- S_U / (ncol(x_list[[1]]) * Zg[comp])
		U_list[[comp]] <- make_spd(S_U)
	}

	eig_values_list <- lapply(U_list, function(U) {
		eigen(U, symmetric = TRUE, only.values = TRUE)$values
	})
	all_U_eigs <- unlist(eig_values_list)

	if (max(all_U_eigs, na.rm = TRUE) / min(all_U_eigs, na.rm = TRUE) <= gamma_U) {
		return(list(mat = U_list, eigs = eig_values_list))
	}

	eig_full_list <- lapply(U_list, function(U) eigen(U, symmetric = TRUE))
	m_star <- rimle_compute_m_star(eig_values_list, Zg, gamma_U)

	post_shrinkage_eigs <- vector("list", g)
	for (comp in seq_len(g)) {
		sh <- rimle_shrinkage(eig_full_list[[comp]]$values, m_star, gamma_U)
		post_shrinkage_eigs[[comp]] <- sh
		U_list[[comp]] <- eig_full_list[[comp]]$vectors %*% diag(sh) %*%
			t(eig_full_list[[comp]]$vectors)
	}

list(mat = U_list, eigs = post_shrinkage_eigs)
}

#' Update V Holding U Fixed (CM1 Inner Step) - Fast Version
#'
#' Uses precomputed component data (including U_inv) to avoid repeated
#' solve(make_spd(...)) calls inside the observation loop.
#'
#' @param x_list List of matrices.
#' @param params Current parameters.
#' @param g Number of components.
#' @param n Number of observations.
#' @param gamma_V Conditional gamma bound for V.
#' @param comps Precomputed component data from rimle_precompute_components.
#' @return Updated V list.
#' @noRd
rimle_cm1_update_v_fast <- function(x_list, params, g, n, gamma_V, comps) {
  V_list <- vector("list", g)
  Zg <- params$Zg[seq_len(g)]
  r <- nrow(x_list[[1]])
  p <- ncol(x_list[[1]])

  for (comp in seq_len(g)) {
    S_V <- matrix(0, p, p)
    U_inv <- comps[[comp]]$U_inv
    for (i in seq_len(n)) {
      centered <- x_list[[i]] - params$M[[comp]]
      S_V <- S_V + params$z[i, comp] * t(centered) %*% U_inv %*% centered
    }
    S_V <- S_V / (r * Zg[comp])
    V_list[[comp]] <- make_spd(S_V)
  }

  eig_values_list <- lapply(V_list, function(V) {
    eigen(V, symmetric = TRUE, only.values = TRUE)$values
  })
  all_V_eigs <- unlist(eig_values_list)

  if (max(all_V_eigs, na.rm = TRUE) / min(all_V_eigs, na.rm = TRUE) <= gamma_V) {
    return(list(mat = V_list, eigs = eig_values_list))
  }

  eig_full_list <- lapply(V_list, function(V) eigen(V, symmetric = TRUE))
  m_star <- rimle_compute_m_star(eig_values_list, Zg, gamma_V)

  post_shrinkage_eigs <- vector("list", g)
  for (comp in seq_len(g)) {
    sh <- rimle_shrinkage(eig_full_list[[comp]]$values, m_star, gamma_V)
    post_shrinkage_eigs[[comp]] <- sh
    V_list[[comp]] <- eig_full_list[[comp]]$vectors %*% diag(sh) %*%
      t(eig_full_list[[comp]]$vectors)
  }

  list(mat = V_list, eigs = post_shrinkage_eigs)
}

#' Update U Holding V Fixed (CM1 Inner Step) - Fast Version
#'
#' Uses precomputed component data (including V_inv) to avoid repeated
#' solve(make_spd(...)) calls inside the observation loop.
#'
#' @param x_list List of matrices.
#' @param params Current parameters.
#' @param g Number of components.
#' @param n Number of observations.
#' @param gamma_U Conditional gamma bound for U.
#' @param comps Precomputed component data from rimle_precompute_components.
#' @return Updated U list.
#' @noRd
rimle_cm1_update_u_fast <- function(x_list, params, g, n, gamma_U, comps) {
  U_list <- vector("list", g)
  Zg <- params$Zg[seq_len(g)]
  r <- nrow(x_list[[1]])
  p <- ncol(x_list[[1]])

  for (comp in seq_len(g)) {
    S_U <- matrix(0, r, r)
    V_inv <- comps[[comp]]$V_inv
    for (i in seq_len(n)) {
      centered <- x_list[[i]] - params$M[[comp]]
      S_U <- S_U + params$z[i, comp] * centered %*% V_inv %*% t(centered)
    }
    S_U <- S_U / (p * Zg[comp])
    U_list[[comp]] <- make_spd(S_U)
  }

  eig_values_list <- lapply(U_list, function(U) {
    eigen(U, symmetric = TRUE, only.values = TRUE)$values
  })
  all_U_eigs <- unlist(eig_values_list)

  if (max(all_U_eigs, na.rm = TRUE) / min(all_U_eigs, na.rm = TRUE) <= gamma_U) {
    return(list(mat = U_list, eigs = eig_values_list))
  }

  eig_full_list <- lapply(U_list, function(U) eigen(U, symmetric = TRUE))
  m_star <- rimle_compute_m_star(eig_values_list, Zg, gamma_U)

  post_shrinkage_eigs <- vector("list", g)
  for (comp in seq_len(g)) {
    sh <- rimle_shrinkage(eig_full_list[[comp]]$values, m_star, gamma_U)
    post_shrinkage_eigs[[comp]] <- sh
    U_list[[comp]] <- eig_full_list[[comp]]$vectors %*% diag(sh) %*%
      t(eig_full_list[[comp]]$vectors)
  }

  list(mat = U_list, eigs = post_shrinkage_eigs)
}

#' CM1 Step: Full Covariance Update with Flip-Flop
#'
#' Performs the nested alternating conditional maximization for U and V,
#' followed by identifiability rescaling.
#'
#' @param x_list List of matrices.
#' @param params Current parameters.
#' @param g Number of components.
#' @param n Number of observations.
#' @param gamma Eigenratio bound.
#' @param max_flip_flop Maximum flip-flop iterations.
#' @param tol Convergence tolerance.
#' @return Updated params.
#' @noRd
rimle_cm1_step <- function(x_list, params, g, n, gamma,
                          max_flip_flop = 50, tol = 1e-6) {
  r <- nrow(x_list[[1]])
  p <- ncol(x_list[[1]])

  for (comp in seq_len(g)) {
    Zg <- params$Zg[comp]
    if (Zg <= 1e-6) {
      random_idx <- sample.int(n, size = 1)
      params$M[[comp]] <- x_list[[random_idx]]
      params$U[[comp]] <- make_spd(diag(r))
      params$V[[comp]] <- make_spd(diag(p))
      next
    }
    M_new <- matrix(0, r, ncol(x_list[[1]]))
    for (i in seq_len(n)) {
      M_new <- M_new + params$z[i, comp] * x_list[[i]]
    }
    params$M[[comp]] <- M_new / Zg
  }

  prev_Q <- NULL
  for (ff_iter in seq_len(max_flip_flop)) {
    # Recompute comps with CURRENT U, V before each conditional update
    comps <- rimle_precompute_components(params, g, r, p)

    all_U_eigs <- unlist(lapply(params$U, function(U) {
      eigen(U, symmetric = TRUE, only.values = TRUE)$values
    }))
    u_max <- max(all_U_eigs, na.rm = TRUE)
    u_min <- min(all_U_eigs, na.rm = TRUE)
    gamma_V <- gamma * u_min / u_max

    res_v <- rimle_cm1_update_v_fast(x_list, params, g, n, gamma_V, comps)
    params$V <- res_v$mat

    # Recompute comps because V changed
    comps <- rimle_precompute_components(params, g, r, p)

    all_V_eigs <- unlist(lapply(params$V, function(V) {
      eigen(V, symmetric = TRUE, only.values = TRUE)$values
    }))
    v_max <- max(all_V_eigs, na.rm = TRUE)
    v_min <- min(all_V_eigs, na.rm = TRUE)
    gamma_U <- gamma * v_min / v_max

    res_u <- rimle_cm1_update_u_fast(x_list, params, g, n, gamma_U, comps)
    params$U <- res_u$mat

    # Recompute comps because U changed
    comps <- rimle_precompute_components(params, g, r, p)

    current_Q <- rimle_compute_q1_fast(x_list, comps, params$z, g, n)
    if (!is.null(prev_Q)) {
      relative_change <- abs(current_Q - prev_Q) / (abs(prev_Q) + 1e-10)
      if (relative_change < tol) break
    }
    prev_Q <- current_Q
  }

  for (comp in seq_len(g)) {
    row_scale <- r / sum(diag(params$U[[comp]]))
    U_new <- params$U[[comp]] * row_scale
    V_new <- params$V[[comp]] / row_scale

    U_eigs <- eigen(U_new, symmetric = TRUE)
    U_eigs$values <- pmax(U_eigs$values, 1e-10)
    params$U[[comp]] <- U_eigs$vectors %*%
      diag(U_eigs$values) %*% t(U_eigs$vectors)

    V_eigs <- eigen(V_new, symmetric = TRUE)
    V_eigs$values <- pmax(V_eigs$values, 1e-10)
    params$V[[comp]] <- V_eigs$vectors %*%
      diag(V_eigs$values) %*% t(V_eigs$vectors)
  }

  rimle_check_eigenratio_constraint(params, g, gamma)

  params
}

#' CM2 Step: Update Mixing Proportions
#'
#' Updates pi_0 and pi_g subject to the noise proportion constraint.
#'
#' @param x_list List of matrices.
#' @param params Current parameters.
#' @param g Number of Gaussian components.
#' @param n Number of observations.
#' @param k Noise constant.
#' @param pi_max Maximum noise proportion.
#' @return Updated params with pi.
#' @noRd
rimle_cm2_step <- function(x_list, params, g, n, k, pi_max) {
	Zg <- params$Zg
	Z0 <- Zg[g + 1]

	if (Z0 <= n * pi_max + 1e-8) {
		params$pi0 <- Z0 / n
		params$pi <- Zg[seq_len(g)] / n
	} else {
		omega_star <- rimle_compute_omega_star(x_list, params, g, n, k, Z0, pi_max)
		params$pi0 <- omega_star
		denom <- n - Z0
		if (denom < 1e-12) {
			params$pi <- rep(0, g)
		} else {
			params$pi <- (1 - omega_star) / denom * Zg[seq_len(g)]
		}
	}

	params$pi0 <- max(0, params$pi0)
	params$pi <- pmax(0, params$pi)

	total_pi <- params$pi0 + sum(params$pi)
	if (total_pi > 0) {
		params$pi0 <- params$pi0 / total_pi
		params$pi <- params$pi / total_pi
	}

	params
}
