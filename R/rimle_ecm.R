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

#' Compute Global Kronecker Eigenratio
#'
#' Computes the global eigenratio across all components:
#' max_g(lambda_max(U_g) * lambda_max(V_g)) / min_g(lambda_min(U_g) * lambda_min(V_g))
#'
#' @param params Current parameters.
#' @param g Number of Gaussian components.
#' @return Numeric scalar: global eigenratio (Inf if g <= 0).
#' @noRd
rimle_compute_global_eigenratio <- function(params, g) {
	if (g <= 0) return(Inf)

	all_products <- numeric(0)
	for (comp in seq_len(g)) {
		u_eigs <- pmax(eigen(params$U[[comp]], symmetric = TRUE, only.values = TRUE)$values, 1e-10)
		v_eigs <- pmax(eigen(params$V[[comp]], symmetric = TRUE, only.values = TRUE)$values, 1e-10)
		all_products <- c(all_products, as.numeric(outer(u_eigs, v_eigs)))
	}
	if (length(all_products) == 0) return(Inf)
	max(all_products, na.rm = TRUE) / min(all_products, na.rm = TRUE)
}

#' Validate Global Kronecker Eigenratio Constraint
#'
#' Checks whether the global eigenratio constraint is satisfied.
#' Returns the ratio and a flag indicating violation.
#'
#' @param params Current parameters.
#' @param g Number of Gaussian components.
#' @param gamma Eigenratio bound.
#' @param tol Tolerance for violation check (default 1e-8).
#' @return List with elements `ratio` (global eigenratio) and `violated` (logical).
#' @noRd
rimle_check_eigenratio_constraint <- function(params, g, gamma, tol = 1e-8) {
	ratio <- rimle_compute_global_eigenratio(params, g)
	violated <- !is.finite(ratio) || ratio > gamma * (1 + tol)
	list(ratio = ratio, violated = violated)
}

#' Enforce Eigenratio Constraint and Trace Identifiability
#'
#' Iteratively enforces the global Kronecker eigenratio constraint
#' max_g(lambda_max(U_g)*lambda_max(V_g)) / min_g(lambda_min(U_g)*lambda_min(V_g)) <= gamma
#' and the trace identifiability constraint tr(U_g) = r for all components.
#' Uses eigenvalue shrinkage (rimle_compute_m_star, rimle_shrinkage) and
#' trace rescaling, repeating until both constraints are satisfied.
#'
#' @param params Current parameters (with U, V, Zg).
#' @param g Number of Gaussian components.
#' @param n Number of observations.
#' @param r Number of rows.
#' @param p Number of columns.
#' @param gamma Eigenratio bound.
#' @param max_attempts Maximum enforcement iterations.
#' @param tol Tolerance for eigenratio check.
#' @return Updated params with constraints enforced.
#' @noRd
rimle_enforce_eigenratio_and_trace <- function(params, g, n, r, p, gamma,
                                                max_attempts = 50, tol = 1e-8) {
	if (g <= 0) return(params)

	Zg <- params$Zg[seq_len(g)]

	for (attempt in seq_len(max_attempts)) {
		# Check global eigenratio
		check <- rimle_check_eigenratio_constraint(params, g, gamma, tol)
		if (!check$violated) break

		# Compute conditional bounds using current extreme eigenvalues
		all_u_eigs <- pmax(unlist(lapply(params$U, function(U) {
			eigen(U, symmetric = TRUE, only.values = TRUE)$values
		})), 1e-10)
		all_v_eigs <- pmax(unlist(lapply(params$V, function(V) {
			eigen(V, symmetric = TRUE, only.values = TRUE)$values
		})), 1e-10)

		u_max <- max(all_u_eigs, na.rm = TRUE)
		u_min <- min(all_u_eigs, na.rm = TRUE)
		v_max <- max(all_v_eigs, na.rm = TRUE)
		v_min <- min(all_v_eigs, na.rm = TRUE)

		# Shrink V first (conditional on fixed U)
		gamma_V <- gamma * u_min / u_max
		v_eig_values_list <- lapply(params$V, function(V) {
			eigen(V, symmetric = TRUE, only.values = TRUE)$values
		})
		m_star_v <- rimle_compute_m_star(v_eig_values_list, Zg, gamma_V)
		for (comp in seq_len(g)) {
			eig <- eigen(params$V[[comp]], symmetric = TRUE)
			sh <- rimle_shrinkage(eig$values, m_star_v, gamma_V)
			params$V[[comp]] <- eig$vectors %*% diag(sh) %*% t(eig$vectors)
		}

		# Shrink U (conditional on fixed V)
		all_v_eigs <- pmax(unlist(lapply(params$V, function(V) {
			eigen(V, symmetric = TRUE, only.values = TRUE)$values
		})), 1e-10)
		v_max <- max(all_v_eigs, na.rm = TRUE)
		v_min <- min(all_v_eigs, na.rm = TRUE)
		gamma_U <- gamma * v_min / v_max

		u_eig_values_list <- lapply(params$U, function(U) {
			eigen(U, symmetric = TRUE, only.values = TRUE)$values
		})
		m_star_u <- rimle_compute_m_star(u_eig_values_list, Zg, gamma_U)
		for (comp in seq_len(g)) {
			eig <- eigen(params$U[[comp]], symmetric = TRUE)
			sh <- rimle_shrinkage(eig$values, m_star_u, gamma_U)
			params$U[[comp]] <- eig$vectors %*% diag(sh) %*% t(eig$vectors)
		}

		# Re-apply trace constraint tr(U_g) = r after shrinkage
		# This preserves V_g ⊗ U_g while enforcing identifiability
		for (comp in seq_len(g)) {
			row_scale <- r / sum(diag(params$U[[comp]]))
			params$U[[comp]] <- params$U[[comp]] * row_scale
			params$V[[comp]] <- params$V[[comp]] / row_scale

			# Ensure SPD after rescaling (positive scaling preserves SPD,
			# but numerical issues may require make_spd)
			params$U[[comp]] <- make_spd(params$U[[comp]])
			params$V[[comp]] <- make_spd(params$V[[comp]])
		}
	}

	# Final trace enforcement (in case loop exited early or max_attempts reached)
	for (comp in seq_len(g)) {
		row_scale <- r / sum(diag(params$U[[comp]]))
		params$U[[comp]] <- params$U[[comp]] * row_scale
		params$V[[comp]] <- params$V[[comp]] / row_scale
		params$U[[comp]] <- make_spd(params$U[[comp]])
		params$V[[comp]] <- make_spd(params$V[[comp]])
	}

	params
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

  # Enforce both global eigenratio constraint and trace identifiability constraint
  # This replaces the old approach of trace rescaling + eigenvalue floor + message-only check
  params <- rimle_enforce_eigenratio_and_trace(params, g, n, r, p, gamma)

  params
}

#' CM2 Step: Update Mixing Proportions
#'
#' Updates pi_0 and pi_g subject to the noise proportion constraint.
#' Evaluates the constraint using updated Gaussian parameters (from CM1)
#' and unconstrained weights from the previous E-step.
#'
#' @param x_list List of matrices.
#' @param params Current parameters (with updated M, U, V from CM1, and Zg from previous E-step).
#' @param g Number of Gaussian components.
#' @param n Number of observations.
#' @param k Noise constant.
#' @param pi_max Maximum noise proportion.
#' @return Updated params with pi.
#' @noRd
rimle_cm2_step <- function(x_list, params, g, n, k, pi_max) {
	Zg <- params$Zg[seq_len(g)]
	Z0 <- params$Zg[g + 1]

	# Evaluate noise constraint with updated Gaussian params (M, U, V from CM1)
	# and unconstrained weights Zg/n from previous E-step
	r <- nrow(x_list[[1]])
	p <- ncol(x_list[[1]])
	comps <- rimle_precompute_components(params, g, r, p)

	log_gauss_dens <- matrix(0, n, g)
	for (comp in seq_len(g)) {
		cp <- comps[[comp]]
		for (i in seq_len(n)) {
			centered <- x_list[[i]] - cp$M
			U_inv_c <- backsolve(cp$U_chol, forwardsolve(t(cp$U_chol), centered))
			trace_form <- sum(U_inv_c * (centered %*% cp$V_inv))
			log_gauss_dens[i, comp] <- cp$const - 0.5 * trace_form
		}
	}
	log_Zg <- log(pmax(Zg, .Machine$double.xmin))

	# Unconstrained weights: pi_g = Zg/n, pi_0 = Z0/n
	log_noise_unconstrained <- log(k) + log(pmax(Z0, .Machine$double.xmin)) - log(n)
	log_gauss_unconstrained <- log_gauss_dens + log(outer(rep(1, n), Zg / n))
	log_denom_unconstrained <- apply(cbind(log_noise_unconstrained, log_gauss_unconstrained), 1, rimle_log_sum_exp)
	z0_unconstrained <- exp(log_noise_unconstrained - log_denom_unconstrained)
	sum_z0_unconstrained <- sum(z0_unconstrained[is.finite(log_denom_unconstrained)])

	if (sum_z0_unconstrained <= n * pi_max + 1e-12) {
		params$pi0 <- Z0 / n
		params$pi <- Zg / n
	} else {
		omega_star <- rimle_compute_omega_star(x_list, params, g, n, k, Z0, pi_max)
		params$pi0 <- omega_star
		denom <- n - Z0
		if (denom < 1e-12) {
			params$pi <- rep(0, g)
		} else {
			params$pi <- (1 - omega_star) / denom * Zg
		}
	}

	# No need for final normalization - formulas guarantee sum = 1:
	# Unconstrained: Z0/n + sum(Zg)/n = 1
	# Constrained: omega_star + (1-omega_star)/(n-Z0) * sum(Zg) = 1
	params$pi0 <- max(0, params$pi0)
	params$pi <- pmax(0, params$pi)

	params
}
