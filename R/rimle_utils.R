#' Validate RIMLE Input
#'
#' @param x_list List of matrices to validate.
#' @return A validated list of same-sized matrices.
#' @noRd
rimle_validate_x_list <- function(x_list) {
	mv_validate_x_list(x_list)
}

#' Stable Log-Sum-Exp
#'
#' @param values Numeric vector.
#' @return Numeric scalar.
#' @noRd
rimle_log_sum_exp <- function(values) {
	mv_log_sum_exp(values)
}

#' Matrix-Variate Normal Log-Density
#'
#' Evaluates the log-density of a matrix observation under the matrix-variate
#' normal distribution with mean matrix M, row covariance U, and column
#' covariance V.
#'
#' @param x A numeric matrix (r x p).
#' @param M A numeric matrix (r x p).
#' @param U A numeric matrix (r x r): row covariance.
#' @param V A numeric matrix (p x p): column covariance.
#' @return Numeric scalar log-density.
#' @noRd
rimle_mv_log_density <- function(x, M, U, V) {
	mv_log_density(x, M, U, V)
}

#' Matrix-Variate Normal Density
#'
#' @param x Observation matrix.
#' @param M Mean matrix.
#' @param U Row covariance.
#' @param V Column covariance.
#' @return Density scalar.
#' @noRd
rimle_mv_density <- function(x, M, U, V) {
	exp(rimle_mv_log_density(x, M, U, V))
}

#' Shrinkage Operator
#'
#' Implements l_gamma(a, m) = min(max(m, a), gamma * m).
#'
#' @param a Eigenvalue.
#' @param m Shrinkage target.
#' @param gamma Constraint bound.
#' @return Shrunk eigenvalue.
#' @noRd
rimle_shrinkage <- function(a, m, gamma) {
	lower <- pmax(1e-10, m)
	upper <- gamma * m
	if (upper < lower) upper <- lower
	pmin(pmax(lower, a), upper)
}

#' Compute m_* for CM1 Eigenratio Constraint
#'
#' Solves the one-dimensional convex problem for the shrinkage parameter.
#'
#' @param eig_values_list List of eigenvalue vectors for the matrix being updated.
#' @param Zg Effective sample sizes per component.
#' @param gamma Constraint bound.
#' @return Optimal m_*.
#' @noRd
rimle_compute_m_star <- function(eig_values_list, Zg, gamma) {
	g <- length(eig_values_list)

	objective <- function(m) {
		if (m <= 0) return(Inf)
		total <- 0
		for (comp in seq_len(g)) {
			sh <- rimle_shrinkage(eig_values_list[[comp]], m, gamma)
			if (any(sh <= 0)) return(Inf)
			total <- total + Zg[comp] * sum(log(sh) + eig_values_list[[comp]] / sh)
		}
		total
	}

	all_eigs <- unlist(eig_values_list)
	if (length(all_eigs) == 0 || all(!is.finite(all_eigs))) {
		return(1)
	}

	upper <- max(all_eigs, na.rm = TRUE) * 10
	if (!is.finite(upper) || upper <= 0) upper <- 1

	res <- optimize(objective, interval = c(1e-15, upper), maximum = FALSE, tol = 1e-8)
	res$minimum
}

#' Compute omega_* for CM2 Noise Proportion Constraint
#'
#' Finds the root of the constrained mixing proportion equation.
#' Solves sum_i z_{i0}(omega) = n * pi_max where z_{i0} uses updated
#' Gaussian parameters and unconstrained Gaussian weights Zg/n.
#'
#' @param x_list List of matrices.
#' @param params Current parameters (with updated M, U, V from CM1).
#' @param g Number of Gaussian components.
#' @param n Number of observations.
#' @param k Noise constant.
#' @param Z0 Noise effective sample size from previous E-step.
#' @param pi_max Maximum noise proportion.
#' @return Optimal omega_*.
#' @noRd
rimle_compute_omega_star <- function(x_list, params, g, n, k, Z0, pi_max) {
  if (Z0 >= n - 1e-8) return(min(pi_max, 0.99))

  r <- nrow(x_list[[1]])
  p <- ncol(x_list[[1]])
  comps <- rimle_precompute_components(params, g, r, p)

  # Precompute n x g matrix of LOG-GAUSSIAN densities ONCE
  log_gauss_dens <- rimle_compute_log_gauss_dens(x_list, comps, g, n)
  Zg <- params$Zg[seq_len(g)]
  log_Zg <- log(pmax(Zg, .Machine$double.xmin))

  f <- function(omega) {
    if (omega <= 0 || omega >= 1) return(NA_real_)
    log_noise <- log(omega * k)
    # sweep adds log_Zg across COLUMNS (components) - correct recycling
    # log_gauss = log((1-omega)/(n-Z0)) + log_gauss_dens + log_Zg
    # = log( (1-omega)/(n-Z0) * Zg * phi )
    log_gauss <- log((1 - omega) / (n - Z0)) + sweep(log_gauss_dens, 2, log_Zg, "+")
    log_denom <- apply(cbind(log_noise, log_gauss), 1, rimle_log_sum_exp)
    total <- sum(exp(log_noise - log_denom)[is.finite(log_denom)])
    total - n * pi_max
  }

  # Find root with robust bracketing
  lower <- 1e-8
  upper <- min(pi_max, 1 - 1e-8)
  f_lower <- f(lower)
  f_upper <- f(upper)

  # If same sign, try to extend bracket or use fallback
  if (is.finite(f_lower) && is.finite(f_upper) && f_lower * f_upper > 0) {
    # Check if constraint is already satisfied at upper bound
    if (f_upper <= 0) return(upper)
    # Try extending upper slightly
    upper_ext <- min(pi_max * 1.1, 1 - 1e-8)
    f_upper_ext <- f(upper_ext)
    if (is.finite(f_upper_ext) && f_lower * f_upper_ext <= 0) {
      upper <- upper_ext
      f_upper <- f_upper_ext
    }
  }

  tryCatch({
    res <- uniroot(f, interval = c(lower, upper), tol = 1e-8, extendInt = "no")
    min(res$root, pi_max)
  }, error = function(e) {
    # Fallback: grid search
    omegas <- seq(lower, upper, length.out = 200)
    f_vals <- vapply(omegas, f, numeric(1))
    finite_idx <- which(is.finite(f_vals))
    if (length(finite_idx) == 0) return(min(pi_max, 0.5))
    
    # Check for sign change (root)
    for (i in seq_len(length(finite_idx) - 1)) {
      if (f_vals[finite_idx[i]] * f_vals[finite_idx[i + 1]] <= 0) {
        # Linear interpolation
        w1 <- omegas[finite_idx[i]]
        w2 <- omegas[finite_idx[i + 1]]
        f1 <- f_vals[finite_idx[i]]
        f2 <- f_vals[finite_idx[i + 1]]
        return(w1 - f1 * (w2 - w1) / (f2 - f1))
      }
    }
    
    # No sign change: if f > 0 everywhere, constraint violated even at upper bound
    # Return upper bound (pi_max) as the boundary solution
    if (all(f_vals[finite_idx] > 0)) return(upper)
    # If f < 0 everywhere, constraint satisfied even at lower bound
    # Return lower bound
    if (all(f_vals[finite_idx] < 0)) return(lower)
    
    # Otherwise return minimum absolute value
    omegas[finite_idx[which.min(abs(f_vals[finite_idx]))]]
  })
}

#' Matrix-Variate Mahalanobis Distance
#'
#' Computes the Mahalanobis distance between a matrix observation and a mean
#' matrix under the matrix-variate normal with specified row and column
#' covariances. Uses Cholesky decomposition for numerical stability.
#'
#' @param x A numeric matrix (r x p): the observation.
#' @param mean_matrix A numeric matrix (r x p): the component mean.
#' @param row_cov A numeric matrix (r x r): row covariance.
#' @param col_cov A numeric matrix (p x p): column covariance.
#' @return Numeric scalar: squared Mahalanobis distance.
#' @noRd
rimle_mv_mahalanobis <- function(x, mean_matrix, row_cov, col_cov) {
	mv_mahalanobis(x, mean_matrix, row_cov, col_cov)
}



#' Precompute Component Data for Fast E-Step and CM1
#'
#' Precomputes Cholesky factors, inverses, log-determinants, and constants
#' for each component. Reuses Cholesky from SPD check when possible.
#'
#' @param params Current parameters.
#' @param g Number of Gaussian components.
#' @param r Number of rows.
#' @param p Number of columns.
#' @return List of precomputed component data.
#' @noRd
rimle_precompute_components <- function(params, g, r, p) {
	comps <- vector("list", g)
	for (comp in seq_len(g)) {
		U_sym <- (params$U[[comp]] + t(params$U[[comp]])) * 0.5
		V_sym <- (params$V[[comp]] + t(params$V[[comp]])) * 0.5

		U_chol <- try(chol(U_sym), silent = TRUE)
		if (inherits(U_chol, "try-error")) {
			U_spd <- make_spd(params$U[[comp]])
			U_chol <- chol(U_spd)
		}
		V_chol <- try(chol(V_sym), silent = TRUE)
		if (inherits(V_chol, "try-error")) {
			V_spd <- make_spd(params$V[[comp]])
			V_chol <- chol(V_spd)
		}

		U_inv <- chol2inv(U_chol)
		V_inv <- chol2inv(V_chol)

		U_logdet <- 2 * sum(log(diag(U_chol)))
		V_logdet <- 2 * sum(log(diag(V_chol)))

		comps[[comp]] <- list(
			U_chol = U_chol, V_chol = V_chol,
			U_inv = U_inv,   V_inv = V_inv,
			U_logdet = U_logdet, V_logdet = V_logdet,
			const = -0.5 * (r * p * log(2*pi) + p * U_logdet + r * V_logdet),
			M = params$M[[comp]]
		)
	}
	comps
}

#' Compute Log-Gaussian Densities for All Observations and Components
#'
#' Computes the n x g matrix of log-Gaussian densities (without mixing proportions)
#' using precomputed component data. Shared between CM2 step and omega* computation.
#'
#' @param x_list List of matrices.
#' @param comps Precomputed component data from rimle_precompute_components.
#' @param g Number of Gaussian components.
#' @param n Number of observations.
#' @return Matrix (n x g) of log-Gaussian densities.
#' @noRd
rimle_compute_log_gauss_dens <- function(x_list, comps, g, n) {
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
	log_gauss_dens
}

#' Fast E-Step Using Precomputed Components
#'
#' Computes responsibilities and log-likelihood using precomputed component data.
#' Avoids repeated Cholesky, logdet, and make_spd calls inside the n x g loop.
#'
#' @param x_list List of matrices.
#' @param comps Precomputed component data from rimle_precompute_components.
#' @param g Number of Gaussian components.
#' @param n Number of observations.
#' @param k Noise constant density.
#' @param pi0 Noise mixing proportion.
#' @param pi Component mixing proportions.
#' @return List with z, Zg, and loglik.
#' @noRd
rimle_e_step_fast <- function(x_list, comps, g, n, k, pi0, pi) {
	log_density_gauss <- matrix(0, n, g)
	for (comp in seq_len(g)) {
		cp <- comps[[comp]]
		for (i in seq_len(n)) {
			centered <- x_list[[i]] - cp$M
			U_inv_c <- backsolve(cp$U_chol, forwardsolve(t(cp$U_chol), centered))
			trace_form <- sum(U_inv_c * (centered %*% cp$V_inv))
			log_density_gauss[i, comp] <- log(pi[comp]) + cp$const - 0.5 * trace_form
		}
	}

	log_density_noise <- log(pi0) + log(k)
	log_density <- cbind(log_density_gauss, matrix(log_density_noise, n, 1))

	z <- matrix(0, n, g + 1)
	loglik <- 0
	for (i in seq_len(n)) {
		normalizer <- rimle_log_sum_exp(log_density[i, ])
		z[i, ] <- exp(log_density[i, ] - normalizer)
		loglik <- loglik + normalizer
	}

	list(z = z, Zg = colSums(z), loglik = loglik)
}

#' Fast Q1 Computation Using Precomputed Components
#'
#' Computes the Q1 convergence criterion using precomputed component data.
#' Avoids repeated Cholesky, logdet, and make_spd calls inside the g x n loop.
#'
#' @param x_list List of matrices.
#' @param comps Precomputed component data from rimle_precompute_components.
#' @param z Current responsibility matrix (n x g).
#' @param g Number of Gaussian components.
#' @param n Number of observations.
#' @return Q1 value.
#' @noRd
rimle_compute_q1_fast <- function(x_list, comps, z, g, n) {
  total <- 0
  for (comp in seq_len(g)) {
    cp <- comps[[comp]]
    for (i in seq_len(n)) {
      if (z[i, comp] == 0) next
      centered <- x_list[[i]] - cp$M
      U_inv_c <- backsolve(cp$U_chol, forwardsolve(t(cp$U_chol), centered))
      trace_form <- sum(U_inv_c * (centered %*% cp$V_inv))
      total <- total + z[i, comp] * (cp$const - 0.5 * trace_form)
    }
  }
  total
}
