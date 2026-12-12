#' Check and Fix Eigenratio Constraint at Initialization
#'
#' Repeatedly shrinks eigenvalues until the global eigenratio constraint
#' max_g(λ_max(U_g)*λ_max(V_g)) / min_g(λ_min(U_g)*λ_min(V_g)) <= gamma
#' is satisfied.
#'
#' @param U_list List of row covariance matrices.
#' @param V_list List of column covariance matrices.
#' @param gamma Eigenratio bound.
#' @param max_attempts Maximum shrink attempts.
#' @return List with corrected U_list and V_list.
#' @noRd
rimle_check_and_fix_eigenratio_init <- function(U_list, V_list, gamma,
                                                 max_attempts = 100) {
	g <- length(U_list)
	if (g == 0) return(list(U = U_list, V = V_list))

	Zg <- rep(1, g)

	for (attempt in seq_len(max_attempts)) {
		all_u_eigs <- pmax(unlist(lapply(U_list, function(U) {
			eigen(U, symmetric = TRUE, only.values = TRUE)$values
		})), 1e-10)
		all_v_eigs <- pmax(unlist(lapply(V_list, function(V) {
			eigen(V, symmetric = TRUE, only.values = TRUE)$values
		})), 1e-10)

		all_products <- as.numeric(outer(all_u_eigs, all_v_eigs))
		global_ratio <- max(all_products, na.rm = TRUE) / min(all_products, na.rm = TRUE)

		if (global_ratio <= gamma) break

		u_max <- max(all_u_eigs, na.rm = TRUE)
		u_min <- min(all_u_eigs, na.rm = TRUE)
		gamma_V <- gamma * u_min / u_max

		v_eig_values_list <- lapply(V_list, function(V) {
			eigen(V, symmetric = TRUE, only.values = TRUE)$values
		})
		m_star_v <- rimle_compute_m_star(v_eig_values_list, Zg, gamma_V)
		for (comp in seq_len(g)) {
			eig <- eigen(V_list[[comp]], symmetric = TRUE)
			sh <- rimle_shrinkage(eig$values, m_star_v, gamma_V)
			V_list[[comp]] <- eig$vectors %*% diag(sh) %*% t(eig$vectors)
		}

		all_v_eigs <- pmax(unlist(lapply(V_list, function(V) {
			eigen(V, symmetric = TRUE, only.values = TRUE)$values
		})), 1e-10)
		v_max <- max(all_v_eigs, na.rm = TRUE)
		v_min <- min(all_v_eigs, na.rm = TRUE)
		gamma_U <- gamma * v_min / v_max

		u_eig_values_list <- lapply(U_list, function(U) {
			eigen(U, symmetric = TRUE, only.values = TRUE)$values
		})
		m_star_u <- rimle_compute_m_star(u_eig_values_list, Zg, gamma_U)
		for (comp in seq_len(g)) {
			eig <- eigen(U_list[[comp]], symmetric = TRUE)
			sh <- rimle_shrinkage(eig$values, m_star_u, gamma_U)
			U_list[[comp]] <- eig$vectors %*% diag(sh) %*% t(eig$vectors)
		}
	}

	list(U = U_list, V = V_list)
}

#' Random Initialization for RIMLE
#'
#' Randomly partitions observations into G non-empty groups and computes
#' initial parameters using matrix-normal flip-flop updates.
#'
#' @importFrom mclust hc hclass
#' @param x_list List of matrices.
#' @param g Number of components.
#' @param pi_max Maximum noise proportion.
#' @param gamma Eigenratio bound for constraint enforcement.
#' @return Initial parameter list.
#' @noRd
rimle_random_init <- function(x_list, g, pi_max = 0.5, gamma = 1000) {
	x_list <- rimle_validate_x_list(x_list)
	n <- length(x_list)
	r <- nrow(x_list[[1]])
	p <- ncol(x_list[[1]])

	noise_max <- min(n - g, floor(n * pi_max))
	noise_size <- if (noise_max > 0) sample(seq_len(noise_max), 1) else 0
	noise_idx <- if (noise_size > 0) sample(seq_len(n), noise_size) else integer(0)
	regular_idx <- setdiff(seq_len(n), noise_idx)

	cluster_assignments <- sample(seq_len(g), n, replace = TRUE)
	cluster_assignments[noise_idx] <- NA_integer_
	while (length(unique(cluster_assignments[regular_idx])) < g) {
		cluster_assignments[regular_idx] <- sample(seq_len(g), length(regular_idx), replace = TRUE)
	}

	mixing_proportions <- numeric(g)
	mean_matrices <- vector("list", g)
	row_covariances <- vector("list", g)
	col_covariances <- vector("list", g)
	regular_n <- length(regular_idx)

	for (component in seq_len(g)) {
		component_index <- regular_idx[cluster_assignments[regular_idx] == component]
		if (length(component_index) == 0) {
			component_index <- regular_idx[seq_len(min(1L, regular_n))]
		}

		component_data <- x_list[component_index]
		mixing_proportions[component] <- length(component_index) / regular_n
		mean_matrices[[component]] <- Reduce(`+`, component_data) / length(component_data)

		row_cov <- matrix(0, r, r)
		col_cov <- matrix(0, p, p)
		for (x in component_data) {
			centered <- x - mean_matrices[[component]]
			row_cov <- row_cov + centered %*% t(centered)
			col_cov <- col_cov + t(centered) %*% centered
		}
		row_cov <- row_cov / (p * length(component_data))
		col_cov <- col_cov / (r * length(component_data))
		row_cov <- make_spd(row_cov)
		col_cov <- make_spd(col_cov)

		for (iter in seq_len(20)) {
			V_inv <- solve(col_cov)

			row_cov_new <- matrix(0, r, r)
			for (x in component_data) {
				centered <- x - mean_matrices[[component]]
				row_cov_new <- row_cov_new + centered %*% V_inv %*% t(centered)
			}
			row_cov_new <- row_cov_new / (p * length(component_data))
			row_cov_new <- make_spd(row_cov_new)

			U_inv <- solve(row_cov_new)

			col_cov_new <- matrix(0, p, p)
			for (x in component_data) {
				centered <- x - mean_matrices[[component]]
				col_cov_new <- col_cov_new + t(centered) %*% U_inv %*% centered
			}
			col_cov_new <- col_cov_new / (r * length(component_data))
			col_cov_new <- make_spd(col_cov_new)

			row_cov <- row_cov_new
			col_cov <- col_cov_new
		}

		# Apply trace constraint tr(U) = r at the end
		row_scale <- r / sum(diag(row_cov))
		row_cov <- row_cov * row_scale
		col_cov <- col_cov / row_scale
		# Positive scaling preserves SPD, no make_spd needed

		row_covariances[[component]] <- row_cov
		col_covariances[[component]] <- col_cov
	}

	pi0 <- noise_size / n
	if (pi0 > pi_max) pi0 <- pi_max
	# Allow pi0 to be very small (no hard floor); clamp only to [0, pi_max]
	pi0 <- max(0, min(pi0, pi_max))
	remaining <- 1 - pi0
	if (sum(mixing_proportions) > 0) {
		mixing_proportions <- mixing_proportions / sum(mixing_proportions) * remaining
	} else {
		mixing_proportions <- rep(remaining / g, g)
	}

	cluster_assignments[noise_idx] <- 0L

	fixed <- rimle_check_and_fix_eigenratio_init(row_covariances, col_covariances, gamma)

	list(
		pi0 = pi0,
		pi = mixing_proportions,
		M = mean_matrices,
		U = fixed$U,
		V = fixed$V,
		cluster = cluster_assignments
	)
}

#' Compute q-Nearest-Neighbor Distances
#'
#' Computes the distance from each observation to its q-th nearest neighbor
#' using RcppHNSW approximate nearest neighbors when available, otherwise
#' falls back to exact Frobenius distance computation.
#'
#' @param x_list List of matrices.
#' @param q Nearest neighbor order.
#' @return Numeric vector of q-NN distances.
#' @noRd
rimle_compute_knn_dists <- function(x_list, q, deterministic = FALSE) {
	n <- length(x_list)

	ann_dists <- tryCatch({
		if (!deterministic && requireNamespace("RcppHNSW", quietly = TRUE)) {
			stop("RcppHNSW not available")
		}
		x_mat <- do.call(rbind, lapply(x_list, as.vector))
		index <- RcppHNSW::hnsw_build(x_mat, dim_type = "euclidean")
		knn_result <- RcppHNSW::hnsw_query(index, x_mat, k = q + 1L)

		dists <- knn_result$distances
		if (is.matrix(dists)) {
			dists[, q + 1L, drop = TRUE]
		} else if (is.list(dists)) {
			vapply(dists, function(d) d[q + 1L], numeric(1))
		} else {
			stop("Unexpected distances format from RcppHNSW")
		}
	}, error = function(e) NULL)

	if (!is.null(ann_dists) &&
	    length(ann_dists) == n &&
	    all(is.finite(ann_dists)) &&
	    all(ann_dists >= 0)) {
		return(ann_dists)
	}

	frob_dists <- matrix(0, n, n)
	for (i in seq_len(n)) {
		for (j in seq_len(n)) {
			frob_dists[i, j] <- norm(x_list[[i]] - x_list[[j]], type = "F")
		}
	}
	diag(frob_dists) <- Inf
	apply(frob_dists, 1, function(row) sort(row)[q])
}

#' Hennig-Coretto Style Initialization for RIMLE
#'
#' Identifies low-density observations via q-NND and clusters the remaining
#' points using agglomerative hierarchical clustering.
#'
#' @param x_list List of matrices.
#' @param g Number of components.
#' @param pi_max Maximum noise proportion.
#' @param q Nearest neighbor order (default 3).
#' @return Initial parameter list with noise.
#' @noRd
rimle_hennig_coretto_init <- function(x_list, g, pi_max = 0.5, q = 3, gamma = 1000) {
	x_list <- rimle_validate_x_list(x_list)
	n <- length(x_list)
	r <- nrow(x_list[[1]])
	p <- ncol(x_list[[1]])

	if (!is.numeric(q) || length(q) != 1 || q < 1 || q > n - 1 || q != as.integer(q)) {
		stop(sprintf("'q' must be an integer between 1 and n - 1 (n = %d).", n))
	}
	q <- as.integer(q)

	knn_dists <- rimle_compute_knn_dists(x_list, q, deterministic = TRUE)

	noise_threshold <- quantile(knn_dists, probs = 1 - pi_max, names = FALSE)

	noise_idx <- which(knn_dists > noise_threshold)
	regular_idx <- which(knn_dists <= noise_threshold)

	pi0_init <- max(0, length(noise_idx) / n)
	pi0_init <- min(pi0_init, pi_max)

	if (length(regular_idx) < g) {
		warning("Not enough regular observations for HC init; falling back to random init.", call. = FALSE)
		init <- rimle_random_init(x_list, g, pi_max = pi_max, gamma = gamma)
		return(init)
	}

	regular_data <- x_list[regular_idx]

	x_mat <- do.call(rbind, lapply(regular_data, as.vector))
	hc_err <- NULL
	hc_model <- tryCatch({
	# mclust::hc internally does do.call(paste0("hc", modelName), ...),
	# which fails ("could not find function hcXXX") when mclust is loaded
	# but not attached. Call the model-specific function via the namespace
	# directly; this resolves regardless of attachment state.
	hc_fun <- tryCatch(
		get(paste0("hc", "EEE"), envir = asNamespace("mclust"), mode = "function"),
		error = function(e) NULL
	)
	if (is.null(hc_fun)) stop("mclust hcEEE unavailable")
	hc_fun(stats::dist(x_mat))
	}, error = function(e) {
	hc_err <<- conditionMessage(e)
	NULL
	})
	if (!is.null(hc_model)) {
	cluster_assignments <- mclust::hclass(hc_model, g)
	} else {
	warning(sprintf("mclust::hc initialization failed: %s; using base R hclust.", hc_err), call. = FALSE)
	d <- dist(x_mat)
	hc <- hclust(d, method = "ward.D2")
	cluster_assignments <- cutree(hc, k = g)
	}

	mixing_proportions <- numeric(g)
	mean_matrices <- vector("list", g)
	row_covariances <- vector("list", g)
	col_covariances <- vector("list", g)

	for (component in seq_len(g)) {
		component_index <- which(cluster_assignments == component)
		if (length(component_index) == 0) {
			component_index <- ((component - 1L) %% length(regular_idx)) + 1L
		}

		component_data <- regular_data[component_index]
		mixing_proportions[component] <- length(component_index) / n
		mean_matrices[[component]] <- Reduce(`+`, component_data) / length(component_data)

		row_cov <- matrix(0, r, r)
		col_cov <- matrix(0, p, p)
		for (x in component_data) {
			centered <- x - mean_matrices[[component]]
			row_cov <- row_cov + centered %*% t(centered)
			col_cov <- col_cov + t(centered) %*% centered
		}
		row_cov <- row_cov / (p * length(component_data))
		col_cov <- col_cov / (r * length(component_data))
		row_cov <- make_spd(row_cov)
		col_cov <- make_spd(col_cov)

		for (iter in seq_len(20)) {
			V_inv <- solve(col_cov)

			row_cov_new <- matrix(0, r, r)
			for (x in component_data) {
				centered <- x - mean_matrices[[component]]
				row_cov_new <- row_cov_new + centered %*% V_inv %*% t(centered)
			}
			row_cov_new <- row_cov_new / (p * length(component_data))
			row_cov_new <- make_spd(row_cov_new)

			U_inv <- solve(row_cov_new)

			col_cov_new <- matrix(0, p, p)
			for (x in component_data) {
				centered <- x - mean_matrices[[component]]
				col_cov_new <- col_cov_new + t(centered) %*% U_inv %*% centered
			}
			col_cov_new <- col_cov_new / (r * length(component_data))
			col_cov_new <- make_spd(col_cov_new)

			row_cov <- row_cov_new
			col_cov <- col_cov_new
		}

		# Apply trace constraint tr(U) = r at the end
		row_scale <- r / sum(diag(row_cov))
		row_cov <- row_cov * row_scale
		col_cov <- col_cov / row_scale
		# Positive scaling preserves SPD, no make_spd needed

		row_covariances[[component]] <- row_cov
		col_covariances[[component]] <- col_cov
	}

	mixing_proportions <- mixing_proportions / sum(mixing_proportions) * (1 - pi0_init)

	cluster_assignments_full <- integer(n)
	cluster_assignments_full[noise_idx] <- 0L
	cluster_assignments_full[regular_idx] <- cluster_assignments

	fixed <- rimle_check_and_fix_eigenratio_init(row_covariances, col_covariances, gamma)

	list(
		pi0 = pi0_init,
		pi = mixing_proportions,
		M = mean_matrices,
		U = fixed$U,
		V = fixed$V,
		cluster = cluster_assignments_full
	)
}

#' K-Means++ Initialization for RIMLE
#'
#' Performs k-means++ clustering in a whitened vectorized space to obtain
#' initial cluster assignments, then derives RIMLE parameters (mean matrices,
#' row/column covariances, mixing proportions) from those assignments.
#'
#' The matrix-to-vector transformation applies whitening: each matrix is
#' centered by the global mean, then decorrelated and scaled by the pooled
#' row and column covariance Cholesky factors before being vectorized.
#'
#' @param x_list List of matrices.
#' @param g Number of Gaussian components.
#' @param pi_max Maximum noise proportion.
#' @param nstart Number of k-means restarts.
#' @param use_parallel Logical: enable parallel nstart restarts for kmeans init.
#' @param n_cores Integer: number of parallel workers (NULL = auto).
#' @param gamma Eigenratio bound for constraint enforcement.
#' @return Initial parameter list with noise.
#' @noRd
rimle_kmeans_init <- function(x_list, g, pi_max = 0.5, nstart = 10,
                              use_parallel = FALSE, n_cores = NULL,
                              gamma = 1000) {
  x_list <- rimle_validate_x_list(x_list)
  n <- length(x_list)
  r <- nrow(x_list[[1]])
  p <- ncol(x_list[[1]])

  if (!is.numeric(nstart) || length(nstart) != 1 || !is.finite(nstart) || nstart < 1) {
    stop("'nstart' must be a positive numeric scalar.")
  }
  nstart <- as.integer(nstart)

  init_basis <- mv_init_whitening_basis(x_list)
  x_matrix <- mv_whitened_vectorized_matrices(x_list, init_basis)

  run_one_restart <- function(restart) {
    centers <- mv_kmeanspp_centers(x_matrix, g, n)
    fit <- tryCatch(
      kmeans(x_matrix, centers = centers, nstart = 1),
      error = function(e) NULL
    )

    if (is.null(fit)) {
      return(list(fit = NULL, score = -Inf))
    }

    candidate <- mv_compute_init_params(x_list, g, fit$cluster, init_method = "K-means")
    score <- mv_initialization_loglik(candidate, x_list, g)

    list(fit = candidate, score = score)
  }

  config <- mv_parallel_config(
    use_parallel = use_parallel,
    n_cores = n_cores,
    requested = "restart",
    n_tasks = nstart
  )

  if (config$active) {
    results <- mv_future_lapply(seq_len(nstart), run_one_restart, config)
  } else {
    results <- lapply(seq_len(nstart), run_one_restart)
  }

  best_fit <- NULL
  best_score <- -Inf
  for (res in results) {
    if (is.finite(res$score) && res$score > best_score) {
      best_score <- res$score
      best_fit <- res$fit
    }
  }

  if (is.null(best_fit)) {
    fallback <- kmeans(x_matrix, centers = mv_kmeanspp_centers(x_matrix, g, n), nstart = 1)
    cluster_assignments <- fallback$cluster
  } else {
    cluster_assignments <- best_fit$cluster
  }

  mixing_proportions <- numeric(g)
  mean_matrices <- vector("list", g)
  row_covariances <- vector("list", g)
  col_covariances <- vector("list", g)

  for (component in seq_len(g)) {
    component_index <- which(cluster_assignments == component)
    if (length(component_index) == 0) {
      component_index <- ((component - 1L) %% n) + 1L
    }

    component_data <- x_list[component_index]
    mixing_proportions[component] <- length(component_index) / n
    mean_matrices[[component]] <- Reduce(`+`, component_data) / length(component_data)

    row_cov <- matrix(0, r, r)
    col_cov <- matrix(0, p, p)
    for (x in component_data) {
      centered <- x - mean_matrices[[component]]
      row_cov <- row_cov + centered %*% t(centered)
      col_cov <- col_cov + t(centered) %*% centered
    }
    row_cov <- row_cov / (p * length(component_data))
    col_cov <- col_cov / (r * length(component_data))
    row_cov <- make_spd(row_cov)
    col_cov <- make_spd(col_cov)

    for (iter in seq_len(20)) {
      V_inv <- solve(col_cov)

      row_cov_new <- matrix(0, r, r)
      for (x in component_data) {
        centered <- x - mean_matrices[[component]]
        row_cov_new <- row_cov_new + centered %*% V_inv %*% t(centered)
      }
      row_cov_new <- row_cov_new / (p * length(component_data))
      row_cov_new <- make_spd(row_cov_new)

      U_inv <- solve(row_cov_new)

      col_cov_new <- matrix(0, p, p)
      for (x in component_data) {
        centered <- x - mean_matrices[[component]]
        col_cov_new <- col_cov_new + t(centered) %*% U_inv %*% centered
      }
      col_cov_new <- col_cov_new / (r * length(component_data))
      col_cov_new <- make_spd(col_cov_new)

      row_cov <- row_cov_new
      col_cov <- col_cov_new
    }

    # Apply trace constraint tr(U) = r at the end
    row_scale <- r / sum(diag(row_cov))
    row_cov <- row_cov * row_scale
    col_cov <- col_cov / row_scale
    # Positive scaling preserves SPD, no make_spd needed

    row_covariances[[component]] <- row_cov
    col_covariances[[component]] <- col_cov
  }

  pi0_init <- min(max(0, pi_max * 0.1), pi_max)
  remaining <- 1 - pi0_init
  if (sum(mixing_proportions) > 0) {
    mixing_proportions <- mixing_proportions / sum(mixing_proportions) * remaining
  } else {
    mixing_proportions <- rep(remaining / g, g)
  }

  fixed <- rimle_check_and_fix_eigenratio_init(row_covariances, col_covariances, gamma)

  list(
    pi0 = pi0_init,
    pi = mixing_proportions,
    M = mean_matrices,
    U = fixed$U,
    V = fixed$V,
    cluster = cluster_assignments
  )
}
