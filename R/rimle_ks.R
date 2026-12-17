#' Construct a coarse k search grid from an initialized partition.
#'
#' The upper bound is the largest fitted matrix-normal density among points
#' assigned to their initial Gaussian component.
#' @noRd
rimle_default_k_grid <- function(x_list, g, pi_max, gamma, q) {
	pilot <- rimle_hennig_coretto_init(
		x_list, g, pi_max = pi_max, q = q, gamma = gamma
	)
	log_density_max <- -Inf

	for (component in seq_len(g)) {
		indices <- which(pilot$cluster == component)
		if (length(indices) == 0L) next

		log_densities <- vapply(indices, function(i) {
			mv_log_density(
				x_list[[i]], pilot$M[[component]],
				pilot$U[[component]], pilot$V[[component]]
			)
		}, numeric(1))
		log_density_max <- max(log_density_max, log_densities)
	}

	if (!is.finite(log_density_max)) {
		stop("Could not derive a finite upper bound for the k search.",
		     call. = FALSE)
	}

	smallest_positive <- .Machine$double.xmin * .Machine$double.eps
	log_upper <- min(log_density_max, log(.Machine$double.xmax))
	log_upper <- max(log_upper, log(smallest_positive))
	log_lower <- max(log(smallest_positive), log_upper - 12 * log(10))
	positive_grid <- exp(seq(log_lower, log_upper, length.out = 7L))
	positive_grid <- unique(positive_grid[is.finite(positive_grid) & positive_grid > 0])

	if (length(positive_grid) < 2L) {
		positive_grid <- unique(c(smallest_positive, .Machine$double.xmin))
	}

	c(0, positive_grid)
}

#' Golden-section refinement on the log-k scale.
#'
#' @param lower Positive lower bound.
#' @param upper Positive upper bound.
#' @param score_fn Function returning a result with a numeric `score`.
#' @param max_iter Maximum refinement iterations.
#' @param tol Stopping tolerance on the log-k interval width.
#' @return List of evaluated k values and their results.
#' @noRd
rimle_golden_section_search <- function(lower, upper, score_fn,
					max_iter = 14L, tol = 1e-3) {
	if (!is.finite(lower) || !is.finite(upper) ||
	    lower <= 0 || upper <= lower) {
		stop("Golden-section bounds must be finite, positive, and increasing.",
		     call. = FALSE)
	}

	log_lower <- log(lower)
	log_upper <- log(upper)
	ratio <- (sqrt(5) - 1) / 2
	evaluations <- list()

	evaluate <- function(log_k) {
		k <- exp(log_k)
		result <- score_fn(k)
		evaluations[[length(evaluations) + 1L]] <<- list(k = k, result = result)
		result
	}

	x1 <- log_upper - ratio * (log_upper - log_lower)
	x2 <- log_lower + ratio * (log_upper - log_lower)
	result1 <- evaluate(x1)
	result2 <- evaluate(x2)

	for (iteration in seq_len(max_iter)) {
		if (log_upper - log_lower <= tol) break

		if (result1$score <= result2$score) {
			log_upper <- x2
			x2 <- x1
			result2 <- result1
			x1 <- log_upper - ratio * (log_upper - log_lower)
			result1 <- evaluate(x1)
		} else {
			log_lower <- x1
			x1 <- x2
			result1 <- result2
			x2 <- log_lower + ratio * (log_upper - log_lower)
			result2 <- evaluate(x2)
		}
	}

	evaluations
}

#' Automatic K Selection for RIMLE
#'
#' Selects the noise constant k using the OTRIMLE Gaussianity criterion.
#'
#' @param x_list List of matrices.
#' @param g Number of Gaussian components.
#' @param pi_max Maximum noise proportion.
#' @param gamma Eigenratio bound.
#' @param max_iter Maximum ECM iterations.
#' @param tol Convergence tolerance.
#' @param init Initialization method.
#' @param nstart Number of random restarts.
#' @param q Nearest neighbor order for Hennig-Coretto initialization.
#' @param k_grid Optional grid of k values to search.
#' @param beta Nonnegative penalty on the fitted noise proportion.
#' @param verbose Logical.
#' @param use_parallel Logical.
#' @param n_cores Number of parallel workers.
#' @param seed Integer: random seed for reproducible initialization (NULL = no seed).
#' @return Fitted RIMLE model with k_selection diagnostics.
#' @noRd
rimle_select_k <- function(x_list, g, pi_max = 0.5, gamma = 1000,
			   max_iter = 100, tol = 1e-6,
			   init = c("random", "hennig-coretto", "kmeans"),
			   nstart = 10, q = 3, k_grid = NULL, beta = 1 / 3,
			   verbose = FALSE, use_parallel = FALSE,
			   n_cores = NULL, seed = NULL) {
	init <- match.arg(init)
	x_list <- rimle_validate_x_list(x_list)
	n <- length(x_list)

	if (!is.numeric(beta) || length(beta) != 1L ||
	    !is.finite(beta) || beta < 0) {
		stop("'beta' must be a finite nonnegative number.", call. = FALSE)
	}

	use_golden_refinement <- is.null(k_grid)
	if (!use_golden_refinement) {
		if (!is.numeric(k_grid) || length(k_grid) == 0L ||
		    any(!is.finite(k_grid)) || any(k_grid < 0)) {
			stop("'k_grid' must contain finite, nonnegative values.", call. = FALSE)
		}
		k_grid <- unique(k_grid)
	}

	q_current <- as.integer(q)
	q_max <- n - 1L

	repeat {
		if (verbose && q_current != q) {
			cat(sprintf("Retrying k-grid search with q = %d\n", q_current))
		}

		coarse_grid <- if (use_golden_refinement) {
			rimle_default_k_grid(x_list, g, pi_max, gamma, q_current)
		} else {
			k_grid
		}

		evaluate_k_candidate <- function(current_k, parallel_search = FALSE) {
			if (verbose) {
				cat("  Testing k =", format(current_k, scientific = TRUE), "... ")
			}

			fit_result <- tryCatch(
				list(fit = rimle_fit_impl(
					x_list = x_list, g = g, k = current_k,
					pi_max = pi_max, gamma = gamma,
					max_iter = max_iter, tol = tol,
					init = init, nstart = nstart, q = q_current,
					use_parallel = use_parallel && !parallel_search,
					n_cores = n_cores, verbose = FALSE, seed = seed
				)),
				error = function(e) list(error = conditionMessage(e))
			)

			if (is.null(fit_result$fit)) {
				if (verbose) cat("fit failed\n")
				return(list(score = Inf, error = fit_result$error))
			}

			fit_noise <- fit_result$fit
			if (!isTRUE(fit_noise$converged)) {
				if (verbose) cat("fit did not converge\n")
				return(list(score = Inf, error = "ECM fit did not converge"))
			}

			score_result <- tryCatch(
				rimle_otrimle_score(fit_noise, x_list, beta),
				error = function(e) list(error = conditionMessage(e))
			)
			if (!is.null(score_result$error)) {
				if (verbose) cat("scoring failed\n")
				return(c(list(score = Inf), score_result))
			}

			if (verbose) {
				cat(sprintf("criterion = %.4f (D = %.4f, pi0 = %.3f)\n",
					    score_result$score, score_result$discrepancy,
					    score_result$noise_proportion))
			}

			score_result
		}

		grid_config <- mv_parallel_config(
			use_parallel = use_parallel,
			n_cores = n_cores,
			parallel_strategy = "auto",
			requested = "grid",
			n_tasks = length(coarse_grid)
		)

		if (grid_config$active) {
			coarse_results <- mv_future_lapply(
				coarse_grid, evaluate_k_candidate, grid_config,
				parallel_search = TRUE
			)
		} else {
			coarse_results <- lapply(coarse_grid, evaluate_k_candidate)
		}

		candidate_k <- coarse_grid
		candidate_results <- coarse_results

		if (use_golden_refinement) {
			positive_indices <- which(coarse_grid > 0)
			positive_best <- which.min(vapply(
				coarse_results[positive_indices], function(result) result$score,
				numeric(1)
			))
			best_grid_index <- positive_indices[positive_best]

			if (is.finite(coarse_results[[best_grid_index]]$score) &&
			    best_grid_index > min(positive_indices) &&
			    best_grid_index < max(positive_indices)) {
				if (verbose) {
					cat("Refining the best coarse interval with golden-section search.\n")
				}
				refined <- rimle_golden_section_search(
					lower = coarse_grid[best_grid_index - 1L],
					upper = coarse_grid[best_grid_index + 1L],
					score_fn = function(k) evaluate_k_candidate(k),
					max_iter = 14L
				)
				candidate_k <- c(candidate_k, vapply(refined, `[[`, numeric(1), "k"))
				candidate_results <- c(
					candidate_results,
					lapply(refined, `[[`, "result")
				)
			}
		}

		candidate_scores <- vapply(candidate_results, function(result) {
			result$score
		}, numeric(1))

		if (!all(is.infinite(candidate_scores))) {
			break
		}

		if (init != "hennig-coretto" || q_current >= q_max) {
			failure_messages <- vapply(candidate_results, function(result) {
				if (is.null(result$error)) "unknown candidate failure" else result$error
			}, character(1))
			stop(sprintf(
				"All candidate k values failed during OTRIMLE selection: %s",
				paste(unique(failure_messages), collapse = "; ")
			), call. = FALSE)
		}

		q_current <- q_current + 1L
	}

	best_idx <- which.min(candidate_scores)
	selected_k <- candidate_k[best_idx]

	if (verbose) {
		cat(sprintf("\nSelected optimal k = %e (criterion = %.4f)\n",
			    selected_k, candidate_scores[best_idx]))
	}

	final_fit <- rimle_fit_impl(x_list = x_list, g = g, k = selected_k,
				    pi_max = pi_max, gamma = gamma,
				    max_iter = max_iter, tol = tol,
				    init = init, nstart = nstart, q = q_current,
				    use_parallel = use_parallel, n_cores = n_cores,
				    verbose = verbose, seed = seed)

	final_fit$k_selection <- list(
		selected_k = selected_k,
		selected_at_boundary = if (use_golden_refinement) {
			positive_bounds <- range(coarse_grid[coarse_grid > 0])
			selected_k == 0 || selected_k %in% positive_bounds
		} else {
			selected_k == min(candidate_k) || selected_k == max(candidate_k)
		},
		search_method = if (use_golden_refinement) {
			"coarse grid with golden-section refinement"
		} else {
			"supplied grid"
		},
		k_grid = candidate_k,
		beta = beta,
		scores = candidate_scores,
		discrepancies = vapply(candidate_results, function(x) {
			if (is.null(x$discrepancy)) NA_real_ else x$discrepancy
		}, numeric(1)),
		noise_proportions = vapply(candidate_results, function(x) {
			if (is.null(x$noise_proportion)) NA_real_ else x$noise_proportion
		}, numeric(1)),
		average_noise_responsibilities = vapply(candidate_results, function(x) {
			if (is.null(x$average_noise_responsibility)) NA_real_ else x$average_noise_responsibility
		}, numeric(1)),
		component_discrepancies = lapply(candidate_results, function(x) {
			x$component_discrepancies
		}),
		errors = vapply(candidate_results, function(x) {
			if (is.null(x$error)) NA_character_ else x$error
		}, character(1))
	)

	structure(final_fit, class = "rimle_fit")
}

#' OTRIMLE-Style Matrix-Normality Criterion
#'
#' Computes the componentwise, posterior-weighted discrepancy between
#' squared Mahalanobis distances and their chi-square reference distribution.
#'
#' @param fit A converged RIMLE fit.
#' @param x_list List of observed matrices.
#' @param beta Noise-proportion penalty.
#' @return Criterion and its componentwise diagnostics.
#' @noRd
rimle_otrimle_score <- function(fit, x_list, beta) {
	n <- length(x_list)
	g <- fit$g
	df <- nrow(x_list[[1]]) * ncol(x_list[[1]])

	if (is.null(fit$z) || nrow(fit$z) != n || ncol(fit$z) != g + 1L) {
		stop("RIMLE fit has invalid posterior responsibilities.", call. = FALSE)
	}
	if (length(fit$pi) != g || any(!is.finite(fit$pi)) ||
	    sum(fit$pi) <= 0) {
		stop("RIMLE fit has invalid Gaussian mixing proportions.", call. = FALSE)
	}

	r <- nrow(x_list[[1]])
	p <- ncol(x_list[[1]])
	comps <- rimle_precompute_components(fit, g, r, p)
	component_discrepancies <- numeric(g)
	for (component in seq_len(g)) {
		weights <- fit$z[, component]
		effective_size <- sum(weights)
		if (!is.finite(effective_size) || effective_size <= 0) {
			stop(sprintf("Component %d has no effective observations.", component),
			     call. = FALSE)
		}

		cp <- comps[[component]]
		distances <- vapply(seq_len(n), function(i) {
			centered <- x_list[[i]] - cp$M
			row_inv_centered <- backsolve(
				cp$U_chol,
				forwardsolve(t(cp$U_chol), centered)
			)
			sum(row_inv_centered * (centered %*% cp$V_inv))
		}, numeric(1))

		valid <- is.finite(distances) & is.finite(weights) & weights > 0
		if (!any(valid)) {
			stop(sprintf("Component %d has no finite weighted distances.", component),
			     call. = FALSE)
		}

		distances <- distances[valid]
		weights <- weights[valid]
		order_idx <- order(distances)
		sorted_distances <- distances[order_idx]
		sorted_weights <- weights[order_idx]
		group_ends <- which(!duplicated(sorted_distances, fromLast = TRUE))
		weighted_cdf <- cumsum(sorted_weights)[group_ends] / sum(sorted_weights)
		reference_cdf <- stats::pchisq(sorted_distances[group_ends], df = df)
		component_discrepancies[component] <- max(abs(weighted_cdf - reference_cdf))
	}

	gaussian_mass <- sum(fit$pi)
	discrepancy <- sum(fit$pi * component_discrepancies) / gaussian_mass
	noise_proportion <- fit$pi0
	average_noise_responsibility <- mean(fit$z[, g + 1L])
	score <- discrepancy + beta * noise_proportion

	if (!is.finite(score)) {
		stop("OTRIMLE selection criterion is non-finite.", call. = FALSE)
	}

	list(
		score = score,
		discrepancy = discrepancy,
		component_discrepancies = component_discrepancies,
		noise_proportion = noise_proportion,
		average_noise_responsibility = average_noise_responsibility
	)
}
