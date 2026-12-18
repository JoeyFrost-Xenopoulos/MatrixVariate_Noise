library(MATRIMLE)

score_otrimle <- getFromNamespace("rimle_otrimle_score", "MATRIMLE")
golden_section_search <- getFromNamespace(
	"rimle_golden_section_search", "MATRIMLE"
)
compute_omega_star <- getFromNamespace(
	"rimle_compute_omega_star", "MATRIMLE"
)
precompute_components <- getFromNamespace(
	"rimle_precompute_components", "MATRIMLE"
)
e_step_fast <- getFromNamespace(
	"rimle_e_step_fast", "MATRIMLE"
)

x_list <- list(
	matrix(0),
	matrix(1),
	matrix(-1),
	matrix(2)
)
fit <- list(
	g = 1L,
	z = cbind(c(1, 0.8, 0.4, 0.2), c(0, 0.2, 0.6, 0.8)),
	pi = 0.6,
	pi0 = 0.4,
	M = list(matrix(0)),
	U = list(matrix(1)),
	V = list(matrix(1))
)

score <- score_otrimle(fit, x_list, beta = 0)
distance <- c(0, 1, 1, 4)
weight <- fit$z[, 1]
unique_distance <- sort(unique(distance))
expected_ecdf <- vapply(unique_distance, function(value) {
	sum(weight[distance <= value]) / sum(weight)
}, numeric(1))
expected_discrepancy <- max(abs(
	expected_ecdf - pchisq(unique_distance, df = 1)
))

stopifnot(isTRUE(all.equal(score$discrepancy, expected_discrepancy)))
stopifnot(isTRUE(all.equal(score$score, expected_discrepancy)))
stopifnot(isTRUE(all.equal(
	score_otrimle(fit, x_list, beta = 0.5)$score - score$score,
	0.5 * fit$pi0
)))
stopifnot(isTRUE(all.equal(score$average_noise_responsibility, 0.4)))

low_density_x <- list(matrix(10), matrix(11))
omega_params <- list(
	M = list(matrix(0)),
	U = list(matrix(1)),
	V = list(matrix(1)),
	Zg = c(2, 0)
)
pi_max <- 0.1
k <- 1e-27
omega <- compute_omega_star(
	low_density_x, omega_params, g = 1, n = 2,
	k = k, Z0 = 0, pi_max = pi_max
)
stopifnot(omega > pi_max)
omega_params$pi <- 1 - omega
components <- precompute_components(omega_params, g = 1, r = 1, p = 1)
z <- e_step_fast(
	low_density_x, components, g = 1, n = 2,
	k = k, pi0 = omega, pi = omega_params$pi
)$z
stopifnot(abs(mean(z[, 2]) - pi_max) < 1e-6)

refined <- golden_section_search(
	lower = 1,
	upper = 100,
	score_fn = function(k) list(score = (log(k) - log(8))^2),
	max_iter = 25L
)
refined_scores <- vapply(refined, function(x) x$result$score, numeric(1))
refined_k <- refined[[which.min(refined_scores)]]$k
stopifnot(abs(log(refined_k / 8)) < 0.01)
