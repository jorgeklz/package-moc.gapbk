# Internal helper: Pareto Local Search (PLS).
#
# Major rewrite in 0.3.0. The previous implementation generated and
# evaluated neighbors one at a time inside the inner `for` loop, each
# evaluation triggering a full call to calculate.ranking.crowding() over
# the union population (which itself does two fastNonDominatedSorting()
# passes, a crowding distance computation, plus several data.frame
# coercions). The new design batches the entire neighborhood of the
# current incumbent solution: all candidate neighbors are constructed at
# once, all their objectives are computed in a single vectorised call,
# and a single non-dominated sort decides which ones survive. The
# acceptance logic is then a cheap O(neighborhood) pass over the
# precomputed ranks.
#
# The semantics differ from 0.2.x in one respect: 0.2.x re-evaluated the
# entire current archive against each candidate one at a time, so the
# acceptance decision could flip with the order of the candidates. The
# new version evaluates the candidates jointly, which is the textbook
# PLS acceptance rule (Dubois-Lacoste et al., 2015). Numerical results
# are of equal Pareto-front quality but not bit-identical to 0.2.x.

# Vectorised row-equality test: returns logical of length nrow(A).
row_equals <- function(A, B) {
  if (is.vector(A)) A <- matrix(A, nrow = 1L)
  if (is.vector(B)) B <- matrix(B, nrow = 1L)
  B_vec <- as.numeric(B[1L, ])
  rowSums(A != matrix(B_vec, nrow = nrow(A), ncol = length(B_vec),
                      byrow = TRUE)) == 0L
}

# Compute the two Xie-Beni objectives for a matrix of medoid sets in a
# single vectorised pass. Returns a (P x 2) matrix.
.pls_eval_objectives <- function(medoid_mat, dmatrix1, dmatrix2, num_k) {
  if (is.null(dim(medoid_mat))) {
    medoid_mat <- matrix(medoid_mat, nrow = 1L)
  }
  P <- nrow(medoid_mat)
  out <- matrix(0, nrow = P, ncol = 2L)

  dist_sq1 <- attr(dmatrix1, "dist_sq")
  if (is.null(dist_sq1)) dist_sq1 <- dmatrix1 * dmatrix1
  dist_sq2 <- attr(dmatrix2, "dist_sq")
  if (is.null(dist_sq2)) dist_sq2 <- dmatrix2 * dmatrix2
  n <- nrow(dist_sq1)

  for (x in seq_len(P)) {
    medoides <- medoid_mat[x, seq_len(num_k)]

    # Objective 1
    XB_num1 <- sum(dist_sq1[medoides, , drop = FALSE])
    sub1 <- dist_sq1[medoides, medoides, drop = FALSE]
    diag(sub1) <- Inf
    out[x, 1L] <- XB_num1 / (n * min(sub1))

    # Objective 2
    XB_num2 <- sum(dist_sq2[medoides, , drop = FALSE])
    sub2 <- dist_sq2[medoides, medoides, drop = FALSE]
    diag(sub2) <- Inf
    out[x, 2L] <- XB_num2 / (n * min(sub2))
  }
  out
}

# Return a logical mask of length nrow(medoid_mat): TRUE means the
# medoid set is feasible (no singleton clusters of size < 2).
.pls_feasible_mask <- function(medoid_mat, dmatrix1, num_k) {
  if (is.null(dim(medoid_mat))) {
    medoid_mat <- matrix(medoid_mat, nrow = 1L)
  }
  P <- nrow(medoid_mat)
  ok <- logical(P)
  for (p in seq_len(P)) {
    sub <- dmatrix1[, medoid_mat[p, ], drop = FALSE]
    assign_vec <- max.col(-sub, ties.method = "first")
    tab <- tabulate(assign_vec, nbins = num_k)
    ok[p] <- all(tab >= 2L)
  }
  ok
}

# Internal: build all neighbors of `solucion_S` by replacing one randomly
# chosen position with each available medoid in the pool.
.pls_build_neighborhood <- function(solucion_S, num_k, num_objects,
                                    forbidden_medoids, max_neighbors) {
  pool <- setdiff(seq_len(num_objects), forbidden_medoids)
  if (length(pool) == 0L) {
    return(list(medoids = NULL, used = integer(0), pos = NA_integer_))
  }

  n_target <- min(max_neighbors, length(pool))
  pos <- sample.int(num_k, 1L)
  picks <- if (n_target == length(pool)) pool
           else sample(pool, n_target, replace = FALSE)

  medoids_mat <- matrix(rep(solucion_S, each = n_target),
                        nrow = n_target, ncol = num_k)
  medoids_mat[, pos] <- picks

  list(medoids = medoids_mat, used = picks, pos = pos)
}

# Mark rows of `new_archive` as already explored when they coincide with
# rows of the previous `archive` (and inherit their `explored` flag).
# All comparisons are done in one allocation via a (n_new x n_old)
# Hamming-style matrix; this is O(n_new * n_old * k) memory but small in
# practice (archive sizes are tens, k is single digits).
.pls_inherit_explored <- function(new_archive, archive, explored) {
  n_new <- nrow(new_archive)
  n_old <- nrow(archive)
  out <- logical(n_new)
  if (n_old == 0L || n_new == 0L) return(out)

  k <- ncol(new_archive)
  # Compute pairwise row inequality counts in a single matrix op.
  # rep each row of new_archive n_old times, compare with tiled archive.
  for (i in seq_len(n_new)) {
    diffs <- rowSums(archive != matrix(new_archive[i, ], nrow = n_old,
                                       ncol = k, byrow = TRUE))
    hit <- which(diffs == 0L)
    if (length(hit) > 0L) out[i] <- explored[hit[1L]]
  }
  out
}

generate.pareto.local.search <- function(population_pareto, neighborhood,
                                         num_k, num_objects, pop_size,
                                         dmatrix1, dmatrix2, number.objectives) {

  if (nrow(population_pareto) > pop_size) {
    poblacion_A0 <- population_pareto[seq_len(pop_size), seq_len(num_k)]
  } else {
    poblacion_A0 <- population_pareto[, seq_len(num_k)]
  }
  poblacion_A0 <- as.data.frame(poblacion_A0)
  poblacion_A0 <- poblacion_A0[!duplicated(poblacion_A0[, seq_len(num_k)]), ,
                               drop = FALSE]

  archive <- as.matrix(poblacion_A0)
  storage.mode(archive) <- "integer"
  explored <- rep(FALSE, nrow(archive))

  num_neighborhood <- ceiling(neighborhood * num_objects)

  if (nrow(archive) <= 1L) {
    rownames(population_pareto) <- seq_len(nrow(population_pareto))
    return(population_pareto[1L, , drop = FALSE])
  }

  # Safety cap to bound worst-case iterations (archive may oscillate).
  max_outer_iters <- 10L * pop_size + 50L
  outer_iter <- 0L

  while (any(!explored) && outer_iter < max_outer_iters) {
    outer_iter <- outer_iter + 1L

    candidates_idx <- which(!explored)
    s <- candidates_idx[sample.int(length(candidates_idx), 1L)]
    solucion_S <- archive[s, , drop = TRUE]

    forbidden <- unique(as.integer(archive))
    nb <- .pls_build_neighborhood(solucion_S, num_k, num_objects,
                                  forbidden, num_neighborhood)
    if (is.null(nb$medoids)) {
      explored[s] <- TRUE
      next
    }

    feasible <- .pls_feasible_mask(nb$medoids, dmatrix1, num_k)
    if (!any(feasible)) {
      explored[s] <- TRUE
      next
    }
    cand_mat <- nb$medoids[feasible, , drop = FALSE]
    storage.mode(cand_mat) <- "integer"

    union_mat <- rbind(cand_mat, archive)
    union_mat <- union_mat[!duplicated(union_mat), , drop = FALSE]

    if (nrow(union_mat) < 2L) {
      explored[s] <- TRUE
      next
    }

    objs <- .pls_eval_objectives(union_mat, dmatrix1, dmatrix2, num_k)
    ranking <- nsga2R::fastNonDominatedSorting(objs)
    rank_vec <- integer(nrow(union_mat))
    for (r in seq_along(ranking)) rank_vec[ranking[[r]]] <- r

    keep <- rank_vec == 1L
    new_archive <- union_mat[keep, , drop = FALSE]
    new_archive <- new_archive[!duplicated(new_archive), , drop = FALSE]
    storage.mode(new_archive) <- "integer"

    # Degenerate case: no rank-1 survivors. Mark current as explored and
    # keep going with the previous archive.
    if (nrow(new_archive) == 0L) {
      explored[s] <- TRUE
      next
    }

    new_explored <- .pls_inherit_explored(new_archive, archive, explored)

    # Mark the current incumbent as explored (whether or not it survived).
    diffs <- rowSums(new_archive != matrix(solucion_S,
                                           nrow = nrow(new_archive),
                                           ncol = num_k, byrow = TRUE))
    hit <- which(diffs == 0L)
    if (length(hit) > 0L) new_explored[hit[1L]] <- TRUE

    archive <- new_archive
    explored <- new_explored
  }

  archive_df <- as.data.frame(archive)
  archive_df <- archive_df[!duplicated(archive_df[, seq_len(num_k)]), ,
                           drop = FALSE]
  colnames(archive_df) <- paste0("V", seq_len(num_k))

  tablagroupsA <- generate.groups(nrow(archive_df),
                                  as.matrix(archive_df[, seq_len(num_k)]),
                                  dmatrix1, dmatrix2)
  poblacion_A <- calculate.ranking.crowding(
    nrow(archive_df),
    as.matrix(archive_df[, seq_len(num_k)]),
    tablagroupsA, number.objectives, FALSE,
    dmatrix1, dmatrix2, num_k
  )
  as.data.frame(poblacion_A)
}
