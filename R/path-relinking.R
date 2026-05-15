# Internal helper: Path-Relinking (PR).
#
# Uses foreach::`%dopar%` registered through doParallel.
# The MPI backend (doMPI) has been removed for CRAN compliance because
# doMPI requires Rmpi, which depends on a system-level MPI installation
# and currently fails CRAN checks on macOS.
#
# Performance notes for 0.3.0
# ---------------------------
# The previous version applied setdiff() to data.frames, which forces R
# to use the slow generic dispatch path. Since solutions are vectors of
# integer medoid indices, the symmetric difference reduces to integer
# set operations, which run in C.
#
# Inside the `while` loop, only the BEST intermediate solution (ranked
# by Pareto + crowding) was kept and used as the next `s_initial`. The
# previous code therefore evaluated the full ranking-crowding pipeline
# over `n_movs` intermediate solutions just to pick the head. The new
# code skips the full sort: it computes the two objectives in one
# vectorised pass and uses nsga2R::fastNonDominatedSorting() once on the
# (n_movs x 2) matrix, then picks any rank-1 solution as the next pivot.
# This avoids the expensive cbind() / data.frame round-trips that the
# generic calculate.ranking.crowding() performs.
#
# The cluster is reused across the inner loop iterations (each PR pair
# is one task) via foreach + doParallel, exactly as before.

#' @importFrom foreach %dopar%
NULL

# Pick a rank-1 candidate among a batch of intermediate solutions.
# Returns the row index (1-based) into medoid_mat of the survivor, or
# NA_integer_ if no row is feasible.
.pr_pick_best <- function(medoid_mat, dmatrix1, dmatrix2, num_k) {
  if (is.null(dim(medoid_mat))) {
    medoid_mat <- matrix(medoid_mat, nrow = 1L)
  }
  if (nrow(medoid_mat) == 0L) return(NA_integer_)

  # Feasibility filter
  ok <- logical(nrow(medoid_mat))
  for (p in seq_len(nrow(medoid_mat))) {
    sub <- dmatrix1[, medoid_mat[p, ], drop = FALSE]
    assign_vec <- max.col(-sub, ties.method = "first")
    tab <- tabulate(assign_vec, nbins = num_k)
    ok[p] <- all(tab >= 2L)
  }
  if (!any(ok)) return(NA_integer_)
  feasible_idx <- which(ok)
  feasible_mat <- medoid_mat[feasible_idx, , drop = FALSE]

  # Vectorised XB objective evaluation
  dist_sq1 <- attr(dmatrix1, "dist_sq")
  if (is.null(dist_sq1)) dist_sq1 <- dmatrix1 * dmatrix1
  dist_sq2 <- attr(dmatrix2, "dist_sq")
  if (is.null(dist_sq2)) dist_sq2 <- dmatrix2 * dmatrix2
  n <- nrow(dist_sq1)

  P <- nrow(feasible_mat)
  objs <- matrix(0, nrow = P, ncol = 2L)
  for (x in seq_len(P)) {
    medoides <- feasible_mat[x, seq_len(num_k)]
    s1 <- dist_sq1[medoides, medoides, drop = FALSE]; diag(s1) <- Inf
    s2 <- dist_sq2[medoides, medoides, drop = FALSE]; diag(s2) <- Inf
    objs[x, 1L] <- sum(dist_sq1[medoides, , drop = FALSE]) / (n * min(s1))
    objs[x, 2L] <- sum(dist_sq2[medoides, , drop = FALSE]) / (n * min(s2))
  }

  if (P == 1L) return(feasible_idx[1L])

  ranking <- nsga2R::fastNonDominatedSorting(objs)
  # Among rank-1, prefer the smallest index (deterministic tie-break).
  feasible_idx[ranking[[1L]][1L]]
}

generate.path.relinking <- function(population_mejorar, num_k, dmatrix1,
                                    dmatrix2, number.objectives, cores) {

  i <- NULL  # silence R CMD check NOTE inside %dopar%

  lista_funciones <- c("generate.initial.population",
                       "generate.groups",
                       "verify.feasibility",
                       "singletons.delete",
                       "singletons.repair",
                       "generate.crossover.k.points",
                       "generate.mutation.random.controller",
                       "calculate.objective.functions",
                       "calculate.ranking.crowding",
                       "calculate.ranking",
                       "calculate.objectives.range",
                       "generate.results",
                       ".pr_pick_best")

  lista_paquetes <- c("stats", "nsga2R",
                      "foreach", "parallel", "doParallel", "utils")

  if (nrow(population_mejorar) <= 1L) {
    warning("It is not possible to apply Path-Relinking (only one solution available).")
    rownames(population_mejorar) <- seq_len(nrow(population_mejorar))
    return(population_mejorar)
  }

  # Build (i, j) pairs in both directions.
  if (nrow(population_mejorar) == 2L) {
    pares_normal  <- t(c(1L, 2L))
    pares_inverso <- t(c(2L, 1L))
  } else {
    pares_normal  <- t(utils::combn(nrow(population_mejorar), 2L))
    pares_inverso <- pares_normal[, c(2L, 1L)]
  }
  pares <- rbind(pares_normal, pares_inverso)

  # Cluster setup: registered once and shut down on exit.
  mopr <- parallel::makeCluster(cores)
  doParallel::registerDoParallel(mopr)
  on.exit(parallel::stopCluster(mopr), add = TRUE)

  # The medoid matrix is what every worker actually needs.
  pop_mat <- as.matrix(population_mejorar[, seq_len(num_k), drop = FALSE])
  storage.mode(pop_mat) <- "integer"

  iteraciones_path <- foreach::foreach(
    i = seq_len(nrow(pares)),
    .export = lista_funciones,
    .packages = lista_paquetes,
    .combine = rbind
  ) %dopar% {

    s_initial <- as.integer(pop_mat[pares[i, 1L], , drop = TRUE])
    s_guide   <- as.integer(pop_mat[pares[i, 2L], , drop = TRUE])

    # Vector-level symmetric differences (integer set operations).
    to_remove <- setdiff(s_initial, s_guide)
    to_add    <- setdiff(s_guide, s_initial)
    soluciones_path <- matrix(integer(0), ncol = num_k)

    # Safety cap: at most num_k swaps possible before s_initial == s_guide.
    max_steps <- num_k + 1L
    step <- 0L

    while (length(to_remove) > 0L && step < max_steps) {
      step <- step + 1L
      n_movs <- length(to_remove)

      # Build n_movs intermediates in one allocation: each row is
      # s_initial with one removed-medoid replaced by one added-medoid.
      inter_mat <- matrix(rep(s_initial, each = n_movs),
                          nrow = n_movs, ncol = num_k)
      # For each row mov, find which column holds to_remove[mov] and
      # replace it with to_add[mov].
      pos_per_row <- match(to_remove, s_initial)
      for (mov in seq_len(n_movs)) {
        inter_mat[mov, pos_per_row[mov]] <- to_add[mov]
      }
      storage.mode(inter_mat) <- "integer"

      # Drop infeasible / pick best in one fused pass.
      best_idx <- .pr_pick_best(inter_mat, dmatrix1, dmatrix2, num_k)
      if (is.na(best_idx)) {
        # No feasible intermediate; jump to the guide and stop.
        s_initial <- s_guide
        break
      }

      next_pivot <- inter_mat[best_idx, , drop = TRUE]
      soluciones_path <- rbind(soluciones_path, next_pivot)
      s_initial <- as.integer(next_pivot)

      # Refresh set differences (cheap integer setdiff).
      to_remove <- setdiff(s_initial, s_guide)
      to_add    <- setdiff(s_guide, s_initial)
    }

    soluciones_path
  }

  # Merge population_mejorar with the new intermediates, dedupe, and
  # filter by the standard ranking-crowding pipeline.
  if (is.null(iteraciones_path) || length(iteraciones_path) == 0L) {
    soluciones_merge <- pop_mat
  } else {
    # foreach's rbind combine may return a vector when only one row was
    # produced across all workers; coerce to matrix shape (?, num_k).
    if (is.null(dim(iteraciones_path))) {
      iteraciones_path <- matrix(iteraciones_path, ncol = num_k)
    }
    soluciones_merge <- rbind(pop_mat, as.matrix(iteraciones_path))
    storage.mode(soluciones_merge) <- "integer"
  }
  soluciones_merge <- soluciones_merge[!duplicated(soluciones_merge), ,
                                       drop = FALSE]

  tablagroupsMerge <- generate.groups(
    nrow(soluciones_merge),
    soluciones_merge,
    dmatrix1, dmatrix2
  )
  arreglar <- singletons.delete(tablagroupsMerge, soluciones_merge, num_k)
  soluciones_merge <- arreglar$poblacion
  tablagroupsMerge <- arreglar$groups

  if (length(arreglar$groups) > 0L) {
    dominanciasMerge <- calculate.ranking.crowding(
      nrow(soluciones_merge),
      as.matrix(soluciones_merge[, seq_len(num_k)]),
      tablagroupsMerge, number.objectives, FALSE,
      dmatrix1, dmatrix2, num_k
    )
    dominanciasMerge <- as.data.frame(dominanciasMerge)
    soluciones_no_dominadas <- subset(dominanciasMerge,
                                      dominanciasMerge$paretoranking == "1")
    soluciones_no_dominadas <- soluciones_no_dominadas[
      !duplicated(soluciones_no_dominadas[, seq_len(num_k)]), ,
      drop = FALSE
    ]
    rownames(soluciones_no_dominadas) <- seq_len(nrow(soluciones_no_dominadas))
  } else {
    soluciones_no_dominadas <- population_mejorar
  }

  soluciones_no_dominadas
}
