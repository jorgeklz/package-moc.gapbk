# Internal helpers: population construction and feasibility repair.
# Not exported.

generate.initial.population <- function(num_objects, num_k, pop_size) {
  population.P <- t(sapply(seq_len(pop_size),
                           function(x) sample.int(num_objects, num_k,
                                                  replace = FALSE)))
  as.matrix(population.P)
}

# Replace duplicated medoids per individual with fresh draws from the
# complement set. The 0.2.x version called duplicated() and which() up
# to len(dup) times per individual; 0.3.0 keeps doing this loop because
# `sample.int` over the pool requires a deterministic per-row context,
# but uses the complement directly instead of resampling blindly.
verify.feasibility <- function(population, par_destino, num_objects) {
  if (is.null(dim(population))) {
    population <- matrix(population, nrow = 1L)
  }
  for (p in seq_len(nrow(population))) {
    row_p <- population[p, ]
    dup <- which(duplicated(row_p))
    safety <- 0L
    while (length(dup) > 0L && safety < num_objects) {
      pool <- setdiff(seq_len(num_objects), row_p)
      n_need <- length(dup)
      if (length(pool) == 0L) break
      replacements <- if (length(pool) <= n_need) pool
                      else sample(pool, n_need, replace = FALSE)
      # If the pool was smaller than n_need, fill the rest with random
      # picks (collisions handled in the next loop iteration).
      if (length(replacements) < n_need) {
        replacements <- c(replacements,
                          sample.int(num_objects,
                                     n_need - length(replacements),
                                     replace = TRUE))
      }
      row_p[dup] <- replacements
      dup <- which(duplicated(row_p))
      safety <- safety + 1L
    }
    population[p, ] <- row_p
  }
  population
}
