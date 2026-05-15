# Internal helpers: genetic operators (crossover and mutation).
#
# Vectorised in 0.3.0. The inner `for (j in seq_len(num_k))` loop in the
# k-point crossover has been replaced by a single random mask over the
# k columns, applied to both children at once. Mutation now uses one
# vectorised draw to decide which individuals mutate.

generate.crossover.k.points <- function(pop_size, num_k, population.from,
                                        population.to, rat_cross) {
  p <- 0.50

  for (i in seq(1L, pop_size, by = 2L)) {
    parejas <- sample.int(pop_size, 2L, replace = FALSE)
    cruce <- stats::runif(1L)

    if (cruce < rat_cross) {
      # Build a length-num_k boolean mask in one draw.
      take_from_1 <- stats::runif(num_k) <= p
      idx <- seq_len(num_k)
      # Child 1: positions where take_from_1 come from parent 1, others from 2.
      population.to[i,       idx] <- ifelse(take_from_1,
                                            population.from[parejas[1L], idx],
                                            population.from[parejas[2L], idx])
      population.to[(i + 1L), idx] <- ifelse(take_from_1,
                                             population.from[parejas[2L], idx],
                                             population.from[parejas[1L], idx])
    } else {
      population.to[i,       seq_len(num_k)] <- population.from[parejas[1L], seq_len(num_k)]
      population.to[(i + 1L), seq_len(num_k)] <- population.from[parejas[2L], seq_len(num_k)]
    }
  }
  population.to
}

generate.mutation.random.controller <- function(pop_size, num_k, population,
                                                rat_muta, num_objects) {
  # Decide in one draw which individuals mutate.
  mutates <- stats::runif(pop_size) < rat_muta
  mutating_idx <- which(mutates)
  if (length(mutating_idx) == 0L) return(population)

  for (p in mutating_idx) {
    posicion_mutar <- sample.int(num_k, 1L)
    medoide <- sample.int(num_objects, 1L)
    population[p, posicion_mutar] <- medoide
  }
  population
}
