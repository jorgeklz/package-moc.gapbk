# =============================================================================
# data-raw/generate_geneexpr.R
#
# Script que genera el dataset sintético `geneexpr` incluido en moc.gapbk.
# Reproduce los datos exactamente desde la semilla fijada y los guarda en
# `data/geneexpr.rda` listo para usarse con `data(geneexpr)`.
#
# Para regenerar el dataset desde cero, ejecutar este script desde la raíz
# del paquete:
#
#   source("data-raw/generate_geneexpr.R")
#
# Diseño biológico del dataset
# ----------------------------
# Se simulan 100 genes pertenecientes a 5 procesos biológicos disjuntos
# (p1, p2, p3, p4, p5), medidos en 20 condiciones experimentales.
#
# Para cada proceso se sortea un patrón de expresión "prototipo" (vector
# de 20 condiciones) y los genes de ese proceso se distribuyen alrededor
# del prototipo con ruido gaussiano. Esto simula el comportamiento
# típico de genes coregulados.
#
# Adicionalmente se construye una matriz de similitud semántica de Gene
# Ontology (GO) simulada: genes del mismo proceso tienen alta similitud
# semántica, y la similitud decae entre procesos. Esto simula el
# conocimiento biológico a priori que la versión multiobjetivo de
# moc.gapbk explota como segunda matriz de distancia.
#
# La estructura final del objeto `geneexpr` es una lista nombrada con:
#   $expression : matriz 100 x 20 de valores de expresión (genes x cond.)
#   $go_sim     : matriz 100 x 100 de similitud semántica simulada
#   $process    : factor de longitud 100 con la etiqueta verdadera
#                 del proceso biológico de cada gen (ground truth)
# =============================================================================

set.seed(2026)

n_genes        <- 100L
n_conditions   <- 20L
n_processes    <- 5L
genes_per_proc <- n_genes / n_processes  # 20 genes por proceso

# -----------------------------------------------------------------------------
# 1. Patrones de expresión prototipo por proceso biológico
# -----------------------------------------------------------------------------
# Cada proceso tiene un perfil temporal distinto a lo largo de las 20
# condiciones. Mezclamos seno, coseno y desplazamientos para que sean
# linealmente independientes.
t_grid <- seq(0, 4 * pi, length.out = n_conditions)
proto  <- matrix(0, nrow = n_processes, ncol = n_conditions)
proto[1L, ] <- 2.0 * sin(t_grid)
proto[2L, ] <- 2.0 * cos(t_grid)
proto[3L, ] <- 1.5 * sin(0.5 * t_grid) + 0.8
proto[4L, ] <- -2.0 * cos(0.7 * t_grid) - 0.5
proto[5L, ] <- 1.5 * (t_grid / max(t_grid)) - 0.75   # tendencia lineal

# -----------------------------------------------------------------------------
# 2. Matriz de expresión: cada gen es prototipo + ruido gaussiano
# -----------------------------------------------------------------------------
expression <- matrix(0, nrow = n_genes, ncol = n_conditions)
process_id <- integer(n_genes)

for (p in seq_len(n_processes)) {
  idx <- ((p - 1L) * genes_per_proc + 1L):(p * genes_per_proc)
  process_id[idx] <- p
  # Ruido moderado: sigma = 0.5
  noise <- matrix(stats::rnorm(genes_per_proc * n_conditions, sd = 0.5),
                  nrow = genes_per_proc, ncol = n_conditions)
  expression[idx, ] <- matrix(proto[p, ],
                              nrow = genes_per_proc, ncol = n_conditions,
                              byrow = TRUE) + noise
}

# Nombres
gene_names <- sprintf("gene_%03d", seq_len(n_genes))
cond_names <- sprintf("cond_%02d", seq_len(n_conditions))
rownames(expression) <- gene_names
colnames(expression) <- cond_names

# -----------------------------------------------------------------------------
# 3. Matriz de similitud semántica GO simulada
# -----------------------------------------------------------------------------
# Estrategia: una matriz por bloques. Genes del mismo proceso comparten
# valores altos de similitud (~0.85 +/- 0.05) y entre procesos comparten
# valores bajos (~0.10 +/- 0.05). Se añade ruido y se asegura simetría
# con diagonal = 1.
go_sim <- matrix(0, nrow = n_genes, ncol = n_genes)
for (i in seq_len(n_genes)) {
  for (j in seq_len(n_genes)) {
    if (i == j) {
      go_sim[i, j] <- 1.0
    } else if (process_id[i] == process_id[j]) {
      go_sim[i, j] <- 0.85 + stats::rnorm(1L, sd = 0.05)
    } else {
      go_sim[i, j] <- 0.10 + stats::rnorm(1L, sd = 0.05)
    }
  }
}
# Forzar simetría y rango [0, 1]
go_sim <- (go_sim + t(go_sim)) / 2
go_sim[go_sim < 0] <- 0
go_sim[go_sim > 1] <- 1
diag(go_sim) <- 1.0   # diagonal exactamente 1 al final, después de todos los clamps
rownames(go_sim) <- gene_names
colnames(go_sim) <- gene_names

# -----------------------------------------------------------------------------
# 4. Ensamblar lista exportable
# -----------------------------------------------------------------------------
geneexpr <- list(
  expression = expression,
  go_sim     = go_sim,
  process    = factor(sprintf("p%d", process_id),
                      levels = sprintf("p%d", seq_len(n_processes)))
)

# -----------------------------------------------------------------------------
# 5. Persistir
# -----------------------------------------------------------------------------
usethis::use_data(geneexpr, overwrite = TRUE, compress = "xz")

cat("Dataset 'geneexpr' regenerado correctamente.\n")
cat("  Genes:        ", nrow(geneexpr$expression), "\n")
cat("  Condiciones:  ", ncol(geneexpr$expression), "\n")
cat("  Procesos:     ", nlevels(geneexpr$process), "\n")
cat("  Tamaño aprox: ", round(object.size(geneexpr) / 1024, 1), "KB\n")
