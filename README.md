
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# moc.gapbk <a href="https://github.com/jorgeklz/package-moc.gapbk"><img src="man/figures/logo.png" align="right" height="120" alt="moc.gapbk website" /></a>

<!-- badges: start -->

[![CRAN
status](https://www.r-pkg.org/badges/version/moc.gapbk)](https://CRAN.R-project.org/package=moc.gapbk)
[![R-CMD-check](https://github.com/jorgeklz/package-moc.gapbk/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/jorgeklz/package-moc.gapbk/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/jorgeklz/package-moc.gapbk/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/jorgeklz/package-moc.gapbk/actions/workflows/pkgdown.yaml)
[![Codecov test
coverage](https://codecov.io/gh/jorgeklz/package-moc.gapbk/graph/badge.svg)](https://app.codecov.io/gh/jorgeklz/package-moc.gapbk)
[![Lifecycle:
stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![License: GPL
v2](https://img.shields.io/badge/License-GPL_v2-blue.svg)](https://www.gnu.org/licenses/old-licenses/gpl-2.0.en.html)
<!-- badges: end -->

**Multi-Objective Clustering Guided by a-Priori Biological Knowledge.**

`moc.gapbk` implements the MOC-GaPBK algorithm proposed by Parraga-Alava
and others (2018). The algorithm couples **NSGA-II** with
**Path-Relinking (PR)** and **Pareto Local Search (PLS)** to produce a
set of non-dominated clustering solutions over two distance matrices:
one usually derived from the data and a second one that encodes a-priori
biological (or domain) knowledge.

Version **0.3.0** rewrites the PR and PLS routines with batched
vectorised operations. See `NEWS.md` for a full description of the
performance improvements.

## Installation

You can install the released version of `moc.gapbk` from
[CRAN](https://CRAN.R-project.org/package=moc.gapbk) with:

``` r
install.packages("moc.gapbk")
```

Or the development version from [GitHub](https://github.com/) with:

``` r
# install.packages("pak")
pak::pak("jorgeklz/package-moc.gapbk")
```

## Quick start with the bundled dataset

The package includes a small synthetic gene expression dataset
(`geneexpr`) with 100 genes, 20 conditions, and a Gene Ontology
similarity matrix. The five biological processes are known, so the
dataset is well suited to illustrate the algorithm and validate its
output.

``` r
library(moc.gapbk)

data(geneexpr)
str(geneexpr, max.level = 1)
#> List of 3
#>  $ expression: num [1:100, 1:20] 0.2603 -0.5398 0.0696 -0.0424 -0.3333 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ go_sim    : num [1:100, 1:100] 1 0.895 0.792 0.851 0.786 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ process   : Factor w/ 5 levels "p1","p2","p3",..: 1 1 1 1 1 1 1 1 1 1 ...
```

Build the two distance matrices required by `moc.gapbk`:

``` r
d_expr <- as.matrix(stats::dist(geneexpr$expression, method = "euclidean"))
d_go   <- 1 - geneexpr$go_sim
```

Run the algorithm with intensification and diversification enabled:

``` r
set.seed(2026)
res <- moc.gapbk(
  dmatrix1     = d_expr,
  dmatrix2     = d_go,
  num_k        = 5,
  generation   = 20,
  pop_size     = 10,
  local_search = TRUE,
  cores        = 2
)
```

The result has three components:

``` r
names(res)
#> [1] "population"       "matrix.solutions" "clustering"
```

The first solution on the Pareto front, as a named integer vector:

``` r
head(res$clustering[[1]])
#> gene_001 gene_002 gene_003 gene_004 gene_005 gene_006 
#>        5        5        5        5        5        5
table(res$clustering[[1]])
#> 
#>  1  2  3  4  5 
#> 20 20 20 20 20
```

## Visualising the Pareto front

When `ggplot2` is available the Pareto front can be drawn with a
publication-quality 2D plot:

``` r
library(ggplot2)

df <- data.frame(
  obj1   = res$population$obj1,
  obj2   = res$population$obj2,
  pareto = res$population$paretoranking == 1
)
front <- df[df$pareto, ]
front <- front[order(front$obj1), ]

ggplot(df, aes(x = obj1, y = obj2)) +
  geom_point(data = df[!df$pareto, ],
             color = "grey75", size = 2.4, alpha = 0.6) +
  geom_step(data = front, direction = "vh",
            color = "#C73E1D", linewidth = 0.8, alpha = 0.65) +
  geom_point(data = front, color = "#C73E1D", size = 3.6, alpha = 0.95) +
  geom_point(data = front, shape = 21, fill = NA, color = "white",
             size = 4.3, stroke = 0.7) +
  labs(
    title    = "Pareto front on the geneexpr dataset",
    subtitle = paste0(sum(df$pareto), " non-dominated solutions out of ",
                     nrow(df), " evaluated"),
    x = expression(paste("Objective 1: Xie-Beni on ", bold(D)[expr])),
    y = expression(paste("Objective 2: Xie-Beni on ", bold(D)[GO]))
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title       = element_text(face = "bold"),
        panel.grid.minor = element_blank(),
        plot.background  = element_rect(fill = "white", color = NA))
```

<img src="man/figures/README-pareto-plot-1.png" alt="" width="100%" />

## Algorithm overview

| Stage | Component           | Role                                     |
|-------|---------------------|------------------------------------------|
| 1     | NSGA-II             | Multi-objective evolutionary engine      |
| 2     | Path-Relinking      | Intensification between Pareto solutions |
| 3     | Pareto Local Search | Diversification across the front         |

Two versions of the **Xie-Beni** validity index are used as objective
functions, one per distance matrix. Typically `dmatrix1` is derived from
the data itself and `dmatrix2` encodes prior knowledge (for example, GO
semantic similarity in gene-clustering applications).

## Performance and validation

Version 0.3.0 improves the wall-clock cost of the local search routines
substantially. A representative benchmark on Apple Silicon
(`generation = 10`, `pop_size = 10`, `k = 4`) gives:

|    n | Without local search | With PR + PLS | Overhead |
|-----:|---------------------:|--------------:|---------:|
|   50 |              0.025 s |        3.78 s |    ~151x |
|  100 |              0.026 s |        3.83 s |    ~147x |
|  500 |              0.036 s |        4.84 s |    ~134x |
| 1000 |              0.074 s |        7.12 s |     ~96x |
| 2000 |              0.141 s |       13.61 s |     ~96x |

The overhead ratio decreases as `n` grows because PR + PLS depends
mostly on the size of the Pareto front, not on `n` directly.

See `vignette("moc-gapbk-intro")` for a longer walkthrough including
ground-truth recovery (Adjusted Rand Index against the true biological
processes).

## Citation

If you use this package, please cite:

> Parraga-Alava, J., Dorn, M., Inostroza-Ponta, M. (2018). *A
> multi-objective gene clustering algorithm guided by apriori biological
> knowledge with intensification and diversification strategies*.
> BioData Mining 11(1), 1-16.
> <https://doi.org/10.1186/s13040-018-0178-4>

You can also run `citation("moc.gapbk")` inside R.

## Code of conduct

Please note that the `moc.gapbk` project is released with a [Contributor
Code of
Conduct](https://github.com/jorgeklz/package-moc.gapbk/blob/main/CODE_OF_CONDUCT.md).
By contributing to this project, you agree to abide by its terms.

## License

GPL-2.
