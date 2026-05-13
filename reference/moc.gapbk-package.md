# moc.gapbk: Multi-Objective Clustering Guided by a-Priori Biological Knowledge

The moc.gapbk package implements the MOC-GaPBK algorithm proposed by
Parraga-Alava and others (2018). It combines NSGA-II with Path-Relinking
and Pareto Local Search to discover clustering solutions that are good
with respect to two objective functions simultaneously, typically
defined from two distance matrices: one over the data itself and one
encoding a-priori biological knowledge.

## Details

The main user-facing function is
[`moc.gapbk`](https://jorgeklz.github.io/package-moc.gapbk/reference/moc.gapbk.md).
The legacy name
[`moc.gabk`](https://jorgeklz.github.io/package-moc.gapbk/reference/moc.gapbk.md)
is preserved as a deprecated alias for backward compatibility.

## References

J. Parraga-Alava, M. Dorn, M. Inostroza-Ponta (2018). *A multi-objective
gene clustering algorithm guided by apriori biological knowledge with
intensification and diversification strategies*. BioData Mining. 11(1)
1-16.
[doi:10.1186/s13040-018-0178-4](https://doi.org/10.1186/s13040-018-0178-4)
.

## See also

Useful links:

- <https://github.com/jorgeklz/package-moc.gapbk>

- <https://jorgeklz.github.io/package-moc.gapbk/>

- Report bugs at <https://github.com/jorgeklz/package-moc.gapbk/issues>

## Author

**Maintainer**: Jorge Parraga-Alava <jorge.parraga@utm.edu.ec>
([ORCID](https://orcid.org/0000-0001-8558-9122)) \[copyright holder\]

Authors:

- Jorge Parraga-Alava <jorge.parraga@utm.edu.ec>
  ([ORCID](https://orcid.org/0000-0001-8558-9122)) \[copyright holder\]

- Marcio Dorn

- Mario Inostroza-Ponta
