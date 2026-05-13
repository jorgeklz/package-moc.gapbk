## R CMD check results

0 errors | 0 warnings | 1 note

## Test environments

* local: Ubuntu 24.04, R 4.3.3
* win-builder (R-devel 2026-05-12 r90049 ucrt): 1 NOTE
* Debian (r-devel-linux-x86_64-debian-gcc): 1 NOTE
* GitHub Actions: ubuntu-latest (release, devel), macos-latest, windows-latest

## CRAN pre-test NOTE (both Windows and Debian)

```
checking CRAN incoming feasibility ... NOTE
New maintainer:
  Jorge Parraga-Alava <jorge.parraga@utm.edu.ec>
Old maintainer(s):
  Jorge Parraga-Alava <jorge.parraga@usach.cl>
```

This is an institutional email change (from Universidad de Santiago de Chile
to Universidad Técnica de Manabí). Confirmation has been sent from the old
address as requested by the CRAN auto-check service. Both addresses belong
to the same author (ORCID: 0000-0001-8558-9122).

## Downstream dependencies

There are currently no downstream dependencies for this package.

## Notes for CRAN reviewers

* The previous submission listed the package URL pointing to a pkgdown site
  that was not yet deployed. URLs now point to the GitHub repository directly,
  which is live. The pkgdown site will be deployed to GitHub Pages via the
  included workflow immediately after acceptance.
* `inst/WORDLIST` has been added to acknowledge spell-check exceptions:
  `Xie-Beni` (validity index name, from Xie & Beni 1991),
  `Relinking` (algorithmic term: Path-Relinking), and `Beni` (co-author surname).
* The legacy alias `moc.gabk` is preserved as a deprecated alias for backward
  compatibility with existing user scripts.
* The `doMPI`/`Rmpi` dependency (which caused macOS CHECK errors in the prior
  release) has been removed as it was unused.
