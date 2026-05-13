## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new release.

## Test environments

* local: Ubuntu 24.04, R 4.4.x
* win-builder: R-release, R-devel
* GitHub Actions: ubuntu-latest (release, devel), macos-latest, windows-latest

## Downstream dependencies

There are currently no downstream dependencies for this package.

## Notes for CRAN reviewers

* This release renames the main exported function from `moc.gabk` to
  `moc.gapbk` to match the package name. The legacy name is preserved
  as a deprecated alias for backward compatibility with existing user
  scripts.
* The previous version listed `doMPI` in `Imports`. That dependency
  has been removed for this submission because it was unused by the
  package code and currently causes failures in CRAN macOS check
  flavors due to its `Rmpi` system-level dependency.
