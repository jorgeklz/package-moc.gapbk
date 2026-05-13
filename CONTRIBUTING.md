# Contributing to moc.gapbk

Thanks for taking the time to contribute! This document explains how to
file issues and submit pull requests so that maintainers can review your
contribution efficiently.

## Filing issues

- **Bug reports**: please include a minimal reproducible example. The
  [reprex package](https://reprex.tidyverse.org) is the easiest way to
  produce one.
- **Feature requests**: explain the problem you are trying to solve, not
  just the proposed solution. If the request comes from a published
  method, please include the citation.

## Pull request process

1.  **Fork** the repository and create a new branch from `main` for your
    change:

    ``` bash
    git checkout -b feature/short-description
    ```

2.  **Install development dependencies**:

    ``` r

    install.packages(c("devtools", "roxygen2", "testthat", "knitr", "pkgdown"))
    ```

3.  **Make your changes**, following these conventions:

    - Keep the code style consistent with the existing files.
    - Add or update unit tests under `tests/testthat/`.
    - Update or add roxygen2 documentation as needed and run
      `devtools::document()` to regenerate `man/*.Rd` and `NAMESPACE`.
    - Update `NEWS.md` for user-facing changes, under a heading for the
      development version.

4.  **Run the checks locally** before pushing:

    ``` r

    devtools::test()
    devtools::check()
    devtools::build_readme()   # if you edited README.Rmd
    ```

5.  **Open a pull request** against the `main` branch. Fill in the PR
    template. Link the issue it closes if applicable.

6.  **CI**: GitHub Actions will run `R-CMD-check` on Linux, macOS and
    Windows, and the test-coverage job. Please make sure all checks
    pass.

## Code of Conduct

This project is released with a [Contributor Code of
Conduct](https://jorgeklz.github.io/package-moc.gapbk/CODE_OF_CONDUCT.md).
By participating in this project you agree to abide by its terms.

## License

By contributing, you agree that your contributions will be licensed
under the same GPL-2 license that covers the project.
