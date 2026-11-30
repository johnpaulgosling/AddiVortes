## Submission of AddiVortes 1.0.4

This is a patch release. User-facing prior and MCMC argument names are now
consistent camelCase and more descriptive (`sigmaDf`, `sigmaQuantile`,
`meanScale`, `centreProposalSd`, `expectedDims`, `centreRate`,
`initialSigma`). Help pages still document the Stone and Gosling (2025)
symbols. Fit objects use `metricRed` / `memberRed`. Euclidean centre-move
proposals now honour `centreProposalSd` (the previous `sd` argument was
ignored after set-up).

## Test environments

* GitHub Actions: macOS-latest (R-release), Windows-latest (R-release),
  Ubuntu-latest (R-devel, R-release, R-oldrel)
* local Ubuntu, R 4.3.3

## R CMD check results

0 errors | 0 warnings | 0 notes on CRAN-like builders.

On some Ubuntu and macOS installations, `R CMD check --as-cran` reports:

* checking compilation flags used ... NOTE
  Compilation used the following non-portable flag(s):
    ‘-Werror=format-security’ ‘-Wformat’ ‘-Wp,-D_FORTIFY_SOURCE=3’
    ‘-Wp,-D_GLIBCXX_ASSERTIONS’ ‘-march=x86-64-v3’ ‘-mpclmul’

Those flags come from the system R `Makeconf` (for example
`/usr/lib/R/etc/Makeconf` on Ubuntu, or the macOS R binary used on GitHub
Actions). This package has no `src/Makevars` and sets no compiler flags of
its own. The NOTE does not appear on CRAN's builders. GitHub Actions sets
`_R_CHECK_COMPILATION_FLAGS_KNOWN_` so the same NOTE is not treated as a
check issue on this repository's runners.
