## Submission

This is an update of anovakit from 0.1.0 to 0.1.1. It is a bug-fix release: some
analyses with empty cells, groups without events, confounded factors or very
large response values gave wrong p-values or intervals (see NEWS.md), which is
why it follows the first release (2026-12-09) closely. No argument or result
column has been renamed or removed.

## Test environments

* GitHub Actions: macOS (release), Windows (release), Ubuntu (devel, release,
  oldrel-1)
* local: Ubuntu 24.04, x86_64-pc-linux-gnu, R 4.3.3; also with
  `_R_CHECK_DEPENDS_ONLY_=true`, so that no suggested package is available

## R CMD check results

0 errors | 0 warnings | 0 notes

The CRAN checks of 0.1.0 are OK on every platform.

## Reverse dependencies

There are none.

## Notes for the reviewer

`anova_rm()` needs the suggested package 'afex', so its example is guarded
with `requireNamespace()`. No example uses `\dontrun{}` or `\donttest{}`.

Every use of a suggested package in R/ is behind `requireNamespace()`, and the
tests that need 'afex', 'bit64', 'data.table', 'effectsize' or 'sandwich' skip
when it is absent. The suite passes with no suggested package installed.

On CRAN the tests run the core suite, which covers every function. A further
set of detailed regression tests is skipped there with `skip_on_cran()` to
keep the check time short; it runs on every push in continuous integration.

Three of the methods cited in the Description are implemented directly rather
than delegated, so their DOIs point at the papers the code follows: Dunn's test
with the standard tie correction, Mardia's multivariate skewness and kurtosis,
and Box's M. Welch's test comes from `stats::oneway.test()`, and the
Greenhouse-Geisser and Huynh-Feldt corrections from 'afex' and 'car', except
when the error matrix is singular and 'car' cannot give the epsilons: the
package then computes both itself, following Greenhouse and Geisser (1959) and
Huynh and Feldt (1976) with Lecoutre's (1991) correction.
