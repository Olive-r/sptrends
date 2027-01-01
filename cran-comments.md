## Test environments

* Local, 1.8.0: `R CMD check --as-cran --no-tests`, R 4.6.2 on Windows 11:
  0 errors, 0 warnings, 1 NOTE (one example took 5.07 s while the tests
  were running; 3.9 s on its own). Tests, run separately on the installed
  package: 3942 passed, 0 failed, 25 skipped (parallel-execution tests, run
  separately: 0 failed). Run before a final wording change in the help of
  `changepoint_test()` and the addition of one test, which passes.
  win-builder, 2027-01-01: R-release 4.6.2 and R-devel OK; R-oldrelease
  4.5.3, 1 NOTE (ORCID URL, error 403). Not submitted to CRAN.
* Local, 1.7.2: `R CMD check --as-cran`, R 4.6.2 on Windows 11:
  0 errors, 0 warnings, 1 NOTE (one example took 5.98 s while other jobs
  were running; 3.6 s on its own, and the examples check repeated without
  that load was OK). Tests: 3830 passed, 0 failed, 22 skipped
  (parallel-execution tests, run separately: 0 failed). Not submitted to
  CRAN.
* win-builder, 1.7.2: R-release (4.6.2), 0 errors, 0 warnings, 0 notes;
  R-devel (2026-12-27 r91164), 0 errors, 0 warnings, 1 NOTE (time-out
  from gnu.org; the URL is correct); R-oldrelease (4.5.3), 0 errors,
  0 warnings, 1 NOTE (HTTP 403 from orcid.org to automated requests;
  both URLs are correct).
* Local, 1.7.1: `R CMD check --as-cran`, R 4.6.2 on Windows 11:
  0 errors, 0 warnings, 0 notes. Tests: 3718 passed, 0 failed,
  20 skipped (parallel-execution tests). Not submitted to CRAN.
* win-builder, 1.7.1: R-devel (2026-12-27 r91164) and R-release (4.6.2),
  0 errors, 0 warnings, 0 notes; R-oldrelease (4.5.3), 0 errors,
  0 warnings, 1 NOTE (HTTP 403 from orcid.org to automated requests;
  both URLs are correct).
* Local, 1.7.0: `R CMD check --as-cran`, R 4.6.2 on Windows 11:
  0 errors, 0 warnings, 0 notes, in under 9 minutes. Tests: 3640 passed,
  0 failed, 20 skipped (parallel-execution tests). Run before a final
  wording change in one vignette and the addition of one script in
  `inst/validation/`. Not submitted to CRAN.
* win-builder, 1.7.0, final build: R-devel (2026-12-27 r91164) and
  R-release (4.6.2), 0 errors, 0 warnings, 0 notes; R-oldrelease (4.5.3),
  0 errors, 0 warnings, 1 NOTE (HTTP 403 from orcid.org to automated
  requests; both URLs are correct).
* Local, 1.6.6: `R CMD check --as-cran`, R 4.6.2 on Windows 11:
  0 errors, 0 warnings, 0 notes. Tests: 2697 passed, 0 failed,
  19 skipped (parallel-execution tests). Not submitted to CRAN.
* win-builder, 1.6.6: R-devel (2026-12-27 r91164) and R-release (4.6.2),
  0 errors, 0 warnings, 0 notes; R-oldrelease (4.5.3), 0 errors,
  0 warnings, 1 NOTE (HTTP 403 from orcid.org to automated requests;
  both URLs are correct).
* Local, 1.6.5: `R CMD check --as-cran`, R 4.6.2 on Windows 11:
  0 errors, 0 warnings, 0 notes. Tests: 2654 passed, 0 failed,
  19 skipped (parallel-execution tests). win-builder not run.
  Not submitted to CRAN.
* Local, 1.6.4: `R CMD check --as-cran`, R 4.6.2 on Windows 11:
  0 errors, 0 warnings, 0 notes. PDF manual checked separately: OK.
  Tests: 2502 passed, 0 failed, 19 skipped (parallel-execution tests,
  run separately with `SPTRENDS_TEST_PARALLEL=true`: 0 failed).
  Not submitted to CRAN.
* win-builder, 1.6.4: R-devel (2026-12-27 r91164) and R-release (4.6.2),
  0 errors, 0 warnings, 0 notes; R-oldrelease (4.5.3), 0 errors,
  0 warnings, 1 NOTE (HTTP 403 from orcid.org to automated requests;
  both URLs are correct).
* Local: `devtools::check(args = "--as-cran")` run directly against
  1.6.2: 0 errors, 0 warnings, 0 notes. Duration under 10 minutes
  (cloud-sync client paused; longer runs observed with it active
  are a local environment artefact, not a package issue).
  `covr::package_coverage()`: 100.00% overall and 100.00% for every
  R source file, confirmed with `SPTRENDS_TEST_PARALLEL=true` set
  (see "Parallel-execution tests" below for why this is needed).
* win-builder (R-devel, R-release, R-oldrelease), run against 1.6.1:
  0 errors, 0 warnings, 1 NOTE on all three platforms (misspelled
  words in DESCRIPTION -- expected domain terminology, see below).
  No check-relevant change (test/example structure, dependencies)
  was made in 1.6.2, which only reverts four exports to internal.

## Parallel-execution tests

19 tests that spawn a real multi-worker cluster (`n_cores > 1`), to
verify the parallel code path agrees with the sequential one, are
skipped by default (`testthat::skip_if_not()`), since cluster
start-up overhead alone accounted for over half the test suite's
total time and previously pushed the overall check time above 10
minutes (an earlier submission was auto-rejected for exactly this).
Set the environment variable `SPTRENDS_TEST_PARALLEL=true` to run
them; `covr::package_coverage()` with this set confirms 100.00%
coverage is genuinely unaffected -- the skip hides no real gap, only
tests intentionally not run on every check.

## R CMD check results

Most recent local check, against 1.6.2: 0 errors, 0 warnings, 0 notes.

win-builder (R-devel, R-release, R-oldrelease), against 1.6.1:
0 errors, 0 warnings. NOTEs seen:

* "New submission" -- expected, this is a first submission to CRAN.
* Possibly misspelled words in DESCRIPTION (`gridded`, `prewhitening`,
  `spatiotemporal`, proper nouns with diacritics, and their
  capitalised forms) -- all correct domain terminology or author
  names, not misspellings.

## Additional quality checks

* `spelling::spell_check_package()`: only legitimate technical terms
  and proper nouns found in the last local run; all added to
  `inst/WORDLIST`.

## External validation

* `trend_test(method = "CMK")` was cross-checked against an installed
  copy of `ConMK` (Antiphon, GitHub, not on CRAN -- the closest
  available external reference implementation of the contextual
  Mann-Kendall test). The base statistic `S`/`Sm` matched to
  floating-point precision (correlation 1, zero maximum absolute
  difference). `p` correlated at 0.998 in the general case, with the
  only source of disagreement traced to a specific, documented
  difference in how each implementation applies a continuity
  correction (see `?trend_test`'s "External validation" section for
  the full account, including a fresh reproduction confirming the
  optional `continuity = TRUE` argument matches `ConMK`'s own p-values
  exactly, to seven decimal places, at the specific edge case where
  the two implementations would otherwise be expected to diverge).
* `trend_test(method = "MK")` and `slope_estimator(method = "TS")`
  were separately cross-checked against `Kendall::MannKendall()`,
  `trend::mk.test()`/`sens.slope()`, `modifiedmk::mmkh()`,
  `robslopes::TheilSen()`, and `zyp::zyp.sen()` across five test
  series (clear trend, no trend, tied values, short, long). 24/27
  comparisons matched to numerical precision; the 3 remaining
  differences were traced to (a) `robslopes`'s own approximate
  algorithm for large samples (this package's result matched the
  other two independent references exactly instead), and (b) a
  test-script omission (`ties = TRUE` not set to match the reference
  packages' own always-on tie correction) rather than any package
  issue -- confirmed by hand-deriving the exact reference p-value
  from this package's own documented formula.

## Downstream dependencies

There are currently no downstream dependencies for this package, as
this is a new submission.
