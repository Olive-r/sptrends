# Temporal association tests for two variables

Tests whether two variables vary together through time, either between
two rasters (cell by cell), between a raster and a single series such as
a climate index, or between two single series. `association_test()` is
the two-variable counterpart of
[`trend_test()`](https://olive-r.github.io/sptrends/reference/trend_test.md):
it returns one coefficient and one raw p-value per cell, and is followed
by multiple-testing correction
([`fdr_correction()`](https://olive-r.github.io/sptrends/reference/fdr_correction.md)).

## Usage

``` r
association_test(
  x,
  y,
  method,
  t = NULL,
  lag = 0L,
  detrend = FALSE,
  alternative = c("two.sided", "less", "greater"),
  min_obs = NULL,
  alpha = 0.05,
  n_cores = 1,
  report = TRUE,
  verbose = TRUE
)
```

## Arguments

- x, y:

  The two variables: each a
  [`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  with one layer per time step, in increasing chronological order, or a
  numeric vector with one value per time step. Both must have the same
  number of time steps, and two rasters must share the same grid.

  |        |        |                                                |
  |--------|--------|------------------------------------------------|
  | `x`    | `y`    | Result                                         |
  | vector | vector | one association                                |
  | raster | vector | one association per cell, with the same series |
  | vector | raster | the same, with the roles exchanged             |
  | raster | raster | one association per pair of matching cells     |

- method:

  Character. `"pearson"`, `"spearman"` or `"kendall"`. There is no
  default: the choice must be explicit. See "Methods and method
  selection" below.

- t:

  Time of each step: a numeric vector (e.g. years), or a `Date` or
  `POSIXct` vector, common to `x` and `y`. If `NULL` (default), the
  dates stored in the rasters
  ([`terra::time()`](https://rspatial.github.io/terra/reference/time.html))
  are used, and must match when both have them. Without any dates,
  values are paired by position, and a message states that neither
  frequency nor calendar can be checked. If the rasters have dates, `t`
  must match them: by day between `Date` and `POSIXct`, by year when `t`
  are years. Any other numbers are accepted, but the calendar is then
  not verified. `t` also defines the time axis used by `detrend`. Values
  must be unique and strictly increasing.

- lag:

  Integer number of time steps, default `0L`. `lag > 0` pairs `x[t]`
  with `y[t + lag]`, so `x` comes first; `lag < 0` means that `y` comes
  first. The ends are trimmed, never wrapped around. It counts steps,
  not years or days: with irregular dates its duration varies.

- detrend:

  Logical. `FALSE` (default) uses the series as supplied. `TRUE` removes
  the linear trend of both series; only available with
  `method = "pearson"`, and it requires evenly spaced time steps when
  `lag` is not zero. Annual and monthly dates count as evenly spaced.

- alternative:

  `"two.sided"` (default), `"greater"` (positive association) or
  `"less"` (negative association).

- min_obs:

  Integer. Minimum number of valid pairs needed to test a cell; cells
  below it are `NA`. If `NULL` (default): 5 for Pearson (6 with
  `detrend = TRUE`) and 10 for Spearman and Kendall.

- alpha:

  Numeric. One significance threshold, default `0.05`, used by the
  printed result, the summary and the maps. It does not change the
  p-values. It applies to **uncorrected** p-values: use
  [`fdr_correction()`](https://olive-r.github.io/sptrends/reference/fdr_correction.md)
  before reporting which cells are significant.

- n_cores:

  Integer. Number of cores. `1` (default) is sequential. Only worthwhile
  for very large rasters or long series.

- report:

  Logical. If `TRUE` (default), print the summary and, with raster
  input, draw the histograms and maps. Set to `FALSE` for programmatic
  use.

- verbose:

  Logical. Print progress messages, notes and elapsed time.

## Value

Returns a list of class `c("association_test", "sptrends")`, with:

- stats:

  A 5-layer `SpatRaster`, or a one-row data frame for two vectors:
  `estimate` (the coefficient); `statistic` (Student t, or the normal
  statistic for Kendall); `z` (the signed standard normal value
  equivalent to the test, comparable between methods and between cells
  with different numbers of pairs); `p` (local p-value, **uncorrected**:
  see
  [`fdr_correction()`](https://olive-r.github.io/sptrends/reference/fdr_correction.md));
  `n` (valid pairs).

- method, lag, detrend, alternative, min_obs, alpha:

  The settings used.

- leads:

  Which variable comes first, according to `lag`.

- interval:

  First and last time used for `x` and for `y`, after applying `lag`.

- time:

  The time axis, where it came from, and whether the calendar of both
  variables was verified. It is `FALSE` if `t` cannot be compared with
  the dates of a raster.

- input:

  Type of `x` and `y`: `"raster"` or `"vector"`.

- diagnostics:

  `shared_trend` and `autocorrelation`: 1 where both series meet the
  condition, 0 otherwise. `shared_trend` is `NA` when `detrend = TRUE`.

- diagnostics_share:

  Proportion of tested cells meeting each condition.

Use
[`print()`](https://rdrr.io/r/base/print.html)/[`summary()`](https://rdrr.io/r/base/summary.html)/[`plot()`](https://rdrr.io/r/graphics/plot.default.html)
– see
[`print.sptrends()`](https://olive-r.github.io/sptrends/reference/print.sptrends.md),
[`summary.sptrends()`](https://olive-r.github.io/sptrends/reference/summary.sptrends.md),
and
[`plot.sptrends()`](https://olive-r.github.io/sptrends/reference/plot.sptrends.md).

## Details

Three coefficients are available through one interface: Pearson
(`"pearson"`), Spearman (`"spearman"`) and Kendall's tau-b
(`"kendall"`). See `method` and "Methods and method selection" below.

**Function type:** **Core function** – an inferential step equivalent to
[`trend_test()`](https://olive-r.github.io/sptrends/reference/trend_test.md)
for two variables; it is not part of TST or RTA. Typically followed by
[`fdr_correction()`](https://olive-r.github.io/sptrends/reference/fdr_correction.md),
once this function's own p-values exist for every spatial cell.

## Typical use

    two raster time series, or one raster and one index
        |
    association_test()
        |
    coefficient + raw p-value raster (`result$stats$p`)
        |
    fdr_correction()

Use
[`compute_anomalies()`](https://olive-r.github.io/sptrends/reference/compute_anomalies.md)
first when the series have a seasonal cycle: two monthly series may be
associated only because they share seasons, and `detrend` does not
remove that cycle.

## Methodological details

**What is tested**

The null hypothesis is no association between the paired values of `x`
and `y` in each cell. The result describes association through time
within a cell; it does not describe spatial association between two
maps, and it does not establish causation.

**Order of operations**

1.  Apply `lag`, trimming the ends of both series.

2.  Select the valid pairs: time steps with finite values in both.

3.  If `detrend = TRUE`, remove the linear trend of both series, fitted
    on those same pairs.

4.  Compute the coefficient and its test.

No other transformation is applied. Trend removal, prewhitening and
anomalies change the association being measured, so they are never
applied silently.

**Methods and method selection**

|  |  |  |
|----|----|----|
| `method` | Association | Test |
| `"pearson"` | Linear | Student t, `n - 2` degrees of freedom |
| `"spearman"` | Monotonic, on ranks | Student t approximation, `n - 2` |
| `"kendall"` | Monotonic, on pairs (tau-b) | Normal, corrected for ties |

The two rank methods are less sensitive to outliers. Their p-values are
approximations, without continuity correction, which is why their
default `min_obs` is larger. They reproduce
`stats::cor.test(exact = FALSE)`, not its exact small-sample option.

**Shared trends**

Two unrelated series that both increase over time are correlated. This
problem has been known since Yule (1926). `detrend = TRUE` correlates
what remains after removing a straight line from each series, and
answers a different question: whether the departures from the trend vary
together. It is equivalent to including time in the regression (Frisch
and Waugh, 1933), so the test uses `n - 3` degrees of freedom, as for a
partial correlation (Kim, 2015). Applying
[`stats::cor.test()`](https://rdrr.io/r/stats/cor.test.html) to the
residuals would wrongly use `n - 2`.

`detrend = TRUE` is restricted to Pearson because that result does not
extend to ranks; the other methods stop with an error.

**Temporal autocorrelation**

When both series are autocorrelated, `n` overstates the information they
contain and p-values are too small (Bartlett, 1935; Pyper and Peterman,
1998). What matters is the product of both autocorrelations: two
negative ones have the same effect as two positive ones, while opposite
signs make the test conservative. This function reports the problem but
does not correct it.
[`prewhiten()`](https://olive-r.github.io/sptrends/reference/prewhiten.md)
is not a remedy for a shared trend: it preserves the trend by design.

Percentage of false positives at 0.05 between unrelated series (20,000
pairs, 42 time steps; the correct value is 5), according to the
autocorrelation and trend present in both:

|       |       |         |                   |          |         |
|-------|-------|---------|-------------------|----------|---------|
| AR(1) | Trend | Pearson | Detrended Pearson | Spearman | Kendall |
| 0     | No    | 4.9     | 4.8               | 5.0      | 5.1     |
| 0.4   | No    | 8.6     | 8.6               | 8.4      | 8.4     |
| 0.7   | No    | 23.0    | 21.5              | 21.8     | 21.2    |
| 0     | Yes   | 42.6    | 4.9               | 41.5     | 41.3    |
| 0.4   | Yes   | 45.5    | 9.2               | 44.3     | 43.6    |
| 0.7   | Yes   | 50.7    | 21.3              | 48.6     | 47.8    |
| -0.7  | No    | 23.6    | 23.3              | 22.8     | 22.6    |

The script is `inst/validation/association_false_positives.R`.

**Diagnostics**

Two conditions are checked in every tested cell: whether both series
have a linear trend (p \<= 0.05), and whether both keep lag-1
autocorrelation of the same sign after removing it (5% limit on each
side). A note appears when a condition affects more than 10% of the
cells, since some cells meet it by chance. These are screening checks,
not tests to report.

**p-values are not corrected for multiple testing**

The returned p-values are local and **uncorrected for multiple
testing**. With raster input, one test is performed per valid cell, so
some cells will fall below `alpha` by chance alone. Do not treat them as
a final significance map: pass `result$stats$p` to
[`fdr_correction()`](https://olive-r.github.io/sptrends/reference/fdr_correction.md)
(see Gutiérrez-Hernández and García, 2025). FDR correction does not
repair p-values distorted by shared trends or temporal autocorrelation.

Trying several lags or methods and keeping the best one is also multiple
testing, and correcting across cells does not account for it. Two single
series give one test, with nothing to correct.

**Limitations**

Only linear or monotonic association at one fixed lag is considered. The
whole cell-by-time matrix is held in memory.

**Quality assurance**

Tests compare the three methods with
[`stats::cor.test()`](https://rdrr.io/r/stats/cor.test.html) (ties,
missing values, lags and one-sided alternatives), tau-b with the
`Kendall` package, and `detrend = TRUE` with the regression
`lm(y ~ x + t)`. They also verify the rate of false positives, constant
series, dates and input combinations.

## References

`method = "pearson"`, coefficient and its test:

- Pearson, K. (1895) Note on regression and inheritance in the case of
  two parents. Proceedings of the Royal Society of London, 58, 240-242.
  [doi:10.1098/rspl.1895.0041](https://doi.org/10.1098/rspl.1895.0041)

- Student (1908) Probable error of a correlation coefficient.
  Biometrika, 6(2-3), 302-310.
  [doi:10.1093/biomet/6.2-3.302](https://doi.org/10.1093/biomet/6.2-3.302)

`method = "spearman"`:

- Spearman, C. (1904) The Proof and Measurement of Association between
  Two Things. The American Journal of Psychology, 15(1), 72-101.
  [doi:10.2307/1412159](https://doi.org/10.2307/1412159)

`method = "kendall"`, coefficient and treatment of ties:

- Kendall, M.G. (1938) A new measure of rank correlation. Biometrika,
  30(1-2), 81-93.
  [doi:10.1093/biomet/30.1-2.81](https://doi.org/10.1093/biomet/30.1-2.81)

- Kendall, M.G. (1945) The treatment of ties in ranking problems.
  Biometrika, 33(3), 239-251.
  [doi:10.1093/biomet/33.3.239](https://doi.org/10.1093/biomet/33.3.239)

Shared trends, and removing them:

- Yule, G.U. (1926) Why do we Sometimes get Nonsense-Correlations
  between Time-Series? – A Study in Sampling and the Nature of
  Time-Series. Journal of the Royal Statistical Society, 89(1), 1-63.
  [doi:10.2307/2341482](https://doi.org/10.2307/2341482)

- Frisch, R. and Waugh, F.V. (1933) Partial Time Regressions as Compared
  with Individual Trends. Econometrica, 1(4), 387-401.
  [doi:10.2307/1907330](https://doi.org/10.2307/1907330)

- Kim, S. (2015) ppcor: An R Package for a Fast Calculation to
  Semi-partial Correlation Coefficients. Communications for Statistical
  Applications and Methods, 22(6), 665-674.
  [doi:10.5351/CSAM.2015.22.6.665](https://doi.org/10.5351/CSAM.2015.22.6.665)

Temporal autocorrelation in correlation analysis:

- Bartlett, M.S. (1935) Some Aspects of the Time-Correlation Problem in
  Regard to Tests of Significance. Journal of the Royal Statistical
  Society, 98(3), 536-543.
  [doi:10.2307/2342284](https://doi.org/10.2307/2342284)

- Pyper, B.J. and Peterman, R.M. (1998) Comparison of methods to account
  for autocorrelation in correlation analyses of fish data. Canadian
  Journal of Fisheries and Aquatic Sciences, 55(9), 2127-2140.
  [doi:10.1139/f98-104](https://doi.org/10.1139/f98-104)

On why uncorrected p-values are not a final significance result:

- Gutiérrez-Hernández, O. and García, L.V. (2025) The ghost of selective
  inference in spatiotemporal trend analysis. Science of The Total
  Environment, 958, 177832.
  [doi:10.1016/j.scitotenv.2024.177832](https://doi.org/10.1016/j.scitotenv.2024.177832)

## See also

[`fdr_correction()`](https://olive-r.github.io/sptrends/reference/fdr_correction.md)
for multiplicity across valid cells, the next step with raster input;
[`trend_test()`](https://olive-r.github.io/sptrends/reference/trend_test.md)
for the trend of one variable;
[`compute_anomalies()`](https://olive-r.github.io/sptrends/reference/compute_anomalies.md)
to remove a seasonal cycle first.

## Examples

``` r
# Two small rasters with a known answer (values are simulated). Both
# increase over time. In the upper half x and y are also related year by
# year; in the lower half they only share the trend.
set.seed(1)
trend <- matrix(0.1 * (1:30), 100, 30, byrow = TRUE)
a <- matrix(rnorm(3000), 100)
b <- matrix(rnorm(3000), 100)
b[1:50, ] <- a[1:50, ] + 0.5 * b[1:50, ]
x <- y <- terra::rast(nrows = 10, ncols = 10, nlyrs = 30)
terra::values(x) <- a + trend
terra::values(y) <- b + trend

# With the trend, unrelated cells also appear as significant.
raw <- association_test(x, y, method = "pearson", t = 1991:2020,
                        report = FALSE, verbose = FALSE)
raw
#> <Pearson association result>
#> Lag: 0 | leads: none (same time step) | detrend: FALSE | alternative: two.sided
#> Interval: x 1991 to 2020 | y 1991 to 2020
#> Cells tested: 100 | significant at alpha=0.05 (uncorrected): 81 (81.0%)
#> Note: both variables have a linear trend in 99% of cells; the association may only reflect it. See 'detrend'.
#> p-values are uncorrected for multiple testing: see fdr_correction().

# Without it, only the related half should remain.
clean <- association_test(x, y, method = "pearson", t = 1991:2020,
                          detrend = TRUE, report = FALSE,
                          verbose = FALSE)
clean
#> <Pearson association result>
#> Lag: 0 | leads: none (same time step) | detrend: TRUE | alternative: two.sided
#> Interval: x 1991 to 2020 | y 1991 to 2020
#> Cells tested: 100 | significant at alpha=0.05 (uncorrected): 54 (54.0%)
#> p-values are uncorrected for multiple testing: see fdr_correction().
plot(clean, panels = "significance")


# \donttest{
# Real data: is El Nino (MEI.v2 index) associated with the NDVI of the
# following year? x is the index and lag = 1 pairs it with the next year.
ndvi <- read_ordered_stack(example_data("vhp_ndvi"), report = FALSE)
#> Temporal order auto-detected with pattern '(19[0-9]{2}|20[0-9]{2})'.
#> Automatic mode: order detected from file names. For higher reliability -- especially if the series is not annual -- supplying 'files' explicitly (with 'time' or 'cycle_type') is recommended. See ?read_ordered_stack.
#> Temporal order verification (mandatory, cannot be skipped):
#>  stack_position detected_number                         file
#>               1            1982 VHP_SMN_annual_ndvi_1982.tif
#>               2            1983 VHP_SMN_annual_ndvi_1983.tif
#>               3            1984 VHP_SMN_annual_ndvi_1984.tif
#>               4            1985 VHP_SMN_annual_ndvi_1985.tif
#>               5            1986 VHP_SMN_annual_ndvi_1986.tif
#>               6            1987 VHP_SMN_annual_ndvi_1987.tif
#>               7            1988 VHP_SMN_annual_ndvi_1988.tif
#>               8            1989 VHP_SMN_annual_ndvi_1989.tif
#>               9            1990 VHP_SMN_annual_ndvi_1990.tif
#>              10            1991 VHP_SMN_annual_ndvi_1991.tif
#>              11            1992 VHP_SMN_annual_ndvi_1992.tif
#>              12            1993 VHP_SMN_annual_ndvi_1993.tif
#>              13            1994 VHP_SMN_annual_ndvi_1994.tif
#>              14            1995 VHP_SMN_annual_ndvi_1995.tif
#>              15            1996 VHP_SMN_annual_ndvi_1996.tif
#>              16            1997 VHP_SMN_annual_ndvi_1997.tif
#>              17            1998 VHP_SMN_annual_ndvi_1998.tif
#>              18            1999 VHP_SMN_annual_ndvi_1999.tif
#>              19            2000 VHP_SMN_annual_ndvi_2000.tif
#>              20            2001 VHP_SMN_annual_ndvi_2001.tif
#>              21            2002 VHP_SMN_annual_ndvi_2002.tif
#>              22            2003 VHP_SMN_annual_ndvi_2003.tif
#>              23            2004 VHP_SMN_annual_ndvi_2004.tif
#>              24            2005 VHP_SMN_annual_ndvi_2005.tif
#>              25            2006 VHP_SMN_annual_ndvi_2006.tif
#>              26            2007 VHP_SMN_annual_ndvi_2007.tif
#>              27            2008 VHP_SMN_annual_ndvi_2008.tif
#>              28            2009 VHP_SMN_annual_ndvi_2009.tif
#>              29            2010 VHP_SMN_annual_ndvi_2010.tif
#>              30            2011 VHP_SMN_annual_ndvi_2011.tif
#>              31            2012 VHP_SMN_annual_ndvi_2012.tif
#>              32            2013 VHP_SMN_annual_ndvi_2013.tif
#>              33            2014 VHP_SMN_annual_ndvi_2014.tif
#>              34            2015 VHP_SMN_annual_ndvi_2015.tif
#>              35            2016 VHP_SMN_annual_ndvi_2016.tif
#>              36            2017 VHP_SMN_annual_ndvi_2017.tif
#>              37            2018 VHP_SMN_annual_ndvi_2018.tif
#>              38            2019 VHP_SMN_annual_ndvi_2019.tif
#>              39            2020 VHP_SMN_annual_ndvi_2020.tif
#>              40            2021 VHP_SMN_annual_ndvi_2021.tif
#>              41            2022 VHP_SMN_annual_ndvi_2022.tif
#>              42            2023 VHP_SMN_annual_ndvi_2023.tif
#> Stack built: 42 layers, 146 x 338 cells.
#> >> [read_ordered_stack()] elapsed: 0.94 s
mei <- read.csv(example_data("mei_v2/mei_v2_annual.csv"))
enso <- association_test(mei$mei, ndvi, method = "pearson",
                         t = mei$year, lag = 1, detrend = TRUE,
                         report = FALSE, verbose = FALSE)
summary(enso)
#> <Pearson association result>
#> Lag: 1 | leads: x leads y by 1 time step | detrend: TRUE | alternative: two.sided
#> Interval: x 1982 to 2022 | y 1983 to 2023
#> Cells tested: 15710 | valid pairs: 12 to 41
#> Estimate: median 0.073, range [-0.623, 0.697]
#> Shared linear trend: removed | shared autocorrelation: 42.1% of cells
#>  alpha n_significant n_positive n_negative pct_significant n_valid
#>   0.05          3344       2688        656           21.29   15710
#> Note: both variables are autocorrelated with the same sign in 42% of cells; p-values may be too small.
#> p-values are uncorrected for multiple testing: see fdr_correction().
plot(enso, panels = "estimate")


# These p-values are uncorrected: one test was made per cell. Correct
# them before reporting significant cells.
fdr <- fdr_correction(enso$stats$p, method = "BKY", report = FALSE,
                      verbose = FALSE)
fdr
#> <FDR correction result (BKY)>
#> Valid cells: 15710 | raw: 3344 significant
#> FDR-BKY: 428 significant
plot(fdr)


# Two single series: global mean NDVI and the index.
global <- terra::global(ndvi, "mean", na.rm = TRUE)$mean
association_test(mei$mei, global, method = "spearman", t = mei$year,
                 report = FALSE, verbose = FALSE)
#> <Spearman association result>
#> Lag: 0 | leads: none (same time step) | detrend: FALSE | alternative: two.sided
#> Interval: x 1982 to 2023 | y 1982 to 2023
#> Estimate: -0.212 | statistic: -1.369 | p: 0.179 | pairs: 42
#> Note: both variables have a linear trend; the association may only reflect it. See 'detrend'.
# }
```
