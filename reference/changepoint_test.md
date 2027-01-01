# Cell-wise test for an abrupt change

Tests, in every cell of a raster time series, whether the series has an
abrupt change in level, and returns its statistic, p-value, position and
size. The p-values can be passed directly to
[`fdr_correction()`](https://olive-r.github.io/sptrends/reference/fdr_correction.md).

## Usage

``` r
changepoint_test(
  x,
  method = c("Pettitt", "SNHT", "BuishandR", "BuishandU", "CUSUM"),
  trend = c("linear", "quadratic"),
  t = NULL,
  alpha = c(0.1, 0.05, 0.01),
  report = TRUE,
  verbose = TRUE
)
```

## Arguments

- x:

  A
  [`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html);
  each layer is one time step, in increasing chronological order. Cells
  with a missing or non-finite value in any layer are excluded.

- method:

  Change-point test. `"Pettitt"` (default), `"SNHT"`, `"BuishandR"`
  (range) and `"BuishandU"` detect a change in level, abrupt or gradual;
  `"CUSUM"` detects an abrupt change in addition to a gradual trend.

- trend:

  Shape of the gradual trend for `method = "CUSUM"`: `"linear"`
  (default) or `"quadratic"`.

- t:

  Numeric vector with the time of each layer, such as the years, finite
  and strictly increasing. Used to express the position of the change
  and to fit the trend of `"CUSUM"`. Default `NULL`: `1:nlyr(x)`.

- alpha:

  Numeric vector of significance thresholds for the report, uncorrected
  for multiple testing.

- report:

  Logical. If `TRUE` (default), print a summary and draw the maps.

- verbose:

  Logical. Print progress messages and elapsed time.

## Value

A list of class `c("changepoint_test", "sptrends")`, with:

- stats:

  A four-layer `SpatRaster`: `statistic`, positive for an increase and
  negative for a decrease (`K`, `T0`, `R`, `U` or the largest sum); `p`;
  `changepoint`, the last time **before** the change, in the units of
  `t`; and `magnitude`, the size of the change: the median after it
  minus the median before it for Pettitt, the difference between means
  for SNHT and Buishand, and the step fitted together with the trend for
  CUSUM. Series that are constant, or follow the trend of CUSUM exactly,
  have `statistic = 0`, `p = 1` and no position or magnitude.

- method:

  The test used.

- trend:

  The trend of `"CUSUM"`, or `NULL`.

- t:

  The time of each layer.

## Details

**Function type:** **Core function** – a cell-wise test, independent of
TST and RTA. Typically followed by
[`fdr_correction()`](https://olive-r.github.io/sptrends/reference/fdr_correction.md).

## Typical use

Use it when the question is *when* a series changed, rather than whether
it increases or decreases steadily: a fire, a dam, a change of land use
or of sensor. For a gradual change use
[`trend_test()`](https://olive-r.github.io/sptrends/reference/trend_test.md).

Start with the default, Pettitt's test. If the series may also have a
gradual trend, as most climate and vegetation series do, compare it with
`method = "CUSUM"`. If consecutive time steps are correlated, use
[`prewhiten()`](https://olive-r.github.io/sptrends/reference/prewhiten.md)
first, with `method = "SUPW"`. Then apply
[`fdr_correction()`](https://olive-r.github.io/sptrends/reference/fdr_correction.md)
to `p`.

## Methodological details

**One change per series**

Every method looks for a single change. A series with several is not
divided into parts, and two changes in opposite directions may cancel
out. `"BuishandR"` is the most sensitive to them, although it gives a
single position.

**Abrupt or gradual change**

A test for an abrupt change does not prove that the change was abrupt.
Most of them compare "the level is constant" with "the level changed
once". A gradual trend is neither, but it is much further from the first
than from the second: the values at the end differ from those at the
beginning, the test is significant, and the change is placed near the
middle of the series, where nothing happened. Lund et al. (2023)
describe this as one of the common pitfalls of change-point analysis.

The methods answer two different questions:

- *Did the level change?* `"Pettitt"`, `"SNHT"`, `"BuishandR"` and
  `"BuishandU"`. They are powerful, and significant with any change,
  abrupt or gradual. Read them as tests of homogeneity.

- *Is there an abrupt change in addition to the gradual one?* `"CUSUM"`.
  The gradual trend is part of the null hypothesis, so it does not count
  as a change.

The second answer depends on the shape given to the trend. A linear
trend has no effect on `trend = "linear"`, nor a parabola on
`trend = "quadratic"`, but a gradual change of another shape, such as
one that accelerates and then stops, may still be reported as abrupt. No
method separates both in every case: a gradual change completed in a few
time steps and an abrupt one are almost the same series.

It also has a price. Part of an abrupt change resembles a trend and is
absorbed by it, so that `"CUSUM"` detects fewer real changes, and
`trend = "quadratic"` hardly detects those near the ends of the series.
A result that is not significant does not mean that there was no abrupt
change.

In practice, compare both answers. If only the first group is
significant, a gradual change is a sufficient explanation. If `"CUSUM"`
is significant too, an abrupt change is supported, provided that
consecutive time steps are not strongly correlated: `"CUSUM"` does not
correct serial correlation, which also produces false changes in it.
Look at the series with
[`inspect_ts_cell()`](https://olive-r.github.io/sptrends/reference/inspect_ts_cell.md)
before describing a change as a break.

Prewhitening does not solve this: it removes serial correlation, not the
gradual trend, and Pettitt's test is still significant with it.

A seasonal cycle has the same effect as a trend: the mean is not
constant without any change (Lund et al., 2023). Use annual series, or
remove the cycle first with
[`compute_anomalies()`](https://olive-r.github.io/sptrends/reference/compute_anomalies.md).

**What a significant result means**

The null hypothesis is that the series has no change. A small *p*-value
says that differences as large as the one observed are rare in series
without change. It does not say that the change was abrupt, that there
was only one, or what caused it. Nor does it measure the size of the
change, given by `magnitude`: in long series a very small change can be
significant.

The *p*-value already takes into account that every position was tried:
the position is not chosen first and tested later as if it were known.

One test is carried out per cell, so that many cells without change are
significant by chance. Apply
[`fdr_correction()`](https://olive-r.github.io/sptrends/reference/fdr_correction.md)
to `p` before reporting which cells changed. This correction takes the
*p*-values as they are: it deals with the number of tests, and does not
repair *p*-values that are too small because of a gradual trend or
serial correlation.

**Methods for a change in level**

- `"Pettitt"` (Pettitt, 1979) compares the ranks of the values before
  and after every possible position. It assumes no distribution and is
  little affected by extreme values. Its *p*-value is the approximation
  given by Pettitt, conservative in short series.

- `"SNHT"` (Alexandersson, 1986), the standard normal homogeneity test,
  compares means. It is the most sensitive to changes near the ends of
  the series, and extreme values produce false changes.

- `"BuishandR"` and `"BuishandU"` (Buishand, 1982) use the range and the
  sum of squares of the partial sums of deviations from the mean. The
  range is suitable when the level changes for some time and then
  returns, and has little power when that period is short (Buishand,
  1981). Except for a constant, `"BuishandU"` is the sum of squared
  CUSUM statistics that Lund et al. (2023) recommend for a single
  change.

**CUSUM test with a trend**

The trend is fitted to the whole series and removed, and the statistic
is the largest partial sum of the residuals, in absolute value.
`trend = "linear"` is the test of Gallagher et al. (2013);
`trend = "quadratic"` applies the same statistic to a curved trend,
based on the partial sums of polynomial regression residuals (MacNeill,
1978).

**Simulated *p*-values**

Except for Pettitt's test, the *p*-value is obtained from 100,000
simulated series without change, of the same length, with independent
normal values. The smallest one possible is therefore 0.00001.

**Serial correlation and prewhitening**

All the methods assume independent time steps. In many environmental
series a high value tends to be followed by another high value. The
series then stays above or below its mean for several steps, which looks
like a change, and the tests find many false ones (Robbins et al., 2011;
Serinaldi and Kilsby, 2016). Lund et al. (2023) recommend prewhitening
correlated series before testing for a single change.

As in the analysis of trends, prewhitening is a separate step, carried
out before the test with
[`prewhiten()`](https://olive-r.github.io/sptrends/reference/prewhiten.md):

    prewhiten(x, method = "SUPW")    removes serial correlation
        |
    changepoint_test()               tests the change
        |
    fdr_correction()                 corrects for multiple testing

There are two options:

- **`"SUPW"`, recommended here.** Serinaldi and Kilsby (2016) proposed
  it for Pettitt's test. It estimates the correlation together with the
  change, so that the change is not taken for correlation. SUPW is a
  prewhitening method, not another change-point test: the *p*-value is
  still that of Pettitt's test.

- **The methods for trends**, such as `"TFPW_WS"` or `"TFPW_Z"`. They
  preserve a linear trend, not a change in level: part of the change is
  taken for correlation, and fewer real changes are usually detected.
  `"TFPW_Y"` may leave many false changes, and `"VCTFPW"` may hide most
  of the real ones.

Choose one of them. They are alternatives, not successive steps:
`"SUPW"` is already a complete prewhitening and should not be combined
with another method.

In both cases there are fewer false changes, but also fewer real ones
detected, and more so the stronger the correlation. In short series with
strong correlation some excess of false changes remains. Without serial
correlation, prewhitening is unnecessary.

`"SUPW"` and `"TFPW_Y"` return one time step fewer, the first one: give
the remaining times in `t`.

**Position and size of the change**

They are calculated in every cell, also where the test is not
significant, and have no meaning there. Where it is significant, the
size is somewhat overestimated, because the position was chosen for
being the most different.

**Large rasters**

Series are read and tested in blocks of cells, and only the results are
kept in memory.

## Quality assurance

The statistics and positions of `"Pettitt"`, `"SNHT"`, `"BuishandR"` and
`"BuishandU"` match those of the `trend` package, and those of
`"CUSUM"`, with both trends, match the OLS-CUSUM process of
`strucchange` (Zeileis et al., 2002), which divides by the residual
standard error instead of the standard deviation over `n`. The
*p*-values of `strucchange` are not used: they do not take into account
that a trend was fitted.

As in `trend`, the range is divided by the standard deviation over
`n - 1` and by the square root of `n`. Buishand (1981) uses the standard
deviation over `n`; the *p*-value is the same. The percentiles published
there for 73 years are reproduced.

## References

Methods for a change in level:

- Pettitt, A.N. (1979) A non-parametric approach to the change-point
  problem. Applied Statistics, 28(2), 126-135.
  [doi:10.2307/2346729](https://doi.org/10.2307/2346729)

- Alexandersson, H. (1986) A homogeneity test applied to precipitation
  data. Journal of Climatology, 6(6), 661-675.
  [doi:10.1002/joc.3370060607](https://doi.org/10.1002/joc.3370060607)

- Buishand, T.A. (1981) The analysis of homogeneity of long-term
  rainfall records in the Netherlands. Scientific Report WR 81-7, Royal
  Netherlands Meteorological Institute (KNMI), De Bilt.

- Buishand, T.A. (1982) Some methods for testing the homogeneity of
  rainfall records. Journal of Hydrology, 58(1-2), 11-27.
  [doi:10.1016/0022-1694(82)90066-X](https://doi.org/10.1016/0022-1694%2882%2990066-X)

Abrupt change in addition to a gradual trend (`method = "CUSUM"`):

- Gallagher, C., Lund, R. and Robbins, M. (2013) Changepoint Detection
  in Climate Time Series with Long-Term Trends. Journal of Climate,
  26(14), 4994-5006.
  [doi:10.1175/JCLI-D-12-00704.1](https://doi.org/10.1175/JCLI-D-12-00704.1)

- MacNeill, I.B. (1978) Properties of Sequences of Partial Sums of
  Polynomial Regression Residuals with Applications to Tests for Change
  of Regression at Unknown Times. The Annals of Statistics, 6(2),
  422-433.
  [doi:10.1214/aos/1176344133](https://doi.org/10.1214/aos/1176344133)

On gradual trends, serial correlation and other pitfalls:

- Lund, R.B., Beaulieu, C., Killick, R., Lu, Q. and Shi, X. (2023) Good
  Practices and Common Pitfalls in Climate Time Series Changepoint
  Techniques: A Review. Journal of Climate, 36(23), 8041-8057.
  [doi:10.1175/JCLI-D-22-0954.1](https://doi.org/10.1175/JCLI-D-22-0954.1)

- Robbins, M., Gallagher, C., Lund, R. and Aue, A. (2011) Mean shift
  testing in correlated data. Journal of Time Series Analysis, 32(5),
  498-511.
  [doi:10.1111/j.1467-9892.2010.00707.x](https://doi.org/10.1111/j.1467-9892.2010.00707.x)

- Serinaldi, F. and Kilsby, C.G. (2016) The importance of prewhitening
  in change point analysis under persistence. Stochastic Environmental
  Research and Risk Assessment, 30(2), 763-777.
  [doi:10.1007/s00477-015-1041-5](https://doi.org/10.1007/s00477-015-1041-5)

Software used for validation:

- Zeileis, A., Leisch, F., Hornik, K. and Kleiber, C. (2002)
  strucchange: An R Package for Testing for Structural Change in Linear
  Regression Models. Journal of Statistical Software, 7(2), 1-38.
  [doi:10.18637/jss.v007.i02](https://doi.org/10.18637/jss.v007.i02)

## See also

[`prewhiten()`](https://olive-r.github.io/sptrends/reference/prewhiten.md)
for serial correlation,
[`trend_test()`](https://olive-r.github.io/sptrends/reference/trend_test.md)
for gradual changes,
[`fdr_correction()`](https://olive-r.github.io/sptrends/reference/fdr_correction.md)
for multiple testing and `break_type` in
[`sim_trend_stack()`](https://olive-r.github.io/sptrends/reference/sim_trend_stack.md)
to simulate known breaks.

Other Trend test functions:
[`trend_test()`](https://olive-r.github.io/sptrends/reference/trend_test.md)

## Examples

``` r
# Annual mean NDVI from the bundled environmental dataset.
r <- read_ordered_stack(example_data("vhp_ndvi"), verbose = FALSE)


# 1. Serial correlation: SUPW prewhitening, without the first year.
pw <- prewhiten(r, method = "SUPW", report = FALSE, verbose = FALSE)

# 2. Cells with a change in level.
change <- changepoint_test(pw$series, t = 1983:2023, report = FALSE,
                           verbose = FALSE)
change
#> <Pettitt change-point result>
#> Cells tested: 15675 | significant at alpha=0.05 (uncorrected): 7560 (48.2%)

# 3. Multiple testing.
fdr <- fdr_correction(change$stats$p, report = FALSE, verbose = FALSE)
print(fdr)
#> <FDR correction result (BH, BKY)>
#> Valid cells: 15675 | raw: 7560 significant
#> FDR-BH: 5760 significant
#> FDR-BKY: 6867 significant

# \donttest{
# An abrupt change in the original series, in addition to a linear trend.
step <- changepoint_test(r, method = "CUSUM", report = FALSE)
#> Note: 35 cells with data excluded (missing or non-finite values in at least one layer).
#> >> [changepoint_test()] elapsed: 2.15 s
plot(step, panels = "changepoint")

# }
```
