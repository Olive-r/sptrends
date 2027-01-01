# 6. Association between two variables

``` r

library(sptrends)
r <- read_ordered_stack(example_data("vhp_ndvi"), report = FALSE,
                        verbose = FALSE)
```

## Why this matters

A trend describes how one variable changes through time. Many
environmental questions involve two: whether vegetation follows
rainfall, or whether it responds to a climate oscillation such as El
Niño.

In gridded data this question is answered separately for every valid
cell, which raises the same multiple-testing problem as trend analysis.
Time series add two more: unrelated variables appear associated when
both have a trend ([Yule, 1926](https://doi.org/10.2307/2341482)), and
*p*-values are too small when both are autocorrelated ([Pyper and
Peterman, 1998](https://doi.org/10.1139/f98-104)).

## What `association_test()` does

[`association_test()`](https://olive-r.github.io/sptrends/reference/association_test.md)
tests the association between two variables through time using Pearson,
Spearman or Kendall coefficients. Each variable can be a raster time
series or a single series:

| `x`    | `y`    | Result                                         |
|--------|--------|------------------------------------------------|
| Vector | Vector | One association                                |
| Raster | Vector | One association per cell, with the same series |
| Vector | Raster | The same, with the roles exchanged             |
| Raster | Raster | One association per pair of matching cells     |

It returns the coefficient, the test statistic, the raw *p*-value and
the number of valid pairs. The series are not transformed unless
requested.

## Basic workflow

The example uses the bundled annual NDVI and the annual mean of the
Multivariate ENSO Index ([MEI.v2](https://psl.noaa.gov/enso/mei/)) for
1982-2023. Positive values of the index indicate El Niño; negative
values, La Niña. The question is whether the index of one year is
associated with the NDVI of the next.

``` r

mei <- read.csv(example_data("mei_v2/mei_v2_annual.csv"))
enso <- association_test(mei$mei, r, method = "pearson", t = mei$year,
                         lag = 1, detrend = TRUE,
                         report = FALSE, verbose = FALSE)
enso
#> <Pearson association result>
#> Lag: 1 | leads: x leads y by 1 time step | detrend: TRUE | alternative: two.sided
#> Interval: x 1982 to 2022 | y 1983 to 2023
#> Cells tested: 15710 | significant at alpha=0.05 (uncorrected): 3344 (21.3%)
#> Note: both variables are autocorrelated with the same sign in 42% of cells; p-values may be too small.
#> p-values are uncorrected for multiple testing: see fdr_correction().
```

``` r

plot(enso, panels = "estimate")
```

![Global map of the Pearson correlation between the MEI.v2 index and the
NDVI of the following
year](h-association-test_files/figure-html/unnamed-chunk-3-1.png)

One test was performed per cell, so the *p*-values must be corrected
before reporting any cell as significant:

``` r

fdr <- fdr_correction(enso$stats$p, method = "BKY", report = FALSE,
                      verbose = FALSE)
fdr
#> <FDR correction result (BKY)>
#> Valid cells: 15710 | raw: 3344 significant
#> FDR-BKY: 428 significant
plot(fdr)
```

![Global map of significant cells after false discovery rate
correction](h-association-test_files/figure-html/unnamed-chunk-4-1.png)

## Understanding the results

The sign of the coefficient gives the direction: positive where NDVI
tends to be higher in the year after a high index, negative where it
tends to be lower.

The returned *p*-values are **uncorrected for multiple testing**. Some
cells fall below *α* = 0.05 by chance alone, and the printed count
includes them. The map to report is the one obtained with
[`fdr_correction()`](https://olive-r.github.io/sptrends/reference/fdr_correction.md),
whose methods are explained in the [multiple-testing
vignette](https://olive-r.github.io/sptrends/articles/e-fdr-correction.md).

FDR correction does not repair *p*-values that were already too small.
The note on autocorrelation in the printed result is therefore still
relevant here: the corrected map is exploratory. It is also an annual
mean over 100 km cells, and El Niño events usually peak around the end
of the year, so each one is split between two years. The example shows
the procedure, not an ecological finding.

## Choosing the main options

| Method | Measures | Main use |
|----|----|----|
| `pearson` ([Student, 1908](https://doi.org/10.1093/biomet/6.2-3.302)) | Linear association | Approximately normal data; the only method with `detrend` |
| `spearman` ([Spearman, 1904](https://doi.org/10.2307/1412159)) | Monotonic association of ranks | Outliers or curved relationships |
| `kendall` ([Kendall, 1938](https://doi.org/10.1093/biomet/30.1-2.81)) | Monotonic association of ordered pairs | The same, consistent with Mann-Kendall |

There is no default method: the choice must be explicit.

**Trend.** `detrend = FALSE` measures association including any shared
trend. `detrend = TRUE` asks whether the departures from each trend vary
together:

``` r

with_trend <- association_test(mei$mei, r, method = "pearson", t = mei$year,
                               lag = 1, report = FALSE, verbose = FALSE)
with_trend
#> <Pearson association result>
#> Lag: 1 | leads: x leads y by 1 time step | detrend: FALSE | alternative: two.sided
#> Interval: x 1982 to 2022 | y 1983 to 2023
#> Cells tested: 15710 | significant at alpha=0.05 (uncorrected): 4340 (27.6%)
#> Note: both variables have a linear trend in 58% of cells; the association may only reflect it. See 'detrend'.
#> Note: both variables are autocorrelated with the same sign in 42% of cells; p-values may be too small.
#> p-values are uncorrected for multiple testing: see fdr_correction().
```

The table shows why this matters: the percentage of false positives
between unrelated series of 42 years, where the correct value is 5.

| Autocorrelation in both | Shared trend | Pearson | Pearson, `detrend = TRUE` |
|-------------------------|--------------|---------|---------------------------|
| 0                       | No           | 4.9     | 4.8                       |
| 0                       | Yes          | 42.6    | 4.9                       |
| 0.4                     | Yes          | 45.5    | 9.2                       |
| 0.7                     | Yes          | 50.7    | 21.3                      |

Removing the trend solves the first problem, but not autocorrelation,
whether positive or negative in both series. The function reports both
and corrects neither on its own.

**Lag.** `lag = 1` pairs `x` in one time step with `y` in the next; a
negative value reverses the order. The printed result states which
variable comes first.

## Common mistakes

- Do not interpret raw *p* \< *α* as raster-wide significance; correct
  the *p*-values with
  [`fdr_correction()`](https://olive-r.github.io/sptrends/reference/fdr_correction.md)
  first (see [multiple-testing
  vignette](https://olive-r.github.io/sptrends/articles/e-fdr-correction.md)).
- Do not try several lags or methods and report only the best one; that
  is also multiple testing, and correcting across cells does not account
  for it.
- Do not use
  [`prewhiten()`](https://olive-r.github.io/sptrends/reference/prewhiten.md)
  to remove a shared trend; it preserves the trend by design.
- Do not use `detrend` to remove seasonality; apply
  [`compute_anomalies()`](https://olive-r.github.io/sptrends/reference/compute_anomalies.md)
  to monthly series first.
- Do not interpret association as causation, nor association through
  time as spatial similarity between two maps.

## Next steps

Use
[`vignette("e-fdr-correction")`](https://olive-r.github.io/sptrends/articles/e-fdr-correction.md)
before reporting significant cells, and
[`vignette("c-trend-test")`](https://olive-r.github.io/sptrends/articles/c-trend-test.md)
to study the trend of each variable separately.

## Further details

See
[`?association_test`](https://olive-r.github.io/sptrends/reference/association_test.md)
for assumptions, degrees of freedom, treatment of ties and missing
values, diagnostics, validation and complete references.

## References

- Kendall, M.G. (1938) A new measure of rank correlation. *Biometrika*,
  30(1-2), 81-93. <https://doi.org/10.1093/biomet/30.1-2.81>
- Pyper, B.J. and Peterman, R.M. (1998) Comparison of methods to account
  for autocorrelation in correlation analyses of fish data. *Canadian
  Journal of Fisheries and Aquatic Sciences*, 55(9), 2127-2140.
  <https://doi.org/10.1139/f98-104>
- Spearman, C. (1904) The Proof and Measurement of Association between
  Two Things. *The American Journal of Psychology*, 15(1), 72-101.
  <https://doi.org/10.2307/1412159>
- Student (1908) Probable error of a correlation coefficient.
  *Biometrika*, 6(2-3), 302-310.
  <https://doi.org/10.1093/biomet/6.2-3.302>
- Yule, G.U. (1926) Why do we Sometimes get Nonsense-Correlations
  between Time-Series? *Journal of the Royal Statistical Society*,
  89(1), 1-63. <https://doi.org/10.2307/2341482>
