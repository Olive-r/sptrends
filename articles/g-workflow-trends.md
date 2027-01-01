# 5. Trend workflows and published methods

``` r

library(sptrends)
r <- read_ordered_stack(example_data("vhp_ndvi"), report = FALSE,
                        verbose = FALSE)
```

## Why this matters

A complete trend analysis is not one problem but several: serial
correlation within each cell’s own series, spatial dependence among
neighbouring cells, and the multiplicity created by testing many cells
at once.

A workflow’s own structure mirrors this: one stage per challenge –
prewhitening, trend testing, slope estimation, multiple-testing
correction – run in a fixed order that keeps track of itself, rather
than left to be reassembled by hand each time and risking a lost
intermediate result along the way.

That structure follows True Significant Trends (TST), introduced by
[Gutiérrez-Hernández and García
(2025)](https://doi.org/10.1016/j.rsase.2024.101377) as the
methodological origin of sptrends: a published workflow that runs those
four stages in that exact sequence, each addressing one of the
challenges above.

## What `workflow_trends()` does

[`workflow_trends()`](https://olive-r.github.io/sptrends/reference/workflow_trends.md)
coordinates the selected stages and returns one `sptrends` object
compatible with [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html). Unlike TST
itself, it is configurable: the method of every stage can be changed,
and every stage except the trend test can be omitted, with
`prewhiten_method = "none"`, `slope_method = NULL` or
`fdr_method = NULL` – so not every configuration it can build should be
called TST.

## Basic workflow

``` r

result <- workflow_tst(r, report = FALSE, verbose = FALSE)
result
#> <True Significant Trends (TST) result>
#> Prewhitening: 5987 of 15675 cells modified (38.2%)
#> Trend test: 15675 cells (Sm statistic)
#> Theil-Sen slope: median 0.000264 (range -0.01025 to 0.009476)
#> Significant after FDR-BKY: 7855 (50.1%)
#> Use summary() for details, plot() for a map.
summary(result)
#> === FDR correction (the actual TST result) ===
#> Valid cells (m): 15675 | target q: 0.05
#> BKY -- pi0_hat: 0.573014 | m0_hat: 8982.0 | r1 (stage 1): 6693
#> 
#> === Theil-Sen slope ===
#>       Min.    1st Qu.     Median       Mean    3rd Qu.       Max.        NAs 
#> -0.0102537 -0.0001600  0.0002640  0.0002935  0.0007412  0.0094755      33673 
#> 
#> === Trend test, uncorrected (diagnostic only -- not the TST result; see FDR correction above) ===
#>   alpha n_significant n_not_significant pct_significant n_valid
#> 1  0.05          8095              7580           51.64   15675
```

[`workflow_tst()`](https://olive-r.github.io/sptrends/reference/workflow_tst.md)’s
own published defaults are exactly the same four stages introduced in
the preceding vignettes: selective trend-preserving prewhitening,
Contextual Mann-Kendall inference, Theil-Sen trend-magnitude estimation
and adaptive FDR-BKY correction – this is the [True Significant Trends
framework](https://doi.org/10.1016/j.rsase.2024.101377), the
methodological origin of `sptrends`, reproduced with no arguments other
than the input raster itself.

``` r

plot(result)
```

![TST direction map from
workflow_tst()](g-workflow-trends_files/figure-html/unnamed-chunk-3-1.png)

## Understanding the results

Beyond a single plot – a TST direction map by default, though
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) accepts other
representations – the object behind it keeps everything that produced
and explains that result: the output and elapsed time of each stage, and
the intermediate trend, slope and FDR results, all directly accessible.
Trend direction is derived from the sign of the CMK statistic, while
FDR-BKY determines which cells remain statistically significant; grey
cells are the ones that did not survive multiple-testing correction.

None of this replaces expert judgement. The statistics describe what the
data show under the chosen methods; whether that description is
meaningful for the question at hand, and what it implies in context, is
for the expert who configured the workflow to decide – not something the
workflow itself can determine.

## Choosing the main options

| Stage            | Main choices                                       |
|------------------|----------------------------------------------------|
| Prewhitening     | `TFPW_WS`, `TFPW_Y`, `TFPW_Z`, `VCTFPW`, or `none` |
| Trend test       | `CMK`, `MK`, `MMK`, or `OLS`                       |
| Slope            | `TS`, `OLS`, or `RM`                               |
| Multiple testing | `BH`, `BKY`, or `BY`                               |

![Options of workflow_trends() at each of its four stages, with the
paths followed by TST, RTA and the custom workflow compared
below](g-workflow-trends_files/figure-html/diagram-1.png)

Each path takes one option per stage. TST and RTA are published
workflows; the custom path is the one compared with TST
[below](#a-custom-workflow-compared-with-tst).

Stage-specific arguments are supplied through `prewhiten_args`,
`trend_args`, `slope_args` and `fdr_args`.

### Published workflows

[`workflow_tst()`](https://olive-r.github.io/sptrends/reference/workflow_tst.md)
and
[`workflow_rta()`](https://olive-r.github.io/sptrends/reference/workflow_rta.md)
run an entire published analysis in one line of code, each reproducing
one specific, citable method exactly – use them, rather than assembling
the same sequence by hand through
[`workflow_trends()`](https://olive-r.github.io/sptrends/reference/workflow_trends.md),
whenever the goal is to reproduce a published result:

| Workflow | Published sequence | Function |
|----|----|----|
| TST ([Gutiérrez-Hernández & García, 2025](https://doi.org/10.1016/j.rsase.2024.101377)) | Selective prewhitening, CMK, Theil-Sen, FDR-BKY | [`workflow_tst()`](https://olive-r.github.io/sptrends/reference/workflow_tst.md) |
| RTA ([Gutiérrez-Hernández & García, 2024](https://doi.org/10.3390/rs16203886)) | CMK, Theil-Sen, FDR-BH; no prewhitening | [`workflow_rta()`](https://olive-r.github.io/sptrends/reference/workflow_rta.md) |

``` r

tst <- workflow_tst(r, report = FALSE, verbose = FALSE)
rta <- workflow_rta(r, report = FALSE, verbose = FALSE)
```

Both functions permit documented extensions, but changing their
published defaults produces a derived variant rather than an exact
reproduction. Use
[`workflow_trends()`](https://olive-r.github.io/sptrends/reference/workflow_trends.md)
when the scientific question requires a genuinely custom combination.

## A custom workflow compared with TST

This configuration replaces every stage of TST with another defensible
choice: serial correlation is handled by the modified Mann-Kendall test
instead of prewhitening, the slope is Siegel’s repeated median, and
FDR-BY controls the false discovery rate under any form of dependence.

``` r

custom <- workflow_trends(
  r,
  prewhiten_method = "none",
  trend_method = "MMK",
  slope_method = "RM",
  fdr_method = "BY",
  report = FALSE,
  verbose = FALSE
)
```

``` r

plot(custom, legend = "bottom")
```

![Direction map of the custom
workflow](g-workflow-trends_files/figure-html/unnamed-chunk-6-1.png)

Comparing the two results cell by cell shows where the conclusion
depends on the method:

``` r

significant_sign <- function(trend, reject) {
  terra::setValues(trend[[1]], sign(terra::values(trend[[1]])[, 1]) * reject)
}
a <- significant_sign(result$trend, result$fdr$reject_BKY)
b <- significant_sign(custom$trend, custom$fdr$reject_BY)

classes <- c("Neither", "Only TST", "Only custom", "Both, same direction",
             "Both, opposite direction")
agreement <- terra::ifel(
  a != 0 & b != 0, terra::ifel(a == b, 3, 4),
  terra::ifel(a != 0, 1, terra::ifel(b != 0, 2, 0))
)
counts <- table(factor(terra::values(agreement), 0:4, classes))
knitr::kable(
  data.frame(Result = classes, Cells = as.integer(counts),
             Percentage = round(100 * as.vector(prop.table(counts)), 1)),
  caption = "Cells tested by both workflows"
)
```

| Result                   | Cells | Percentage |
|:-------------------------|------:|-----------:|
| Neither                  |  7142 |       45.9 |
| Only TST                 |  3632 |       23.4 |
| Only custom              |   627 |        4.0 |
| Both, same direction     |  4133 |       26.6 |
| Both, opposite direction |    19 |        0.1 |

Cells tested by both workflows {.table}

![Map of agreement between TST and the custom
workflow](g-workflow-trends_files/figure-html/unnamed-chunk-8-1.png)

The custom workflow finds 4,779 significant cells and TST 7,855. Much of
the difference is expected: FDR-BY is stricter than FDR-BKY, and MMK
tests each cell alone, whereas CMK also uses its neighbours. Where both
detect a trend, they almost always agree on its direction.

Fewer detections do not make a workflow better, nor do more. The
comparison shows which conclusions hold under different reasonable
choices and which ones need closer inspection.

## Common mistakes

- Do not label every complete custom workflow as TST; only
  [`workflow_tst()`](https://olive-r.github.io/sptrends/reference/workflow_tst.md)’s
  own published defaults reproduce that exact method (see [Published
  workflows](#published-workflows) above).
- Do not correct temporal autocorrelation twice by combining
  prewhitening and MMK without a specific rationale; both approaches
  address the same problem.
- Do not repeat workflow-managed arguments inside stage argument lists;
  `prewhiten_args`, `trend_args`, `slope_args` and `fdr_args` are for
  stage-specific options only, not for arguments the workflow itself
  already sets.
- Do not omit a stage merely to reduce computation without a
  methodological reason; each stage exists to address one of the three
  challenges described above.

## Next steps

Test several scientifically plausible configurations on the example
series and compare their intermediate diagnostics and final maps. This
sensitivity analysis helps reveal how serial-correlation treatment,
trend testing, slope estimation and multiple-testing correction
influence the results and provides a better understanding of the data
before analysing a new dataset.

Statistical output should not be accepted blindly. Examine the
underlying time series, spatial patterns, diagnostics and methodological
assumptions, and interpret the results in relation to the environmental
process being studied. Alternative configurations should be justified
scientifically, not selected because they produce more significant
trends.

## Further details

See
[`?workflow_trends`](https://olive-r.github.io/sptrends/reference/workflow_trends.md)
for configuration rules and
[`?workflow_tst`](https://olive-r.github.io/sptrends/reference/workflow_tst.md)
and
[`?workflow_rta`](https://olive-r.github.io/sptrends/reference/workflow_rta.md)
for the complete published methods, assumptions, limitations, quality
assurance and references.

## References

- Gutiérrez-Hernández, O. and García, L.V. (2024) Robust Trend Analysis
  in Environmental Remote Sensing. *Remote Sensing*, 16(20), 3886.
  <https://doi.org/10.3390/rs16203886>
- Gutiérrez-Hernández, O. and García, L.V. (2025) Uncovering True
  Significant Trends in Global Greening. *Remote Sensing
  Applications*, 101377. <https://doi.org/10.1016/j.rsase.2024.101377>
