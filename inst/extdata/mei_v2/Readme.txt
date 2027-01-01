sptrends example dataset
========================

Dataset
-------
mei_v2_annual.csv

Description
-----------
This dataset is distributed with the sptrends package as a lightweight
example for tutorials, package documentation, vignettes and reproducible
examples.

It contains annual means of the Multivariate ENSO Index Version 2
(MEI.v2) for the period 1982-2023: one value per year, matching the
years of the bundled NDVI dataset (vhp_ndvi).

The dataset is intended exclusively for demonstration purposes and is
not a replacement for the original MEI.v2 dataset.

Original dataset
----------------
Dataset:
Multivariate ENSO Index Version 2 (MEI.v2)

Provider:
NOAA Physical Sciences Laboratory (PSL)

Original dataset characteristics
--------------------------------
Variable:
MEI.v2 (positive values: El Niño; negative values: La Niña)

Original temporal resolution:
12 overlapping bi-monthly seasons per year (DJ, JF, ..., ND)

Original temporal coverage:
1979-present

Processing
----------
1. Downloaded from https://psl.noaa.gov/enso/mei/data/meiv2.data on
   1 January 2027.
2. Temporal subset extracted (1982-2023).
3. Annual mean calculated from the 12 bi-monthly values.
4. Exported as CSV with the columns "year" and "mei".

Note that ENSO events usually peak around the end of the calendar year,
so an annual mean splits each event between two years.

Acknowledgement
---------------
Please acknowledge the NOAA Physical Sciences Laboratory as the original
source of the index.

Further information
-------------------
https://psl.noaa.gov/enso/mei/
