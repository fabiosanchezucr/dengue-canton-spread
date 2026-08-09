# Data

The weekly canton-level dengue surveillance file is **not distributed with this
repository**. It was provided by the Costa Rican Ministry of Health and is
subject to its data-sharing terms.

Place a local copy here as `dengue_weekly.xlsx`, or pass `--data /path/to/file`
to the pipeline and figure scripts.

## Expected layout

An Excel workbook with a sheet named `Dengue`, read with `header=None`:

- Row index 1 holds canton names in columns 2 and beyond. Names carry a
  three-digit canton code whose leading digit is the province, optionally
  prefixed with `Dengue_` (e.g. `Dengue_701_Limon`).
- Data rows have an epidemiological-week label in column 0 containing both the
  week and the year (e.g. `Sem 12 - 1997`).
- Cell values are weekly reported case counts; non-numeric entries are coerced
  to zero.

Rows without a `Sem` label are ignored, so trailing total and population rows
in the source workbook do not need to be stripped by hand.

## Version used in the manuscript

The published analysis used the 15 June revision covering 1993 to mid-2012:
1018 epidemiological weeks, 81 cantons, 246,524 reported cases summed across
canton columns.

Note that in that workbook the separate country-total column sums to 244,963
rather than 246,524. The analysis uses the sum over canton columns.
