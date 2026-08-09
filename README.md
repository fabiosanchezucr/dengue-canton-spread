# Directional dengue spread across Costa Rican cantons

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Analysis and figure code for:

> Sanchez, F. **Network amplification of dengue declines as endemicity rises:
> climate-adjusted directional spread across Costa Rican cantons, 1993–2012.**

The code reconstructs a canton-to-canton spread map from weekly Ministry of
Health surveillance, removes the shared seasonal and climatic signal, and
computes the diagnostics reported in the manuscript: receiving and source
cantons, the amplification factor, and the directionality index, tracked over
five-year windows.

## Quick start

```bash
pip install -r requirements.txt

# full analysis: writes operators and rolling CSVs to derived/
python -m dengue_spread.pipeline --data path/to/dengue_weekly.xlsx --outdir derived

# all 12 manuscript figures
python -m dengue_spread.figures --data path/to/dengue_weekly.xlsx \
       --derived derived --outdir figures
```

Output filenames match the `\includegraphics` keys in the manuscript source, so
`figures/` can be dropped next to the `.tex` file and it will compile. See
[FIGURES.md](FIGURES.md) for the figure-by-figure map and per-figure options.

## Repository layout

```
dengue_spread/
  pipeline.py     estimation: loading, generation interval, operators C and A,
                  diagnostics, windowed and surveillance-robustness analyses
  figures.py      all 12 manuscript figures, one function each
derived/          cached operators and rolling CSVs from pipeline.run()
figures/          rendered output, PNG and PDF
data/             where to put the surveillance workbook (not distributed)
FIGURES.md        figure map, usage, and the Figure S6 convention note
```

## Data availability

The weekly canton-level surveillance file is **not distributed here**. It was
provided by the Costa Rican Ministry of Health and is subject to its
data-sharing terms. See [data/README.md](data/README.md) for the expected
layout and for how to point the scripts at a local copy.

The contents of `derived/` are aggregate matrices and summary series computed
from that file. They contain no case-level or identifiable information, and are
released under CC-BY-4.0 so that the figures can be regenerated without access
to the raw workbook.

## Specification

Matching the Methods:

| Parameter | Value |
|---|---|
| Generation interval | gamma, mean 19 days, SD 6 days, 8 weekly lags |
| Ridge penalty | α = 0.05 |
| Common modes removed | k = 2 |
| Window | 5 years (260 weeks), stepped annually (52 weeks) |

Running `pipeline.py` on the manuscript's data reproduces the headline numbers:

```
top receivers      : Limon, Matina, Garabito, Guacimo, Orotina
amplification (windowed spectral norm): 2.35 - 3.63
relative decline   : full 35% | stable 31% | level-robust 27%
receiver-ranking Spearman across levels: 0.76, 0.85, 0.76
```

## Note on Figure S6

`fig_climate_adjustment` supports two conventions and they support different
claims. The default reproduces the published figure; `--scale-matched` holds
the measurement scale and penalty fixed across stages so that the climate
adjustment is the only thing varying. The stable stages agree under both, but
the sharp initial drop appears only under the default. The reasoning is set out
in full in [FIGURES.md](FIGURES.md#reproducibility-note-on-figure-s6); anyone
citing this figure should read that section first.

## License

Code is MIT (see [LICENSE](LICENSE)). Derived outputs in `derived/` are
CC-BY-4.0. The underlying surveillance data remains subject to Ministry of
Health terms.

## Citing

Please cite the manuscript. If you use the code, please also cite the archived
release; see [CITATION.cff](CITATION.cff) and replace the placeholder DOI above
once Zenodo has minted one.
