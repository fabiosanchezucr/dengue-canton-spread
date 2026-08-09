# Figure generation

Scripts that regenerate every figure in

> *Network amplification of dengue declines as endemicity rises: climate-adjusted
> directional spread across Costa Rican cantons, 1993--2012*

Output filenames match the `\includegraphics` keys in `dengue.tex` exactly, so the
`figures/` directory can be dropped next to the `.tex` file and it will compile.

## Files

| file | role |
|---|---|
| `dengue_spread/pipeline.py` | estimation: loading, generation interval, operators `C` and `A`, diagnostics, windowed analysis |
| `dengue_spread/figures.py` | all 12 manuscript figures, one function each |
| `dengue_spread/derived/` | cached operators and rolling CSVs from `pipeline.run()` |

## Usage

```bash
pip install -r requirements.txt

# all 12 figures, recomputing every operator from the raw file
python -m dengue_spread.figures --data dengue_weekly.xlsx --outdir figures

# faster: reuse the cached operators / rolling CSVs
python -m dengue_spread.figures --data dengue_weekly.xlsx \
       --derived dengue_spread/derived --outdir figures

# a single figure
python -m dengue_spread.figures --data dengue_weekly.xlsx --only fig_net_role
```

Each figure is written as both `.png` (300 dpi-equivalent, dpi=200 with tight
bbox) and `.pdf`.

## Figure map

| manuscript | function | file |
|---|---|---|
| Fig 1 | `fig_spacetime_heatmap` | `fig_spacetime_heatmap.png` |
| Fig 2 | `fig_invasion_timing` | `fig_invasion_timing.png` |
| Fig 3 | `fig_spread_matrix` | `fig_spread_matrix.png` |
| Fig 4 | `dengue_hub_sink_cantons` | `dengue_hub_sink_cantons.png` |
| Fig 5 | `dengue_spread_over_time_applied` | `dengue_spread_over_time_applied.png` |
| Fig 6 | `fig_surveillance_control` | `fig_surveillance_control.png` |
| Fig S1 | `fig_national_timeseries` | `fig_national_timeseries.png` |
| Fig S2 | `fig_seasonal_by_province` | `fig_seasonal_by_province.png` |
| Fig S3 | `fig_burden_by_province` | `fig_burden_by_province.png` |
| Fig S4 | `fig_net_role` | `fig_net_role.png` |
| Fig S5 | `fig_spread_network` | `fig_spread_network.png` |
| Fig S6 | `fig_climate_adjustment` | `fig_climate_adjustment.png` |

Which operator each figure uses:

* **`C`** (count-scale, non-negative reconstruction): Figure 3 only.
* **`A`** (climate-adjusted, signed): Figures 4, 5, 6, S4, S5, S6.
* **raw incidence** (no operator): Figures 1, 2, S1, S2, S3.

Fixed settings, matching the Methods: generation interval gamma(mean 19 d, sd 6 d)
over `S=8` weekly lags; ridge `alpha=0.05`; `k=2` common modes; five-year windows
(260 weeks) stepped annually (52 weeks).

## Reproducibility note on Figure S6

`fig_climate_adjustment` accepts two conventions, and they tell different stories.
This is worth understanding before the figure goes to a methods-focused referee.

**Default (`scale_matched=False`), which is what the published figure shows.**
The `raw` stage is fit on the untransformed **count** scale with a weak penalty,
while every later stage is on the log scale with `alpha=0.05`. Stage values:

```
raw (counts) = 24.99   seasonal = 1.80   +1 = 1.70   +2 = 1.78   +3 = 1.72
```

The apparent collapse from ~25x to ~1.8x therefore mixes **three** changes at
once: measurement scale (counts vs log), penalty strength (weak vs `alpha=0.05`),
and the climate adjustment itself. Only the third is what the caption claims to
show.

**`--scale-matched`**, which holds scale and penalty fixed so the climate
adjustment is the only thing that varies:

```
raw (log)    =  1.69   seasonal = 1.80   +1 = 1.70   +2 = 1.78   +3 = 1.72
```

Flat. The defensible reading is that the climate-adjusted amplification is
**stable across removal levels**, not that raw spread is inflated twenty-fold.

The manuscript claim that this figure is cited for in Section 3.5, that
amplification "persists at three- to fourfold regardless of how aggressively the
shared-climate signal is removed", is supported either way: the `+1/+2/+3` stages
are stable in both conventions. It is the *sharp drop* in the S6 caption that is
convention-dependent.

Note also that these are full-record values; the three- to fourfold figure quoted
in the text is the **windowed** estimate (2.4 to 3.6 at `alpha=0.05`), since the
operator is re-estimated within each five-year window.
