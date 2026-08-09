#!/usr/bin/env python3
"""Smoke test: exercise the estimation path on synthetic data.

The real surveillance workbook cannot be committed to a public repository, so
CI runs against a synthetic panel with the same shape and a known planted
structure. This checks that the pipeline runs end to end and that the
diagnostics behave as they should — not that the manuscript's numbers are
reproduced, which requires the real data.

Run directly:  python tests/test_smoke.py
"""
import sys
from pathlib import Path

import numpy as np

# Allow running as `python tests/test_smoke.py` from the repository root.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dengue_spread.pipeline import (amplification, deseasonalize, directionality,
                                    fit_operator, gi_weights, net_role,
                                    receivers_sources, remove_common_modes,
                                    rolling_amplification)

T, N = 520, 12          # 10 years of weekly data, 12 synthetic cantons
SEED = 0


def synthetic_panel(seed=SEED):
    """Weekly counts with a shared seasonal cycle plus a planted chain 0 -> 1 -> 2."""
    rng = np.random.default_rng(seed)
    woy = np.tile(np.arange(1, 53), T // 52)
    year = 1993 + np.repeat(np.arange(T // 52), 52)

    season = 6.0 * (1 + np.sin(2 * np.pi * (woy - 10) / 52))
    Y = rng.poisson(season[:, None] * np.ones(N)).astype(float)

    # Plant a directed chain: canton 0 leads 1 by three weeks, 1 leads 2.
    for t in range(3, T):
        Y[t, 1] += 0.6 * Y[t - 3, 0]
        Y[t, 2] += 0.6 * Y[t - 3, 1]
    return Y, year, woy


def main():
    Y, year, woy = synthetic_panel()
    w = gi_weights()

    assert np.isclose(w.sum(), 1.0), "generation-interval weights must sum to 1"
    assert 1 <= int(np.argmax(w)) + 1 <= 4, "GI mass should sit near three weeks"

    R = remove_common_modes(deseasonalize(Y, woy), k=2)
    assert R.shape == (T, N)

    A = fit_operator(R, w)
    assert A.shape == (N, N)
    assert np.isfinite(A).all(), "operator contains non-finite entries"

    amp = amplification(A)
    assert amp > 0, "amplification factor must be positive"

    d = directionality(A)
    assert 0.0 <= d <= 1.0, f"directionality index out of range: {d}"

    recv, src = receivers_sources(A)
    for name, v in (("receivers", recv), ("sources", src)):
        assert v.shape == (N,), f"{name} has wrong shape"
        assert np.isclose(v.sum(), 1.0), f"{name} should be normalised to sum to 1"
        assert (v >= 0).all(), f"{name} should be non-negative"

    assert net_role(A).shape == (N,)

    # A symmetric operator must have a directionality index of zero.
    sym = (A + A.T) / 2
    assert directionality(sym) < 1e-10, "symmetric operator should be non-directional"

    meta = dict(year=year, woy=woy)
    roll = rolling_amplification(Y, meta, w, k=2, win=260, step=52)
    assert roll.ndim == 2 and roll.shape[1] == 4, "rolling output has wrong shape"
    assert roll.shape[0] >= 2, "rolling analysis produced too few windows"
    assert np.isfinite(roll).all(), "rolling output contains non-finite values"

    print(f"OK  amplification={amp:.3f}  directionality={d:.3f}  "
          f"windows={roll.shape[0]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
