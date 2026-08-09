"""
Directional dengue spread between Costa Rican cantons: analysis pipeline.

Reconstructs a canton-to-canton spread map from weekly surveillance counts,
removes the shared seasonal/climatic signal, and computes the diagnostics
reported in the manuscript (receivers/sources, amplification factor,
directionality) together with the temporal and surveillance-robustness
analyses.

The raw weekly surveillance file is NOT distributed with this code (it is held
by the Costa Rican Ministry of Health under its data-sharing terms). Point
`--data` at a local copy with the expected layout (see README) to reproduce.

Author: Fabio Sanchez (CIMPA / Universidad de Costa Rica)
License: MIT (code). Derived outputs under CC-BY-4.0.
"""
from __future__ import annotations
import os, re, argparse
import numpy as np
import pandas as pd
from scipy.stats import gamma as _gamma, spearmanr
from scipy.optimize import nnls

# Costa Rica province code (first digit of canton code) -> name
PROVINCES = {1: "San Jose", 2: "Alajuela", 3: "Cartago", 4: "Heredia",
             5: "Guanacaste", 6: "Puntarenas", 7: "Limon"}


# --------------------------------------------------------------------------- #
# Data loading
# --------------------------------------------------------------------------- #
def load_weekly_dengue(path: str, sheet: str = "Dengue"):
    """Load the weekly canton-level dengue matrix.

    Expected layout (header=None): row index 1 holds canton names in columns 2+,
    data rows have an epidemiological-week label like 'Sem 12 - 1997' in column 0.

    Returns
    -------
    Y : (T, N) float array of weekly reported cases (weeks x cantons)
    meta : dict with 'names', 'codes', 'prov', 'year', 'woy'
    """
    d = pd.read_excel(path, sheet_name=sheet, header=None)
    names = (pd.Series(d.iloc[1, 2:].astype(str))
             .str.replace("Dengue_", "", regex=False).str.strip().values)
    tmask = d.iloc[2:, 0].astype(str).str.contains("Sem", na=False).values
    labels = d.iloc[2:, 0][tmask].astype(str).values
    woy = np.array([int(re.search(r"Sem\s*(\d+)", s).group(1)) for s in labels])
    year = np.array([int(re.search(r"(\d{4})", s).group(1)) for s in labels])
    Y = (d.iloc[2:, 2:][tmask]
         .apply(pd.to_numeric, errors="coerce").fillna(0).values.astype(float))

    def code(s):
        s = str(s)
        s = s.split("_", 1)[0] if "_" in s else s
        return int(re.match(r"\d+", s).group(0))
    codes = np.array([code(x) for x in names])
    meta = dict(names=names, codes=codes, prov=codes // 100, year=year, woy=woy)
    return Y, meta


# --------------------------------------------------------------------------- #
# Generation interval and transmission pressure
# --------------------------------------------------------------------------- #
def gi_weights(mean_days: float = 19.0, sd_days: float = 6.0, n_weeks: int = 8):
    """Weekly-discretised dengue generation-interval weights (gamma)."""
    mu, sd = mean_days / 7.0, sd_days / 7.0
    a = (mu / sd) ** 2
    scale = mu / a
    w = np.diff(_gamma.cdf(np.arange(0, n_weeks + 1), a, scale=scale))
    return w / w.sum()


def lagged_pressure(X: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Generation-interval-weighted recent history Lambda_j(t)=sum_s w_s X(t-s)."""
    S = len(w)
    G = np.zeros_like(X)
    for s in range(1, S + 1):
        G[s:, :] += w[s - 1] * X[:-s, :]
    return G


# --------------------------------------------------------------------------- #
# Spread-map reconstruction
# --------------------------------------------------------------------------- #
def reconstruct_C(Y: np.ndarray, w: np.ndarray, ridge: float = 0.05) -> np.ndarray:
    """Count-scale canton-to-canton spread map C (Eq. 1).

    Each row C[i, :] is estimated by non-negative ridge (Tikhonov-regularised)
    regression of I_i(t) on the generation-interval-weighted history of all
    cantons, solved as an augmented non-negative least-squares problem.
    """
    S = len(w)
    G = lagged_pressure(Y, w)
    Gu, Yu = G[S:, :], Y[S:, :]
    N = Y.shape[1]
    lam = ridge * np.trace(Gu.T @ Gu) / N
    A_aug = np.vstack([Gu, np.sqrt(lam) * np.eye(N)])
    C = np.zeros((N, N))
    for i in range(N):
        b_aug = np.concatenate([Yu[:, i], np.zeros(N)])
        C[i, :], _ = nnls(A_aug, b_aug)
    return C


# --------------------------------------------------------------------------- #
# Climate adjustment
# --------------------------------------------------------------------------- #
def deseasonalize(Y: np.ndarray, woy: np.ndarray) -> np.ndarray:
    """log(1+cases) with the week-of-year climatology removed per canton."""
    Yl = np.log1p(Y)
    clim = np.zeros_like(Yl)
    for wk in np.unique(woy):
        m = woy == wk
        clim[m, :] = Yl[m, :].mean(0, keepdims=True)
    return Yl - clim


def remove_common_modes(R: np.ndarray, k: int) -> np.ndarray:
    """Project out the k leading nationwide co-movement patterns (shared signal)."""
    if k <= 0:
        return R.copy()
    U, _, _ = np.linalg.svd(R, full_matrices=False)
    Rr = R.copy()
    for m in range(k):
        u = U[:, m:m + 1]
        Rr = Rr - u @ (u.T @ Rr)
    return Rr


def fit_operator(R: np.ndarray, w: np.ndarray, ridge: float = 0.05) -> np.ndarray:
    """Climate-adjusted directional operator A (signed ridge on anomalies)."""
    S = len(w)
    G = lagged_pressure(R, w)
    Gu, Ru = G[S:, :], R[S:, :]
    N = R.shape[1]
    lam = ridge * np.trace(Gu.T @ Gu) / N
    return (np.linalg.solve(Gu.T @ Gu + lam * np.eye(N), Gu.T @ Ru)).T


# --------------------------------------------------------------------------- #
# Diagnostics
# --------------------------------------------------------------------------- #
def amplification(A: np.ndarray) -> float:
    """Amplification factor = spectral norm (largest singular value) of A."""
    return float(np.linalg.svd(A, compute_uv=False)[0])


def directionality(A: np.ndarray) -> float:
    """Directionality index: antisymmetric (one-way) fraction of the operator."""
    anti = 0.5 * (A - A.T)
    return float(np.linalg.norm(anti) / (np.linalg.norm(A) + 1e-12))


def receivers_sources(A: np.ndarray):
    """Receiver and source weights from the dominant eigenvector of A."""
    val, vec = np.linalg.eig(A)
    k = int(np.argmax(np.abs(val)))
    recv = np.abs(vec[:, k]); recv = recv / recv.sum()
    valL, vecL = np.linalg.eig(A.T)
    kL = int(np.argmax(np.abs(valL)))
    src = np.abs(vecL[:, kL]); src = src / src.sum()
    return recv, src


def net_role(A: np.ndarray) -> np.ndarray:
    """Net role: out-strength minus in-strength from |A| off-diagonals."""
    Ao = np.abs(A).copy()
    np.fill_diagonal(Ao, 0.0)
    return Ao.sum(0) - Ao.sum(1)


# --------------------------------------------------------------------------- #
# Temporal analysis and surveillance controls
# --------------------------------------------------------------------------- #
def rolling_amplification(Y, meta, w, k=2, win=260, step=52, mask=None, level_robust=False):
    """Windowed amplification / directionality / burden over time.

    mask         : optional boolean canton subset (stable-panel control).
    level_robust : if True, per-canton detrend + unit-variance within window
                   (removes reporting scale and slow drift).
    """
    woy, year = meta["woy"], meta["year"]
    Yd = deseasonalize(Y, woy)
    T = Y.shape[0]
    rows = []
    start = 0
    while start + win <= T:
        idx = slice(start, start + win)
        R = Yd[idx, :][:, mask] if mask is not None else Yd[idx, :]
        if level_robust:
            R = _detrend_unitvar(R)
        R = remove_common_modes(R, k)
        A = fit_operator(R, w)
        yr_mid = year[start + win // 2]
        ann = Y[year == yr_mid].sum()
        rows.append((yr_mid, amplification(A), directionality(A), ann))
        start += step
    return np.array(rows)


def _detrend_unitvar(R):
    tt = np.arange(R.shape[0])
    X = np.vstack([np.ones_like(tt), tt]).T
    out = np.zeros_like(R)
    for j in range(R.shape[1]):
        beta = np.linalg.lstsq(X, R[:, j], rcond=None)[0]
        res = R[:, j] - X @ beta
        s = res.std()
        out[:, j] = res / s if s > 1e-9 else res
    return out


def coverage_trajectory(Y, meta):
    """Per-year active cantons and share of cases outside the top 10."""
    year = meta["year"]; yrs = sorted(set(year))
    active, share_out10 = [], []
    for y in yrs:
        tot = Y[year == y].sum(0)
        active.append(int((tot > 0).sum()))
        top10 = np.sort(tot)[::-1][:10].sum()
        share_out10.append(float(1 - top10 / tot.sum()) if tot.sum() > 0 else 0.0)
    return np.array(yrs), np.array(active), np.array(share_out10)


def receiver_stability(Y, meta, w, ks=(1, 2, 3)):
    """Spearman correlation of receiver rankings across common-mode-removal levels."""
    Yd = deseasonalize(Y, meta["woy"])
    recv = {k: receivers_sources(fit_operator(remove_common_modes(Yd, k), w))[0] for k in ks}
    out = {}
    for i, a in enumerate(ks):
        for b in ks[i + 1:]:
            out[(a, b)] = float(spearmanr(recv[a], recv[b]).correlation)
    return out


# --------------------------------------------------------------------------- #
# Driver
# --------------------------------------------------------------------------- #
def run(data_path: str, outdir: str = "derived", k: int = 2):
    os.makedirs(outdir, exist_ok=True)
    Y, meta = load_weekly_dengue(data_path)
    w = gi_weights()

    C = reconstruct_C(Y, w)                              # raw count-scale map
    Yd = deseasonalize(Y, meta["woy"])
    A = fit_operator(remove_common_modes(Yd, k), w)      # climate-adjusted operator
    recv, src = receivers_sources(A)
    net = net_role(A)

    roll_full = rolling_amplification(Y, meta, w, k=k)
    yrs_report = np.array([sum((Y[meta["year"] == y][:, j].sum() > 0)
                               for y in sorted(set(meta["year"]))) for j in range(Y.shape[1])])
    stable = yrs_report >= 18
    roll_stable = rolling_amplification(Y, meta, w, k=k, mask=stable)
    roll_levelrobust = rolling_amplification(Y, meta, w, k=k, level_robust=True)
    yrs, active, share_out10 = coverage_trajectory(Y, meta)
    stab = receiver_stability(Y, meta, w)

    # save derived (aggregate, shareable) outputs
    np.save(os.path.join(outdir, "spread_map_C.npy"), C)
    np.save(os.path.join(outdir, "climate_adjusted_operator_A.npy"), A)
    names = np.array([re.sub(r"^\s*\d+\s*", "", str(n).split("_", 1)[-1]).strip()
                      for n in meta["names"]])
    pd.DataFrame({"canton": names, "province": [PROVINCES[p] for p in meta["prov"]],
                  "receiver_weight": recv, "source_weight": src, "net_role": net}
                 ).to_csv(os.path.join(outdir, "canton_roles.csv"), index=False)
    pd.DataFrame(roll_full, columns=["year", "amplification", "directionality", "annual_cases"]
                 ).to_csv(os.path.join(outdir, "rolling_full.csv"), index=False)
    pd.DataFrame(roll_stable, columns=["year", "amplification", "directionality", "annual_cases"]
                 ).to_csv(os.path.join(outdir, "rolling_stable_panel.csv"), index=False)
    pd.DataFrame(roll_levelrobust, columns=["year", "amplification", "directionality", "annual_cases"]
                 ).to_csv(os.path.join(outdir, "rolling_level_robust.csv"), index=False)
    pd.DataFrame({"year": yrs, "active_cantons": active,
                  "share_cases_outside_top10": share_out10}
                 ).to_csv(os.path.join(outdir, "coverage_trajectory.csv"), index=False)

    def reldecline(a):
        return 100 * (1 - a[:, 1].min() / a[:, 1].max())

    print("Reproduced headline numbers")
    print("  top receivers      :", ", ".join(names[np.argsort(-recv)[:5]]))
    print("  amplification (windowed spectral norm): %.2f - %.2f"
          % (roll_full[:, 1].min(), roll_full[:, 1].max()))
    print("  relative decline   : full %.0f%% | stable %.0f%% | level-robust %.0f%%"
          % (reldecline(roll_full), reldecline(roll_stable), reldecline(roll_levelrobust)))
    print("  receiver-ranking Spearman across levels:",
          ", ".join("%.2f" % v for v in stab.values()))
    return dict(C=C, A=A, roll_full=roll_full, receiver_stability=stab)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Directional dengue spread pipeline")
    ap.add_argument("--data", required=True, help="path to weekly dengue .xlsx")
    ap.add_argument("--outdir", default="derived")
    ap.add_argument("--modes", type=int, default=2, help="common modes to remove")
    args = ap.parse_args()
    run(args.data, args.outdir, k=args.modes)
