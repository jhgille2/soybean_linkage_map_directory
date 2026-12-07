"""Shared helpers: paths, chromosome naming, Marey-map fitting and interpolation."""
from __future__ import annotations

import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
DATA = ROOT / "data"
CONFIG = ROOT / "config"

CHROMS = [f"Gm{i:02d}" for i in range(1, 21)]

# Classical soybean linkage-group names (Cregan et al. 1999) <-> chromosome numbers.
LG_TO_CHROM = {
    "D1A": "Gm01", "D1B": "Gm02", "N": "Gm03", "C1": "Gm04", "A1": "Gm05",
    "C2": "Gm06", "M": "Gm07", "A2": "Gm08", "K": "Gm09", "O": "Gm10",
    "B1": "Gm11", "H": "Gm12", "F": "Gm13", "B2": "Gm14", "E": "Gm15",
    "J": "Gm16", "D2": "Gm17", "G": "Gm18", "L": "Gm19", "I": "Gm20",
}
CHROM_TO_LG = {v: k.replace("D1A", "D1a").replace("D1B", "D1b") for k, v in LG_TO_CHROM.items()}

# Reference assemblies used for physical coordinates (LIS Data Store names).
ASSEMBLIES = {
    "Wm82.gnm1": "Glyma1.01 / Wm82.a1 (JGI Glycine max v1.1; Schmutz et al. 2010)",
    "Wm82.gnm2": "Wm82.a2.v1 (JGI Glycine max v2.0; Song et al. 2016)",
    "Wm82.gnm4": "Wm82.a4.v1 (JGI Glycine max v4.0; Valliyodan et al. 2019)",
    "Wm82.gnm5": "Wm82 genome assembly 5 (Wm82-NJAU T2T, LIS renaming)",
    "Wm82.gnm6": "Wm82.a6.v1 (Williams 82 ISU-01 v2.1; Garcia et al. 2025)",
}
PRIMARY_ASSEMBLY = "Wm82.gnm2"


def norm_chrom(x) -> str | None:
    """Any chromosome / linkage-group label -> 'Gm01'..'Gm20' (None if not a chromosome)."""
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return None
    s = str(x).strip()
    if not s:
        return None
    m = re.search(r"(?:Gm|Chr|chr|Chromosome|LG|lg)[ _.]?0*(\d{1,2})$", s)
    if m and 1 <= int(m.group(1)) <= 20:
        return f"Gm{int(m.group(1)):02d}"
    if re.fullmatch(r"\d{1,2}(\.0)?", s) and 1 <= int(float(s)) <= 20:
        return f"Gm{int(float(s)):02d}"
    key = s.upper().replace("_", "").replace("-", "")
    key = re.sub(r"^(LG|GM)(?=[A-Z])", "", key)
    if key in LG_TO_CHROM:
        return LG_TO_CHROM[key]
    return None


def load_yaml(path: Path) -> dict:
    with open(path) as fh:
        return yaml.safe_load(fh)


def write_tsv(df: pd.DataFrame, path: Path, float_format: str = "%.6g") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if str(path).endswith(".gz"):
        with gzip.GzipFile(path, "wb", mtime=0) as fh:
            fh.write(df.to_csv(sep="\t", index=False, float_format=float_format).encode())
    else:
        df.to_csv(path, sep="\t", index=False, float_format=float_format)
    print(f"  wrote {path.relative_to(ROOT)} ({len(df):,} rows)")


def read_tsv(path: Path, **kw) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", **kw)


# ----------------------------------------------------------------------------- Marey maps

def pava(y: np.ndarray, w: np.ndarray | None = None) -> np.ndarray:
    """Weighted isotonic (non-decreasing) regression by pool-adjacent-violators."""
    y = np.asarray(y, float)
    w = np.ones_like(y) if w is None else np.asarray(w, float)
    vals, wts, cnts = [], [], []
    for yi, wi in zip(y, w):
        vals.append(yi); wts.append(wi); cnts.append(1)
        while len(vals) > 1 and vals[-2] > vals[-1]:
            v2, w2, c2 = vals.pop(), wts.pop(), cnts.pop()
            v1, w1, c1 = vals.pop(), wts.pop(), cnts.pop()
            wt = w1 + w2
            vals.append((v1 * w1 + v2 * w2) / wt); wts.append(wt); cnts.append(c1 + c2)
    return np.repeat(vals, cnts)


def fit_marey(bp: np.ndarray, cm: np.ndarray, outlier_cm: float = 5.0, max_iter: int = 5):
    """Fit a monotone genetic-vs-physical (Marey) function to one chromosome of one map.

    Returns (knots_bp, knots_cm, keep_mask, flipped). The map is oriented so cM increases
    with bp (flipped=True when the published orientation was reversed). Markers whose cM is
    more than `outlier_cm` from the isotonic fit are dropped iteratively (they are usually
    mis-placed in the assembly or mis-mapped). Knots are unique bp positions with the
    isotonic cM averaged at each position.
    """
    bp = np.asarray(bp, float)
    cm = np.asarray(cm, float)
    order = np.argsort(bp, kind="stable")
    bp, cm = bp[order], cm[order]
    flipped = False
    if len(bp) > 2 and pd.Series(bp).corr(pd.Series(cm), method="spearman") < 0:
        cm = cm.max() - cm
        flipped = True
    keep = np.ones(len(bp), bool)
    for _ in range(max_iter):
        iso = pava(cm[keep])
        resid = np.abs(cm[keep] - iso)
        bad = resid > outlier_cm
        if not bad.any():
            break
        # drop the worst residuals first (at most 5% per round)
        thr = max(outlier_cm, np.quantile(resid, 0.95))
        idx = np.flatnonzero(keep)
        drop = idx[resid >= thr] if (resid >= thr).any() else idx[bad]
        keep[drop] = False
    iso = pava(cm[keep])
    kb = bp[keep]
    df = pd.DataFrame({"bp": kb, "cm": iso}).groupby("bp", as_index=False)["cm"].mean()
    # keep original marker order for the mask
    mask = np.zeros(len(order), bool)
    mask[order[keep]] = True
    return df["bp"].to_numpy(), df["cm"].to_numpy(), mask, flipped


def marey_eval(knots_bp: np.ndarray, knots_cm: np.ndarray, x: np.ndarray,
               chrom_len: float | None = None, end_window: float = 2e6):
    """Evaluate a Marey function at bp positions x (piecewise linear between knots).

    Outside the marker span the function is extended linearly using the mean rate of the
    terminal `end_window` bp of the span (flagged by the second return value).
    Returns (cm, inside_span_mask).
    """
    x = np.asarray(x, float)
    kb, kc = np.asarray(knots_bp, float), np.asarray(knots_cm, float)
    y = np.interp(x, kb, kc)
    inside = (x >= kb[0]) & (x <= kb[-1])
    if len(kb) >= 2:
        lo = kb[0] + min(end_window, kb[-1] - kb[0])
        r_lo = (np.interp(lo, kb, kc) - kc[0]) / max(lo - kb[0], 1)
        hi = kb[-1] - min(end_window, kb[-1] - kb[0])
        r_hi = (kc[-1] - np.interp(hi, kb, kc)) / max(kb[-1] - hi, 1)
        y = np.where(x < kb[0], kc[0] - (kb[0] - x) * r_lo, y)
        y = np.where(x > kb[-1], kc[-1] + (x - kb[-1]) * r_hi, y)
    return y, inside


def lift(x: np.ndarray, src: np.ndarray, dst: np.ndarray) -> np.ndarray:
    """Piecewise-linear coordinate conversion through collinear anchor pairs (src -> dst)."""
    o = np.argsort(src)
    return np.interp(x, np.asarray(src)[o], np.asarray(dst)[o], left=np.nan, right=np.nan)
