"""Market data: ORATS option snapshot of 3 January 2024 (SPX, ETFs and single stocks).

Only quoted prices are used: bid/ask mids of calls and puts by strike and expiry. ORATS's own rate (iRate) and
residual rate (residualRateData) are kept for comparison, never as inputs.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parent.parent / "data" / "orats_20240103_subset.csv"
VALUATION_DATE = "2024-01-03"


def load(path: Path = DATA) -> pd.DataFrame:
    df = pd.read_csv(path)
    df["cMid"] = 0.5 * (df.cBidPx + df.cAskPx)
    df["pMid"] = 0.5 * (df.pBidPx + df.pAskPx)
    df["cSpr"] = df.cAskPx - df.cBidPx
    df["pSpr"] = df.pAskPx - df.pBidPx
    df["T"] = df.yte
    return df


@dataclass
class Chain:
    """Calls and puts of one underlying at one expiry."""
    ticker: str
    expiry: str
    T: float
    K: np.ndarray
    c_mid: np.ndarray
    p_mid: np.ndarray
    c_spr: np.ndarray
    p_spr: np.ndarray
    vol: np.ndarray          # ORATS smoothed implied volatility (used only to de-Americanise)
    spot: float              # ORATS stock price at the snapshot
    orats_rate: float
    orats_residual: float


def chains(df: pd.DataFrame, ticker: str, tmin: float = 7 / 365, tmax: float = 6.5) -> list[Chain]:
    out = []
    sub = df[df.ticker == ticker]
    for exp, g in sub.groupby("expirDate"):
        T = float(g["T"].iloc[0])
        if not (tmin <= T <= tmax):
            continue
        ok = (g.cBidPx > 0) & (g.pBidPx > 0) & (g.cAskPx > g.cBidPx) & (g.pAskPx > g.pBidPx)
        g = g[ok].sort_values("strike")
        if len(g) < 3:
            continue
        out.append(Chain(ticker, exp, T, g.strike.to_numpy(float), g.cMid.to_numpy(float), g.pMid.to_numpy(float),
                         g.cSpr.to_numpy(float), g.pSpr.to_numpy(float), g.smoothSmvVol.to_numpy(float),
                         float(g.stkPx.iloc[0]), float(g.iRate.iloc[0]), float(g.residualRateData.iloc[0])))
    return sorted(out, key=lambda c: c.T)
