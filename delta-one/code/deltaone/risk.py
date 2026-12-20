"""Sensitivities and scenarios of Delta One trades by bump and revalue.

Every bump moves one market input and reprices; the trade's fixings (last reset price, realised funding) stay put,
which is what makes the delta of a reset TRS close to its quantity between two resets.
"""
from __future__ import annotations

from dataclasses import replace

import numpy as np

from .products import TRS, EquityMarket, price_trs

BP = 1e-4


def _pv(m: EquityMarket, x: TRS) -> float:
    return price_trs(m, x).pv


def seasoned(m: EquityMarket, x: TRS) -> TRS:
    """Fix the start price at today's spot if none is given, so that spot bumps act on an existing trade."""
    if x.fixing is None:
        return replace(x, fixing=m.spot)
    return x


def greeks(m: EquityMarket, x: TRS) -> dict:
    x = seasoned(m, x)
    v0 = _pv(m, x)
    h = 0.01 * m.spot
    up, dn = _pv(m.with_(spot=m.spot + h), x), _pv(m.with_(spot=m.spot - h), x)
    out = dict(pv=v0,
               delta_shares=(up - dn) / (2 * h),
               cash_delta_1pct=(up - dn) / 2,
               gamma_1pct=(up - 2 * v0 + dn),
               repo_01=_pv(m.with_(repo=m.repo.bumped(BP)), x) - v0,
               ois_01=_pv(m.with_(ois=m.ois.bumped(BP)), x) - v0,
               box_01=_pv(m.with_(box=m.box.bumped(BP)), x) - v0,
               spread_01=-price_trs(m, x).annuity * BP,
               div_1pct=_pv(m.with_(divs=replace(m.divs, scale=1.01)), x) - v0)
    return out


def repo_buckets(m: EquityMarket, x: TRS) -> list[tuple[float, float]]:
    x = seasoned(m, x)
    v0 = _pv(m, x)
    return [(float(t), _pv(m.with_(repo=m.repo.bumped(BP, i)), x) - v0) for i, t in enumerate(m.repo.t)]


def ois_buckets(m: EquityMarket, x: TRS) -> list[tuple[float, float]]:
    x = seasoned(m, x)
    v0 = _pv(m, x)
    return [(float(t), _pv(m.with_(ois=m.ois.bumped(BP, i)), x) - v0) for i, t in enumerate(m.ois.t)]


def dividend_buckets(m: EquityMarket, x: TRS) -> list[tuple[float, float]]:
    """PV change for +1 % on each future dividend, one at a time."""
    x = seasoned(m, x)
    v0 = _pv(m, x)
    out = []
    for j, (t, D) in enumerate(m.div_cashflows(x.maturity)):
        def cfs(tmax, _j=j, _base=m.divs):
            c = _base.cashflows(tmax)
            return [(tt, d * (1.01 if k == _j else 1.0)) for k, (tt, d) in enumerate(c)]
        mm = m.with_()
        mm.div_cashflows = cfs
        out.append((t, _pv(mm, x) - v0))
    return out


SCENARIOS = {
    "spot -20%": dict(spot=0.8),
    "spot +10%": dict(spot=1.1),
    "dividends -50%": dict(div=0.5),
    "repo special +300bp": dict(repo=0.03),
    "repo +25bp (GC widening)": dict(repo=0.0025),
    "rates +100bp": dict(ois=0.01, box=0.01),
    "funding basis +25bp (OIS)": dict(ois=0.0025),
    "crash: spot -20%, dividends -50%, repo +300bp": dict(spot=0.8, div=0.5, repo=0.03),
}


def scenario(m: EquityMarket, x: TRS, s: dict) -> float:
    x = seasoned(m, x)
    mm = m
    if "spot" in s:
        mm = mm.with_(spot=mm.spot * s["spot"])
    if "div" in s:
        mm = mm.with_(divs=replace(mm.divs, scale=s["div"]))
    if "repo" in s:
        mm = mm.with_(repo=mm.repo.bumped(s["repo"]))
    if "ois" in s:
        mm = mm.with_(ois=mm.ois.bumped(s["ois"]))
    if "box" in s:
        mm = mm.with_(box=mm.box.bumped(s["box"]))
    return _pv(mm, x) - _pv(m, x)


def scenario_table(m: EquityMarket, x: TRS) -> dict[str, float]:
    return {k: scenario(m, x, v) for k, v in SCENARIOS.items()}
