"""Delta One products under deterministic rates, repo and cash dividends.

Notation (all times in years from the valuation date):
  P(t)   discount factor of the collateral (OIS) curve: discounting and projection of the funding leg,
  Pf(t)  financing factor of the stock, DF_box(t) exp(int_0^t b): the stock forward grows at its repo rate,
  F(t)   = (S - sum_{t_j <= t} D_j Pf(t_j)) / Pf(t), the forward (equal to the futures price: rates are deterministic).

Equity total return swap with notional reset, period (a, e], quantity q:
  equity leg  q (S_e - S_a) + alpha q sum_{a < t_j <= e} D_j                       paid at e
  funding leg q S_a (L(a, e) + s) delta(a, e),  L the compounded overnight rate      paid at e
Their present values (section 3 of the report):
  PV[S_e at e] = P(e) F(e),   PV[S_a at e] = P(e) F(a),   PV[S_a L delta at e] = F(a) (P(a) - P(e)).
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np
from scipy.optimize import brentq

from .curves import DividendSchedule, RepoCurve, ZeroCurve


@dataclass
class EquityMarket:
    name: str
    spot: float
    ois: ZeroCurve           # collateral curve: discounting and funding projection
    box: ZeroCurve           # financing curve implied by SPX box spreads
    repo: RepoCurve          # borrow fee b(T) over the box curve
    divs: DividendSchedule

    def pf(self, t):
        t = np.asarray(t, float)
        return self.box.df(t) * np.exp(self.repo.avg(t) * t)

    def repo_rate(self, t):
        """Average repo (financing) rate of the stock to t: the rate at which its forward grows."""
        t = np.maximum(np.asarray(t, float), 1e-8)
        return -np.log(self.pf(t)) / t

    def repo_spread(self, t):
        """Implied repo rate over the collateral (OIS) rate, average to t."""
        return self.repo_rate(t) - self.ois.zero(np.maximum(np.asarray(t, float), 1e-8))

    def div_cashflows(self, tmax):
        return self.divs.cashflows(tmax)

    def forward(self, t):
        t = np.atleast_1d(np.asarray(t, float))
        pvd = np.zeros_like(t)
        for tj, D in self.div_cashflows(float(t.max())):
            pvd += np.where(t >= tj, D * self.pf(tj), 0.0)
        return (self.spot - pvd) / self.pf(t)

    # bumps used by the risk module
    def with_(self, **kw) -> "EquityMarket":
        return replace(self, **kw)


# ---------------------------------------------------------------- futures
def futures_price(m: EquityMarket, T: float) -> float:
    """With deterministic rates the futures price equals the forward."""
    return float(m.forward(T)[0])


def implied_repo_from_futures(m: EquityMarket, T: float, fut: float) -> float:
    """Average repo rate R (continuously compounded) such that (S - sum D_j e^{-R t_j}) e^{R T} equals the futures price."""
    cf = [(t, D) for t, D in m.div_cashflows(T) if t <= T]

    def g(R):
        return (m.spot - sum(D * np.exp(-R * t) for t, D in cf)) * np.exp(R * T) - fut
    return brentq(g, -0.5, 1.0)


# ---------------------------------------------------------------- total return swap
@dataclass
class TRS:
    """Equity TRS from the side that receives the total return and pays funding + spread.

    maturity, freq: resets every 1/freq years from the start date; elapsed: time since the start (seasoned trade).
    fixing: price of the last reset (needed when elapsed > 0); accrued_rate: realised overnight rate since that reset.
    """
    quantity: float
    maturity: float
    freq: int = 4
    spread: float = 0.0
    div_pass: float = 1.0
    elapsed: float = 0.0
    fixing: float | None = None
    accrued_rate: float | None = None
    reset: bool = True        # False: bullet TRS, one equity payment at maturity and funding on the initial notional

    def periods(self):
        n = int(round(self.maturity * self.freq))
        ts = np.arange(n + 1) / self.freq
        out = []
        for a, e in zip(ts[:-1], ts[1:]):
            if e - self.elapsed > 1e-10:
                out.append((a - self.elapsed, e - self.elapsed, e - a))
        return out


@dataclass
class TRSValue:
    pv: float
    equity: float
    funding: float
    spread_leg: float
    annuity: float            # PV of 1 unit of spread (per unit of rate), so dPV/ds = -annuity
    par_spread: float
    cashflows: list = field(default_factory=list)


def price_trs(m: EquityMarket, x: TRS) -> TRSValue:
    if not x.reset:
        return _price_bullet(m, x)
    P = m.ois.df
    eq = fu = an = 0.0
    rows = []
    cf = m.div_cashflows(x.maturity + 1.0)
    for a, e, delta in x.periods():
        Pe = float(P(e))
        Fe = float(m.forward(e)[0])
        if a <= 0:  # current period: start price fixed, funding partly realised
            Sa = x.fixing if x.fixing is not None else m.spot
            g_known = np.exp((x.accrued_rate if x.accrued_rate is not None else float(m.ois.zero(1e-6))) * (-a))
            e_leg = Pe * Fe - Pe * Sa
            f_leg = Sa * (g_known - Pe)
            a_leg = Sa * delta * Pe
            Fa_show = Sa
        else:
            Pa = float(P(a))
            Fa = float(m.forward(a)[0])
            e_leg = Pe * Fe - Pe * Fa
            f_leg = Fa * (Pa - Pe)
            a_leg = Fa * delta * Pe
            Fa_show = Fa
        dv = sum(D for t, D in cf if max(a, 0.0) < t <= e)
        e_leg += x.div_pass * dv * Pe
        eq += e_leg
        fu += f_leg
        an += a_leg
        rows.append(dict(start=a, end=e, P=Pe, F_start=Fa_show, F_end=Fe, dividends=dv,
                         equity_pv=x.quantity * e_leg, funding_pv=-x.quantity * f_leg,
                         spread_pv=-x.quantity * x.spread * a_leg,
                         fwd_rate=float((P(max(a, 0)) / Pe - 1) / (e - max(a, 0))) if e > max(a, 0) else np.nan))
    q = x.quantity
    pv = q * (eq - fu - x.spread * an)
    par = (eq - fu) / an if an else np.nan
    return TRSValue(pv, q * eq, -q * fu, -q * x.spread * an, q * an, par, rows)


def _price_bullet(m: EquityMarket, x: TRS) -> TRSValue:
    """No reset: equity leg q (S_T - S_0) + dividends at maturity, funding on the fixed notional q S_0 each period."""
    P = m.ois.df
    S0 = x.fixing if x.fixing is not None else m.spot
    T = x.maturity - x.elapsed
    PT = float(P(T))
    cf = m.div_cashflows(x.maturity + 1.0)
    dv = sum(D for t, D in cf if 0 < t <= T)
    eq = PT * (float(m.forward(T)[0]) - S0) + x.div_pass * dv * PT
    fu = an = 0.0
    rows = []
    for a, e, delta in x.periods():
        Pe = float(P(e))
        if a <= 0:
            g = np.exp((x.accrued_rate if x.accrued_rate is not None else float(m.ois.zero(1e-6))) * (-a))
            f_leg = S0 * (g - Pe)
        else:
            f_leg = S0 * (float(P(a)) - Pe)
        fu += f_leg
        an += S0 * delta * Pe
        rows.append(dict(start=a, end=e, P=Pe, funding_pv=-x.quantity * f_leg, spread_pv=-x.quantity * x.spread * S0 * delta * Pe))
    q = x.quantity
    return TRSValue(q * (eq - fu - x.spread * an), q * eq, -q * fu, -q * x.spread * an, q * an, (eq - fu) / an, rows)


def par_spread(m: EquityMarket, maturity: float, freq: int = 4, div_pass: float = 1.0) -> float:
    return price_trs(m, TRS(1.0, maturity, freq, 0.0, div_pass)).par_spread


def par_spread_approx(m: EquityMarket, maturity: float, div_pass: float = 1.0) -> float:
    """First-order formula: s* ~ (repo rate - OIS rate) - (1 - alpha) dividend yield (section 3 of the report)."""
    T = maturity
    yld = sum(D for t, D in m.div_cashflows(T) if t <= T) / m.spot / T
    return float(m.repo_spread(T)) - (1 - div_pass) * yld


# ---------------------------------------------------------------- basket swap
@dataclass
class Basket:
    names: list[EquityMarket]
    quantities: np.ndarray

    @staticmethod
    def from_weights(names, weights, notional):
        w = np.asarray(weights, float)
        w = w / w.sum()
        q = w * notional / np.array([n.spot for n in names])
        return Basket(names, q)

    @property
    def value(self):
        return float(sum(q * n.spot for q, n in zip(self.quantities, self.names)))


def price_basket_trs(b: Basket, maturity: float, freq: int = 4, spread: float = 0.0, div_pass: float = 1.0):
    """Fixed-quantity basket: a sum of single-name legs sharing one spread; par spread = PV-weighted average."""
    parts = [price_trs(n, TRS(q, maturity, freq, spread, div_pass)) for n, q in zip(b.names, b.quantities)]
    pv = sum(p.pv for p in parts)
    ann = sum(p.annuity for p in parts)
    par = sum(p.par_spread * p.annuity for p in parts) / ann
    return pv, par, parts
