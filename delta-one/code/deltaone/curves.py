"""Discount, forward, dividend and repo (borrow) curves implied by listed options.

1. Discount curve: put-call parity on SPX (European) at each expiry, C - P = DF (F - K), is a linear regression in K
   whose slope is the discount factor (a box spread) and whose intercept is DF F.
2. Index forward and implied dividends: with the discount curve fixed, F(T) from the same parity; the PV of the
   dividends up to T is S0 - DF(T) F(T) once a repo assumption is made (options identify only the net carry).
3. Single stocks (American options): the net carry y(T) = r(T) - ln(F/S)/T is found by inverting a CRR tree on
   C - P near the money ("de-Americanisation"). It is then split into discrete dividends and a borrow fee by a
   parsimonious model: constant amount d paid every 1/f years from an unknown first ex-date, plus a flat fee b.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import brentq, least_squares

from .american import crr_american, crr_american_escrowed
from .market import Chain


# ---------------------------------------------------------------- curve objects
@dataclass
class ZeroCurve:
    """Continuously compounded zero curve; log-linear discount factors between pillars, flat extrapolation."""
    t: np.ndarray
    z: np.ndarray

    def zero(self, T):
        T = np.asarray(T, float)
        return np.interp(T, self.t, self.z)

    def df(self, T):
        T = np.asarray(T, float)
        return np.exp(-self.zero(T) * T)

    def fwd(self, t1, t2):
        """Simple forward rate between t1 and t2 (the projection of a compounded overnight rate)."""
        return (self.df(t1) / self.df(t2) - 1.0) / (t2 - t1)

    def bumped(self, h: float, pillar: int | None = None) -> "ZeroCurve":
        z = self.z.copy()
        if pillar is None:
            z = z + h
        else:
            z[pillar] += h
        return ZeroCurve(self.t.copy(), z)


def nelson_siegel(T, b0, b1, b2, tau):
    x = np.maximum(np.asarray(T, float), 1e-8) / tau
    f = (1 - np.exp(-x)) / x
    return b0 + b1 * f + b2 * (f - np.exp(-x))


# ---------------------------------------------------------------- parity regression
@dataclass
class ParityFit:
    T: float
    df: float
    fwd: float
    n: int
    rmse: float
    se_df: float
    se_fwd: float


def parity_regression(ch: Chain, band: float = 0.08) -> ParityFit:
    """Weighted least squares of C - P = a - b K over near-the-money strikes; b = DF, a = DF F."""
    y = ch.c_mid - ch.p_mid
    k0 = ch.K[np.argmin(np.abs(y))]
    F = k0
    for _ in range(3):
        w_band = max(band, 0.35 * band * 4 * np.sqrt(ch.T))
        m = np.abs(np.log(ch.K / F)) < w_band
        if m.sum() < 4:
            m = np.argsort(np.abs(np.log(ch.K / F)))[:6]
            m = np.isin(np.arange(len(ch.K)), m)
        K, Y = ch.K[m], y[m]
        w = 1.0 / np.maximum(ch.c_spr[m] + ch.p_spr[m], 1e-3) ** 2
        X = np.column_stack([np.ones_like(K), -K])
        W = np.sqrt(w)
        coef, *_ = np.linalg.lstsq(X * W[:, None], Y * W, rcond=None)
        a, b = coef
        F = a / b
    res = Y - X @ coef
    dof = max(len(K) - 2, 1)
    s2 = float(np.sum(w * res ** 2) / dof)
    cov = s2 * np.linalg.inv((X * w[:, None]).T @ X)
    se_b = float(np.sqrt(cov[1, 1]))
    # delta method for F = a / b
    g = np.array([1 / b, -a / b ** 2])
    se_F = float(np.sqrt(g @ cov @ g))
    return ParityFit(ch.T, float(b), float(F), int(len(K)), float(np.sqrt(np.mean(res ** 2))), se_b, se_F)


def forward_given_df(ch: Chain, df: float, F0: float, band: float = 0.06) -> tuple[float, float]:
    """F = K + (C - P)/DF averaged over near-the-money strikes (weights 1/spread^2); returns (F, standard error)."""
    m = np.abs(np.log(ch.K / F0)) < max(band, 0.25 * np.sqrt(ch.T))
    if m.sum() < 3:
        m = np.isin(np.arange(len(ch.K)), np.argsort(np.abs(ch.K - F0))[:5])
    Fk = ch.K[m] + (ch.c_mid[m] - ch.p_mid[m]) / df
    w = 1.0 / np.maximum(ch.c_spr[m] + ch.p_spr[m], 1e-3) ** 2
    F = float(np.sum(w * Fk) / np.sum(w))
    se = float(np.sqrt(np.sum(w * (Fk - F) ** 2) / np.sum(w) / max(m.sum() - 1, 1)))
    return F, se


# ---------------------------------------------------------------- discount curve from SPX
@dataclass
class DiscountStrip:
    fits: list[ParityFit]
    ns_params: np.ndarray
    curve: ZeroCurve
    orats_rate: np.ndarray = field(default=None)


def strip_discount(spx: list[Chain], tmin: float = 0.08) -> DiscountStrip:
    fits = [parity_regression(c) for c in spx]
    T = np.array([f.T for f in fits])
    z = -np.log([f.df for f in fits]) / T
    se_z = np.array([f.se_df / f.df for f in fits]) / T
    keep = T >= tmin                      # below one month a box spread carries too little rate information
    w = 1.0 / np.maximum(se_z[keep], 2e-4)

    def res(p):
        return (nelson_siegel(T[keep], *p) - z[keep]) * w

    p = least_squares(res, x0=[0.045, 0.01, -0.01, 1.0], bounds=([-0.1, -0.2, -0.3, 0.05], [0.2, 0.2, 0.3, 10])).x
    grid = np.concatenate([[0.0], np.geomspace(1 / 365, 7.0, 60)])
    curve = ZeroCurve(grid, nelson_siegel(grid, *p))
    return DiscountStrip(fits, p, curve, np.array([c.orats_rate for c in spx]))


def ois_curve(chs: list[Chain]) -> ZeroCurve:
    """Collateral (risk-free) curve: the rate ORATS attaches to each SPX expiry, read as continuously compounded.

    It stands in for the SOFR OIS curve, which is not in the data set. The SPX box curve sits above it: the
    difference is the cost of financing through the options market (section 2 of the report).
    """
    T = np.array([c.T for c in chs])
    r = np.array([c.orats_rate for c in chs])
    # the ORATS rate is a step function of the expiry bucket: keep the middle of each step as a pillar
    piv_t, piv_r = [], []
    for v in np.unique(r):
        m = r == v
        piv_t.append(float(np.median(T[m])))
        piv_r.append(float(v))
    o = np.argsort(piv_t)
    t, z = np.array(piv_t)[o], np.array(piv_r)[o]
    return ZeroCurve(np.concatenate([[0.0], t]), np.concatenate([[z[0]], z]))


# ---------------------------------------------------------------- index forwards and implied dividends
@dataclass
class IndexCarry:
    T: np.ndarray
    F: np.ndarray
    se_F: np.ndarray
    spot: float
    pv_div: np.ndarray          # S0 - DF F under zero repo spread
    div_yield: np.ndarray       # r(T) - ln(F/S0)/T


def index_carry(chs: list[Chain], disc: ZeroCurve) -> IndexCarry:
    T, F, se = [], [], []
    for c in chs:
        df = float(disc.df(c.T))
        f0 = parity_regression(c).fwd
        f, s = forward_given_df(c, df, f0)
        T.append(c.T); F.append(f); se.append(s)
    T, F, se = map(np.array, (T, F, se))
    P = disc.df(T) * F
    short = T < 0.06
    # spot: present value of the forward extrapolated to T = 0 (no dividend can go ex in the first days)
    S0 = float(np.polyval(np.polyfit(T[short], P[short], 1), 0.0)) if short.sum() >= 2 else float(P[0])
    pv = S0 - P
    q = disc.zero(T) - np.log(F / S0) / T
    return IndexCarry(T, F, se, S0, pv, q)


# ---------------------------------------------------------------- single stocks: de-Americanised carry
@dataclass
class StockCarry:
    ticker: str
    spot: float
    T: np.ndarray
    y_amer: np.ndarray       # net carry from the American tree
    y_euro: np.ndarray       # net carry from European parity (biased by the early-exercise premium)
    F: np.ndarray
    orats_residual: np.ndarray


def implied_carry_american(ch: Chain, r: float, steps: int = 300, nk: int = 3) -> tuple[float, float]:
    S = ch.spot
    Fguess = S * np.exp(r * ch.T)
    idx = np.argsort(np.abs(ch.K - Fguess))[:nk]
    ys_a, ys_e = [], []
    for i in idx:
        K, target, sig = ch.K[i], ch.c_mid[i] - ch.p_mid[i], ch.vol[i]
        if not (sig > 0):
            continue
        # European parity: C - P = S e^{-yT} - K e^{-rT}
        x = (target + K * np.exp(-r * ch.T)) / S
        if x > 0:
            ys_e.append(-np.log(x) / ch.T)

        def g(y):
            c = crr_american(S, K, ch.T, r, y, sig, steps, True)
            p = crr_american(S, K, ch.T, r, y, sig, steps, False)
            return c - p - target
        try:
            ys_a.append(brentq(g, -0.5, 3.0, xtol=1e-7))
        except ValueError:
            pass
    return (float(np.median(ys_a)) if ys_a else np.nan, float(np.median(ys_e)) if ys_e else np.nan)


def stock_carry(chs: list[Chain], disc: ZeroCurve, tmax: float = 2.1, steps: int = 300) -> StockCarry:
    T, ya, ye, res = [], [], [], []
    for c in chs:
        if c.T > tmax:
            continue
        r = float(disc.zero(c.T))
        a, e = implied_carry_american(c, r, steps)
        if np.isfinite(a):
            T.append(c.T); ya.append(a); ye.append(e); res.append(c.orats_residual)
    T, ya, ye, res = map(np.array, (T, ya, ye, res))
    S = chs[0].spot
    F = S * np.exp((disc.zero(T) - ya) * T)
    return StockCarry(chs[0].ticker, S, T, ya, ye, F, res)


# ---------------------------------------------------------------- dividends as an input, implied repo
@dataclass
class DividendSchedule:
    """Cash dividends: the last declared amount held constant, every 1/per_year years from the next ex-date."""
    amount: float = 0.0
    first_ex: float = 0.0        # years from valuation
    per_year: int = 0
    scale: float = 1.0           # multiplier for dividend scenarios (0.5 = a 50 % cut)
    flows: tuple = ()            # explicit (t, D) pairs, used for the index (dividends bootstrapped from options)

    def cashflows(self, tmax: float) -> list[tuple[float, float]]:
        if self.flows:
            return [(t, D * self.scale) for t, D in self.flows if 0 < t <= tmax]
        if self.per_year == 0 or self.amount <= 0:
            return []
        ts = np.arange(self.first_ex, tmax + 1e-12, 1.0 / self.per_year)
        return [(float(t), self.amount * self.scale) for t in ts if t > 0]

    def pv(self, T, disc: ZeroCurve, t0: float = 0.0):
        T = np.atleast_1d(np.asarray(T, float))
        out = np.zeros_like(T)
        for t, D in self.cashflows(float(T.max()) if T.size else 0.0):
            if t > t0:
                out += np.where(T >= t, D * disc.df(t) / disc.df(t0), 0.0)
        return out


def load_dividends(path=None) -> dict[str, DividendSchedule]:
    import pandas as pd
    from .market import DATA, VALUATION_DATE
    path = path or DATA.parent / "dividends_20240103.csv"
    t0 = pd.Timestamp(VALUATION_DATE)
    out = {}
    for _, r in pd.read_csv(path).iterrows():
        if r.per_year > 0:
            out[r.ticker] = DividendSchedule(float(r.amount), (pd.Timestamp(r.next_ex) - t0).days / 365.0, int(r.per_year))
        else:
            out[r.ticker] = DividendSchedule()
    return out


@dataclass
class RepoCurve:
    """Borrow (repo) spread over the discount curve: b(T) is the average fee to T; linear in b(T) T between pillars."""
    t: np.ndarray
    b: np.ndarray

    def avg(self, T):
        T = np.asarray(T, float)
        bt = np.interp(T, self.t, self.b * self.t, left=np.nan)
        return np.where(T <= self.t[0], self.b[0], bt / np.maximum(T, 1e-12))

    def factor(self, T):
        """exp(-int_0^T b): the reduction of the forward due to the borrow fee."""
        T = np.asarray(T, float)
        return np.exp(-self.avg(T) * T)

    def bumped(self, h: float, pillar: int | None = None) -> "RepoCurve":
        b = self.b.copy()
        if pillar is None:
            b = b + h
        else:
            b[pillar] += h
        return RepoCurve(self.t.copy(), b)


@dataclass
class ImpliedRepo:
    ticker: str
    spot: float              # quoted stock price
    spot_adj: float          # relative gap of the parity-implied spot
    T: np.ndarray
    b_raw: np.ndarray        # implied borrow per expiry before the spot correction
    b: np.ndarray            # after the spot correction
    b_euro: np.ndarray       # European parity (no early-exercise correction), after the spot correction
    curve: RepoCurve
    orats_residual: np.ndarray


def _implied_b(ch: Chain, S: float, r: float, divs, steps: int, nk: int = 3) -> tuple[float, float]:
    pvd = sum(D * np.exp(-r * t) for t, D in divs if 0 < t < ch.T)
    F0 = (S - pvd) * np.exp(r * ch.T)
    idx = np.argsort(np.abs(ch.K - F0))[:nk]
    ba, be = [], []
    for i in idx:
        K, target, sig = ch.K[i], ch.c_mid[i] - ch.p_mid[i], ch.vol[i]
        if not (sig > 0):
            continue
        x = (target + K * np.exp(-r * ch.T)) / (S - pvd)
        if x > 0:
            be.append(-np.log(x) / ch.T)

        def g(b):
            c = crr_american_escrowed(S, K, ch.T, r, b, sig, divs, steps, True)
            p = crr_american_escrowed(S, K, ch.T, r, b, sig, divs, steps, False)
            return c - p - target
        try:
            ba.append(brentq(g, -0.5, 3.0, xtol=1e-7))
        except ValueError:
            pass
    return (float(np.median(ba)) if ba else np.nan, float(np.median(be)) if be else np.nan)


def implied_repo(chs: list[Chain], disc: ZeroCurve, divs: DividendSchedule, tmax: float = 2.1, steps: int = 250,
                 spot_window: float = 0.5) -> ImpliedRepo:
    """Borrow fee b(T) implied by American calls and puts near the money, dividends being an input.

    The option quotes and the stock price are not synchronous: a relative spot gap delta moves the implied b by
    about delta / T. A first pass with the quoted spot, then the regression b(T) T = b T - delta on the expiries
    below spot_window gives delta, and the second pass uses the corrected spot.
    """
    S = chs[0].spot
    cf = divs.cashflows(tmax + 0.5)
    sel = [c for c in chs if c.T <= tmax]

    def run(S_):
        out = []
        for c in sel:
            r = float(disc.zero(c.T))
            out.append(_implied_b(c, S_, r, cf, steps))
        return np.array(out)

    T = np.array([c.T for c in sel])
    first = run(S)
    ok = np.isfinite(first[:, 0])
    m = ok & (T <= spot_window)
    if m.sum() >= 3:
        A = np.column_stack([T[m], -np.ones(m.sum())])
        sol, *_ = np.linalg.lstsq(A, first[m, 0] * T[m], rcond=None)
        delta = float(np.clip(sol[1], -0.02, 0.02))
    else:
        delta = 0.0
    second = run(S * (1 + delta))
    ok = np.isfinite(second[:, 0])
    T, b, be = T[ok], second[ok, 0], second[ok, 1]
    # light smoothing: running median of three, then the curve keeps every expiry as a pillar
    bs = b.copy()
    for i in range(1, len(b) - 1):
        bs[i] = np.median(b[i - 1:i + 2])
    return ImpliedRepo(chs[0].ticker, S, delta, T, first[ok, 0], b, be, RepoCurve(T, bs),
                       np.array([c.orats_residual for c in sel])[ok])


# ---------------------------------------------------------------- dividend / borrow decomposition (market only)
@dataclass
class DivBorrowFit:
    ticker: str
    freq: int                # dividends per year (0 = none)
    amount: float            # cash amount per dividend
    first_ex: float          # first ex-date (years from valuation)
    borrow: float            # flat borrow fee (continuously compounded), relative to the discount curve
    rmse_bp: float           # fit error on the net carry, in basis points
    bic: float
    spot_adj: float = 0.0    # relative gap between the parity-implied spot and the quoted stock price

    def ex_dates(self, tmax: float) -> np.ndarray:
        if self.freq == 0 or self.amount <= 0:
            return np.array([])
        return np.arange(self.first_ex, tmax + 1e-12, 1.0 / self.freq)

    def pv_div(self, T, disc: ZeroCurve):
        T = np.atleast_1d(np.asarray(T, float))
        out = np.zeros_like(T)
        for t in self.ex_dates(float(T.max()) if T.size else 0.0):
            out += np.where(T >= t, self.amount * disc.df(t), 0.0)
        return out

    @property
    def spot_factor(self) -> float:
        return 1.0 + self.spot_adj

    def forward(self, S, T, disc: ZeroCurve):
        """Forward of the stock quoted at S: (S' - PV dividends) / DF e^{-b T}, with S' the parity-implied spot."""
        T = np.asarray(T, float)
        return (S * self.spot_factor - self.pv_div(T, disc)) / disc.df(T) * np.exp(-self.borrow * T)


def fit_div_borrow(sc: StockCarry, disc: ZeroCurve, freqs=(0, 4, 12), spot_prior: float = 10e-4,
                   tmax: float = 1.1) -> DivBorrowFit:
    """Least squares on the net carry y(T)T = -ln(DF F / S).

    Parameters: relative spot gap delta (the option quotes and the stock price are not synchronous: an error of
    delta on the spot moves the carry by delta/T, visible at short maturities), dividend amount d >= 0, flat borrow
    b, first ex-date on a daily grid. The frequency (none, quarterly, monthly) is chosen by BIC.
    A dividend going ex tomorrow and a spot gap are the same thing for the forwards, so delta gets a Gaussian prior
    of width spot_prior (10 bp: the asynchrony of a close-to-close snapshot). Maturities beyond tmax are left out:
    there the continuous-yield tree misprices the early exercise around discrete dividends.
    """
    keep = sc.T <= tmax
    T, S = sc.T[keep], sc.spot
    target = -np.log(disc.df(T) * sc.F[keep] / S)   # = y(T) T
    w = 1.0 / np.maximum(T, 0.02)                    # equal weight per unit of carry rate
    best = None
    n = len(T)
    for f in freqs:
        phases = [0.0] if f == 0 else np.arange(1, int(365 / f) + 1) / 365.0
        for ph in phases:
            def model(p):
                dl, d, b = p
                fit = DivBorrowFit(sc.ticker, f, d, ph, b, 0, 0, dl)
                return -np.log((S * (1 + dl) - fit.pv_div(T, disc)) / S) + b * T

            def res(p):
                # prior on delta, scaled as one more observation with a 20 bp carry noise
                return np.append((model(p) - target) * w, p[0] / spot_prior * 20e-4)
            if f == 0:
                p = least_squares(lambda q: res([q[0], 0.0, q[1]]), x0=[0.0, 0.0]).x
                p = np.array([p[0], 0.0, p[1]])
            else:
                p = least_squares(res, x0=[0.0, 0.005 * S, 0.0], bounds=([-0.05, 0.0, -0.5], [0.05, 0.2 * S, 3.0])).x
            sse = float(np.sum(res(p) ** 2))
            k = 2 if f == 0 else 4
            bic = n * np.log(max(sse, 1e-300) / n) + k * np.log(n)
            rm = float(np.sqrt(np.mean(((model(p) - target) / T) ** 2)) * 1e4)
            cand = DivBorrowFit(sc.ticker, f, float(p[1]), float(ph), float(p[2]), rm, float(bic), float(p[0]))
            if best is None or cand.bic < best.bic:
                best = cand
    return best
