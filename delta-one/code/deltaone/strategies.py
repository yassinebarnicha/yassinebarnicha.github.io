"""TRS par spread as a function of the hedging strategy, dividend taxes and a transaction tax
(after S. Gabrielli, A. Pallavicini and S. Scoleri, "Funding adjustments in equity linear products", Risk, July 2020).

Constant-notional TRS (unit notional, the quantity of shares is reset at each fixing so that the notional stays 1):
the bank pays the performance S_i / S_{i-1} - 1 and the dividends net of the contractual tax rho_T, and receives the
floating rate L plus the spread K. All curves are deterministic; the TRS is collateralised at the OIS rate c, so it
is discounted on y = c. The hedge decides the rate at which the stock is carried:
  buy and hold (BH):        the stock is bought with treasury money,      z_BH = f,   dividend tax rho_I
  stock lending (SL):       the stock is lent against (1 + alpha) S cash collateral paying c, for a fee l,
                            z_SL = -alpha f + (1 + alpha) c - l,           a fraction rho_B of dividends is lost
  blend with weight w:      z = w z_SL + (1 - w) z_BH,  rho = w rho_B + (1 - w) rho_I              (GPS (16))
Par spread (GPS (17)), x_i the accrual of period i:
  K = [ sum_i x_i P(T_i; y) Z(T_i) - sum_i x_i P(T_i; y) L(T_i) + Q ] / sum_i x_i P(T_i; y),
  Z(T_i) = (P(T_{i-1}; z) / P(T_i; z) - 1) / x_i,
  Q = sum_{i,k} P(t_k; y) E[D_k / S_{T_{i-1}}] (1 - rho_T - (1 - rho) P(T_i; y - z) / P(t_k; y - z))
      + tau (1 + sum_{i=1}^{n-1} Put(T_{i-1}, T_i)),
with Put the forward-starting at-the-money put on the period's performance (Black), the price of the shares bought
at each reset to keep the notional constant, on which the tax tau is paid.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.stats import norm

from .products import EquityMarket


@dataclass
class Strategy:
    w: float = 0.0             # weight of stock lending / borrowing (0 = buy and hold)
    f_spread: float = 0.004    # treasury funding f over the OIS rate c
    haircut: float = 0.05      # alpha: over-collateralisation of the stock loan
    fee: float = 0.0           # l: lending fee earned by the stock lender
    rho_B: float = 0.0         # dividend fraction lost in the stock loan
    rho_I: float = 0.15        # dividend tax of the investor (buy and hold)
    rho_T: float = 0.0         # dividend fraction kept by the TRS payer by contract
    tau: float = 0.001         # transaction tax on share purchases
    sigma: float = 0.25        # Black volatility for E[1/S] and the forward-starting puts


def _rates(m: EquityMarket, s: Strategy):
    c = lambda t: float(m.ois.zero(max(t, 1e-8)))
    z_bh = lambda t: c(t) + s.f_spread
    z_sl = lambda t: -s.haircut * (c(t) + s.f_spread) + (1 + s.haircut) * c(t) - s.fee
    z = lambda t: s.w * z_sl(t) + (1 - s.w) * z_bh(t)
    rho = s.w * s.rho_B + (1 - s.w) * s.rho_I
    return c, z, rho


def par_spread(m: EquityMarket, T: float, freq: int, s: Strategy, detail: bool = False):
    c, z, rho = _rates(m, s)
    Py = lambda t: np.exp(-c(t) * t)
    Pz = lambda t: np.exp(-z(t) * t)
    n = int(round(T * freq))
    ts = np.arange(n + 1) / freq
    ann = carry = flt = 0.0
    for i in range(1, n + 1):
        a, e = ts[i - 1], ts[i]
        x = e - a
        ann += x * Py(e)
        carry += Py(e) * (Pz(a) / Pz(e) - 1)
        flt += Py(e) * (Py(a) / Py(e) - 1)                 # floating leg projected on the OIS curve
    divq = 0.0
    for tk, D in m.div_cashflows(T):
        i = int(np.searchsorted(ts, tk, side="left"))      # period (T_{i-1}, T_i] containing tk
        a, e = ts[i - 1], ts[i]
        Fa = m.spot if a <= 0 else float(m.forward(a)[0])
        e_inv = (1.0 / Fa) * np.exp(s.sigma ** 2 * a)       # E[1/S_a] under Black
        roll = Py(e) / Pz(e) / (Py(tk) / Pz(tk))             # P(T_i; y - z) / P(t_k; y - z)
        divq += Py(tk) * D * e_inv * (1 - s.rho_T - (1 - rho) * roll)
    puts = 0.0
    for i in range(2, n + 1):                              # resets at T_1 ... T_{n-1}
        a, e = ts[i - 1], ts[i]
        g = float(m.forward(e)[0] / m.forward(a)[0])
        v = s.sigma * np.sqrt(e - a)
        d1 = (np.log(g) + 0.5 * v * v) / v
        puts += Py(e) * (norm.cdf(-(d1 - v)) - g * norm.cdf(-d1))
    tobin = s.tau * (1 + puts)
    K = (carry - flt + divq + tobin) / ann
    if detail:
        return dict(K=K, carry=(carry - flt) / ann, dividends=divq / ann, tobin=tobin / ann, rho=rho)
    return K
