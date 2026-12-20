"""Cox-Ross-Rubinstein trees for American options.

crr_american            continuous net carry y (dividend yield + borrow fee)
crr_american_escrowed   discrete cash dividends (escrowed-dividend model) and a borrow fee b
"""
from __future__ import annotations

import numpy as np


def crr_american(S: float, K: float, T: float, r: float, y: float, sigma: float, n: int = 300, call: bool = True) -> float:
    dt = T / n
    u = np.exp(sigma * np.sqrt(dt))
    d = 1.0 / u
    disc = np.exp(-r * dt)
    p = (np.exp((r - y) * dt) - d) / (u - d)
    p = min(max(p, 0.0), 1.0)
    j = np.arange(n + 1)
    ST = S * u ** (n - j) * d ** j
    V = np.maximum(ST - K, 0.0) if call else np.maximum(K - ST, 0.0)
    for i in range(n - 1, -1, -1):
        ST = ST[: i + 1] / u
        cont = disc * (p * V[: i + 1] + (1 - p) * V[1: i + 2])
        V = np.maximum(cont, ST - K if call else K - ST)
    return float(V[0])


def crr_american_escrowed(S: float, K: float, T: float, r: float, b: float, sigma: float, divs, n: int = 300,
                          call: bool = True) -> float:
    """American option on a stock paying cash dividends divs = [(t_j, D_j)] and lent at a fee b.

    The tree is built on X = S - PV(dividends before T), which grows at r - b; at time t the stock is
    X_t + PV_t(dividends in (t, T)). The volatility of X is scaled by S/X0 so that the at-the-money volatility of the
    stock is preserved.
    """
    divs = [(t, D) for t, D in divs if 0 < t < T]
    pv = sum(D * np.exp(-r * t) for t, D in divs)
    X0 = S - pv
    sx = sigma * S / X0
    dt = T / n
    u = np.exp(sx * np.sqrt(dt))
    d = 1.0 / u
    disc = np.exp(-r * dt)
    p = (np.exp((r - b) * dt) - d) / (u - d)
    p = min(max(p, 0.0), 1.0)

    def pv_after(t):
        return sum(D * np.exp(-r * (tj - t)) for tj, D in divs if tj > t + 1e-12)

    j = np.arange(n + 1)
    X = X0 * u ** (n - j) * d ** j
    V = np.maximum(X - K, 0.0) if call else np.maximum(K - X, 0.0)
    for i in range(n - 1, -1, -1):
        X = X[: i + 1] / u
        St = X + pv_after(i * dt)
        cont = disc * (p * V[: i + 1] + (1 - p) * V[1: i + 2])
        V = np.maximum(cont, St - K if call else K - St)
    return float(V[0])
