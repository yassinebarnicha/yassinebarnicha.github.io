"""Cancellable equity TRS: a reset TRS that one side may terminate at par on any reset date.

With deterministic curves the right is worthless: the remaining swap is worth S_k (s* - s) x annuity, and s* never
moves. Its value comes from a stochastic borrow fee. Here the stock's fee over the box curve is
    b_t = b_GC + X_t,   dX = kappa (theta - X) dt + sigma sqrt(X) dW  (+ jumps J ~ Exp(mean mu_J) at rate lam),
independent of the stock's own Brownian motion (X is the "specialness").

Per unit of stock at a reset a (next reset e = a + delta), the period is worth to the total-return receiver
    S_a h(X_a),   h(x) = c(a, e) A(delta, x) - 1 - s delta P(a, e),   c = P_ois(a,e)/P_box(a,e) e^{-b_GC delta},
with A(tau, x) = E[exp(-int_0^tau X)] the CIR bond price. The remaining swap at reset k is S_k U_k(X_k) with
    U_k(x) = h_k(x) + c_k E[exp(-int_{t_k}^{t_{k+1}} X) U_{k+1}(X_{k+1}) | X_k = x],
and a cancellation right turns U_k into max(U_k, 0) (receiver holds it) or min(U_k, 0) (payer holds it), k >= 1.
Three solvers: closed form (no right), Crank-Nicolson PDE in x (no jumps), Longstaff-Schwartz Monte Carlo.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.sparse import diags
from scipy.sparse.linalg import splu


@dataclass
class CIR:
    x0: float
    kappa: float
    theta: float
    sigma: float
    lam: float = 0.0      # jump intensity (per year)
    mu_j: float = 0.0     # mean jump size

    def A(self, tau, x):
        """E[exp(-int_0^tau X) | X_0 = x] without jumps (closed form)."""
        tau = np.asarray(tau, float)
        k, th, s = self.kappa, self.theta, self.sigma
        g = np.sqrt(k * k + 2 * s * s)
        e = np.exp(g * tau)
        den = (g + k) * (e - 1) + 2 * g
        a = (2 * g * np.exp((k + g) * tau / 2) / den) ** (2 * k * th / (s * s))
        b = 2 * (e - 1) / den
        return a * np.exp(-b * np.asarray(x, float))

    def avg_fee(self, T):
        """Average specialness to T as priced in the forward: -ln A(T, x0) / T."""
        T = np.asarray(T, float)
        return -np.log(self.A(T, self.x0)) / T


def fit_cir(T, b_avg, b_gc, sigma, x0_bounds=(0.0, 5.0)):
    """x0, kappa, theta so that -ln A(T, x0)/T matches the stock's implied fee over GC, sigma being given."""
    T = np.asarray(T, float)
    y = np.maximum(np.asarray(b_avg, float) - b_gc, 0.0)

    def res(p):
        c = CIR(p[0], p[1], p[2], sigma)
        return c.avg_fee(T) - y
    p = least_squares(res, x0=[max(y[0], 1e-3), 2.0, max(np.mean(y), 1e-3)],
                      bounds=([x0_bounds[0], 0.05, 0.0], [x0_bounds[1], 20.0, 5.0])).x
    return CIR(p[0], p[1], p[2], sigma), float(np.sqrt(np.mean(res(p) ** 2)))


@dataclass
class CancellableTRS:
    maturity: float
    freq: int
    spread: float
    holder: str | None = "receiver"    # 'receiver', 'payer' or None (plain swap)
    b_gc: float = 0.0
    ois: object = None                 # ZeroCurve
    box: object = None                 # ZeroCurve

    @property
    def n(self):
        return int(round(self.maturity * self.freq))

    @property
    def delta(self):
        return 1.0 / self.freq

    def coeffs(self):
        """c_k and the funding constant 1 + s delta P(a, e) of each period."""
        t = np.arange(self.n + 1) * self.delta
        Po = self.ois.df(t)
        Pb = self.box.df(t)
        po = Po[1:] / Po[:-1]
        pb = Pb[1:] / Pb[:-1]
        c = po / pb * np.exp(-self.b_gc * self.delta)
        f = 1.0 + self.spread * self.delta * po
        ann = self.delta * po            # spread annuity of each period, per unit of S_a
        return t, c, f, ann

    def exercise(self, u):
        if self.holder == "receiver":
            return np.maximum(u, 0.0)
        if self.holder == "payer":
            return np.minimum(u, 0.0)
        return u


# ---------------------------------------------------------------- closed form (no cancellation, no jumps)
def value_closed(x: CancellableTRS, m: CIR) -> float:
    t, c, f, _ = x.coeffs()
    out, pref = 0.0, 1.0
    for k in range(x.n):
        # E[ e^{-int_0^{t_k} X} h_k(X_{t_k}) ] = c_k A(t_k + delta, x0) - f_k A(t_k, x0) (tower property)
        out += pref * (c[k] * m.A(t[k] + x.delta, m.x0) - f[k] * m.A(t[k], m.x0))
        pref *= c[k]
    return float(out)


# ---------------------------------------------------------------- PDE (Crank-Nicolson in x)
def value_pde(x: CancellableTRS, m: CIR, nx: int = 400, xmax: float | None = None, nt_per_period: int = 50):
    if xmax is None:
        xmax = max(5 * m.theta, 5 * m.x0, m.theta + 6 * m.sigma * np.sqrt(max(m.theta, 0.05)), 0.5)
    xs = np.linspace(0.0, xmax, nx + 1)
    h = xs[1] - xs[0]
    t, c, f, _ = x.coeffs()
    dt = x.delta / nt_per_period
    # generator L u = kappa (theta - x) u' + sigma^2 x u''/2 - x u, central differences, upwind at x = 0
    drift = m.kappa * (m.theta - xs)
    diff = 0.5 * m.sigma ** 2 * xs
    lo = diff / h ** 2 - drift / (2 * h)
    di = -2 * diff / h ** 2 - xs
    up = diff / h ** 2 + drift / (2 * h)
    lo, di, up = lo.copy(), di.copy(), up.copy()
    # x = 0: the diffusion vanishes; forward difference for the drift (kappa theta >= 0 points inwards)
    di[0] = -m.kappa * m.theta / h
    up[0] = m.kappa * m.theta / h
    # x = xmax: u'' = 0, one-sided drift
    lo[-1] = -drift[-1] / h if drift[-1] < 0 else 0.0
    di[-1] = (drift[-1] / h if drift[-1] < 0 else 0.0) - xs[-1]
    up[-1] = 0.0
    L = diags([lo[1:], di, up[:-1]], [-1, 0, 1], format="csc")
    I = diags([np.ones(nx + 1)], [0], format="csc")
    A_cn = splu((I - 0.5 * dt * L).tocsc())
    B_cn = (I + 0.5 * dt * L).tocsr()
    # Rannacher start: after an exercise date, the first step is replaced by two implicit-Euler half steps, which
    # damp the kink of max(u, 0) that Crank-Nicolson would otherwise propagate as oscillations
    A_ie = splu((I - 0.5 * dt * L).tocsc())

    def h_k(k):
        return c[k] * m.A(x.delta, xs) - f[k]

    U = np.zeros_like(xs)          # value after the last reset
    for k in range(x.n - 1, -1, -1):
        # continuation: discount U_{k+1} with the killing rate over one period, then multiply by c_k
        v = U.copy()
        kink = x.holder is not None and k + 1 <= x.n - 1
        for j in range(nt_per_period):
            if j == 0 and kink:
                v = A_ie.solve(A_ie.solve(v))
            else:
                v = A_cn.solve(B_cn @ v)
        U = h_k(k) + c[k] * v
        if k >= 1:
            U = x.exercise(U)
    return float(np.interp(m.x0, xs, U)), xs, U


# ---------------------------------------------------------------- Longstaff-Schwartz Monte Carlo
def simulate_cir(m: CIR, n_paths: int, times: np.ndarray, steps_per_period: int, rng: np.random.Generator):
    """Full-truncation Euler with jumps; returns X at the reset dates and int X over each period (trapezoid)."""
    n_per = len(times) - 1
    X = np.full(n_paths, m.x0)
    Xr = np.empty((n_per + 1, n_paths))
    I = np.zeros((n_per, n_paths))
    Xr[0] = X
    for k in range(n_per):
        dt = (times[k + 1] - times[k]) / steps_per_period
        acc = np.zeros(n_paths)
        for _ in range(steps_per_period):
            Xp = np.maximum(X, 0.0)
            z = rng.standard_normal(n_paths)
            Xn = X + m.kappa * (m.theta - Xp) * dt + m.sigma * np.sqrt(Xp * dt) * z
            if m.lam > 0:
                nj = rng.poisson(m.lam * dt, n_paths)
                jumps = np.where(nj > 0, rng.gamma(np.maximum(nj, 1), m.mu_j), 0.0)
                Xn = Xn + jumps
            acc += 0.5 * (np.maximum(X, 0) + np.maximum(Xn, 0)) * dt
            X = Xn
        I[k] = acc
        Xr[k + 1] = np.maximum(X, 0.0)
    return Xr, I


def value_lsmc(x: CancellableTRS, m: CIR, n_paths: int = 100_000, steps_per_period: int = 25, seed: int = 7,
               degree: int = 3, return_paths: bool = False):
    """Longstaff-Schwartz: regress the realised discounted continuation on polynomials of X_k (k = n-1 ... 1).

    The period values h_k are exact (closed form in X_k); only the exercise decision uses the regression, and the
    estimate is computed on paths independent of those that fitted it (no look-ahead bias).
    """
    t, c, f, _ = x.coeffs()
    rng = np.random.default_rng(seed)

    def run(npaths, betas=None):
        Xr, I = simulate_cir(m, npaths, t, steps_per_period, rng)
        if m.lam > 0:
            # with jumps there is no closed form for A: price the period by its realised killing factor
            hk = [c[k] * np.exp(-I[k]) - f[k] for k in range(x.n)]
        else:
            hk = [c[k] * m.A(x.delta, Xr[k]) - f[k] for k in range(x.n)]
        V = np.zeros(npaths)        # realised value from k+1 on, seen at t_{k+1}, per unit of S_{k+1}
        fitted = []
        for k in range(x.n - 1, -1, -1):
            cont = c[k] * np.exp(-I[k]) * V           # discounted to t_k, per unit of S_k
            if k >= 1 and x.holder:
                B = np.vander(Xr[k] / max(m.theta, 1e-3), degree + 1)
                if betas is None:
                    beta, *_ = np.linalg.lstsq(B, hk[k] + cont, rcond=None)
                    fitted.append(beta)
                else:
                    beta = betas[x.n - 1 - k]
                est = B @ beta
                keep = est > 0 if x.holder == "receiver" else est < 0
                V = np.where(keep, hk[k] + cont, 0.0)
            else:
                V = hk[k] + cont
        return V, fitted

    _, betas = run(max(n_paths // 4, 10_000))
    V, _ = run(n_paths, betas)
    return float(V.mean()), float(V.std(ddof=1) / np.sqrt(n_paths))


# ---------------------------------------------------------------- fair spreads
def fair_spread(x: CancellableTRS, m: CIR, method: str = "pde", **kw) -> float:
    def g(s):
        y = CancellableTRS(x.maturity, x.freq, s, x.holder, x.b_gc, x.ois, x.box)
        if method == "closed":
            return value_closed(y, m)
        if method == "pde":
            return value_pde(y, m, **kw)[0]
        return value_lsmc(y, m, **kw)[0]
    return brentq(g, -3.0, 3.0, xtol=1e-9)


def annuity(x: CancellableTRS, m: CIR) -> float:
    """dU_0/ds for the plain swap (per unit of S_0): converts a value into a running spread."""
    t, c, _, ann = x.coeffs()
    out, pref = 0.0, 1.0
    for k in range(x.n):
        out += pref * ann[k] * m.A(t[k], m.x0)
        pref *= c[k]
    return float(out)
