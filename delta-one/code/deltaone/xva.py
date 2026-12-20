"""TRS under imperfect collateral: full CSA, no CSA, repo-style margin (after W. Lou, "Pricing Total Return Swap",
SSRN 3217420, 2018).

One-period TRS from bank B's side (B pays the total return when payer=True), reset at t0 = 0, notional M0, funding
rate r_f fixed for the period, stock financed in repo at r_s, dividend yield q. Lou's equation (8):
    V_t + (r_s - q) S V_S + sigma^2 S^2 V_SS / 2 - r L - r_w (V - L) = 0,   V(T) = H(S_T),
with L the cash collateral, W = V - L the unsecured amount and r_w = r_b if W <= 0 (B owes, funded at B's rate),
r_c if W > 0. Collateral: full CSA L = V (linear, closed form: Lou (13)); none L = 0; repo-style margin
L_t = S0 - S_t + r_f M0 t (price return plus accrued interest: Lou (15)), signed from B as payer.
The switch is decoupled as Lou suggests: the rate of each node is read from the previous time level.
The total adjustment U = V* - V (V* the full-CSA value) is split into cva, dva, cfa, dfa (Lou (20)), each solving
    U_t + A U - r_w U + rate(S, t) (V* - L) = 0,  rate = s_c 1{W>0}, -s_b 1{W<=0}, mu_c 1{W>0}, -mu_b 1{W<=0}.
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve_banded


@dataclass
class XVAInputs:
    S0: float = 100.0
    M0: float = 100.0
    sigma: float = 0.5
    T: float = 1.0
    r: float = 0.10          # cash deposit (OIS) rate
    rs: float = 0.12         # repo rate of the stock
    q: float = 0.0
    rf: float = 0.12131      # funding rate of the period (index + premium)
    rb: float = 0.12         # B's unsecured rate
    rc: float = 0.15         # C's unsecured rate
    sb: float = 0.017        # credit parts of rb - r and rc - r (the rest is the funding basis mu)
    sc: float = 0.042


def payoff(x: XVAInputs, S, payer: bool):
    h = x.M0 * x.rf * x.T - (S - x.S0)          # B pays the price return, receives the funding
    return h if payer else -h


def v_full_csa(x: XVAInputs, payer: bool, S=None, t: float = 0.0):
    """Lou (13): (M0 r_f T + S0) D(t,T) - S e^{(r_s - r - q)(T-t)} for the payer."""
    S = x.S0 if S is None else S
    tau = x.T - t
    v = (x.M0 * x.rf * x.T + x.S0) * np.exp(-x.r * tau) - S * np.exp((x.rs - x.r - x.q) * tau)
    return v if payer else -v


def v_linear(x: XVAInputs, payer: bool, collateral: str):
    """Exact values when r_b = r_c = r_w (the problem is then linear): checks of the solver.

    none:   V = e^{-r_w T} E[H]
    margin: V = e^{-r_w T} E[H] + int_0^T e^{-r_w u} (r_w - r) E[L_u] du   (Lou (16))
    """
    assert abs(x.rb - x.rc) < 1e-15
    rw, sgn = x.rb, (1.0 if payer else -1.0)
    EH = sgn * (x.M0 * x.rf * x.T - (x.S0 * np.exp((x.rs - x.q) * x.T) - x.S0))
    v = np.exp(-rw * x.T) * EH
    if collateral == "margin":
        EL = lambda u: sgn * (x.S0 - x.S0 * np.exp((x.rs - x.q) * u) + x.rf * x.M0 * u)
        v += quad(lambda u: np.exp(-rw * u) * (rw - x.r) * EL(u), 0, x.T, epsabs=1e-13)[0]
    return float(v)


def solve(x: XVAInputs, payer: bool, collateral: str, nS: int = 600, nt: int = 600, width: float = 6.0):
    """Crank-Nicolson in ln S; returns V(0, S0), V*(0, S0) and the four adjustments."""
    z0 = np.log(x.S0)
    sd = x.sigma * np.sqrt(x.T)
    zs = np.linspace(z0 - width * sd, z0 + width * sd, nS + 1)
    S = np.exp(zs)
    h = zs[1] - zs[0]
    dt = x.T / nt
    mu = x.rs - x.q - 0.5 * x.sigma ** 2
    a = 0.5 * x.sigma ** 2 / h ** 2 - mu / (2 * h)
    c = 0.5 * x.sigma ** 2 / h ** 2 + mu / (2 * h)
    b = -x.sigma ** 2 / h ** 2
    sgn = 1.0 if payer else -1.0
    n = len(S)

    def coll(t, V):
        if collateral == "csa":
            return V
        if collateral == "none":
            return np.zeros_like(V)
        return sgn * (x.S0 - S + x.rf * x.M0 * t)

    def step(V, kill, src_old, src_new):
        """One CN step back for V_t + A V - kill V + src = 0 (kill frozen); linear extrapolation at the edges."""
        rhs = V.copy()
        rhs[1:-1] += 0.5 * dt * (a * V[:-2] + b * V[1:-1] + c * V[2:] - kill[1:-1] * V[1:-1])
        rhs += 0.5 * dt * (src_old + src_new)
        lo = np.full(n, -0.5 * dt * a)          # coefficient of V_{i-1} in row i
        di = 1 + 0.5 * dt * (-b + kill)
        up = np.full(n, -0.5 * dt * c)          # coefficient of V_{i+1} in row i
        # edge rows V_0 - 2 V_1 + V_2 = 0 and V_n - 2 V_{n-1} + V_{n-2} = 0 (linear in ln S far from the money):
        # the second neighbour is eliminated with the adjacent interior row
        f0 = 1.0 / up[1]
        d0, u0, r0 = 1.0 - f0 * lo[1], -2.0 - f0 * di[1], -f0 * rhs[1]
        fn = 1.0 / lo[n - 2]
        dn, ln_, rn = 1.0 - fn * up[n - 2], -2.0 - fn * di[n - 2], -fn * rhs[n - 2]
        ab = np.zeros((3, n))
        ab[0, 2:] = up[1:-1]
        ab[1, 1:-1] = di[1:-1]
        ab[2, :-2] = lo[1:-1]
        ab[1, 0], ab[0, 1] = d0, u0
        ab[1, -1], ab[2, -2] = dn, ln_
        rhs[0], rhs[-1] = r0, rn
        return solve_banded((1, 1), ab, rhs)

    V = payoff(x, S, payer)
    U = np.zeros((4, n))
    mb, mc = x.rb - x.r - x.sb, x.rc - x.r - x.sc
    for k in range(nt, 0, -1):
        t = k * dt
        L = coll(t, V)
        W = V - L
        pos = W > 0
        rw = np.where(pos, x.rc, x.rb)
        if collateral == "csa":
            kill, s_old, s_new = np.full(n, x.r), np.zeros(n), np.zeros(n)
        elif collateral == "none":
            kill, s_old, s_new = rw, np.zeros(n), np.zeros(n)
        else:
            L_new = coll(t - dt, V)
            kill, s_old, s_new = rw, (rw - x.r) * L, (rw - x.r) * L_new
        Vn = step(V, kill, s_old, s_new)
        if collateral != "csa":
            Vs_old = v_full_csa(x, payer, S, t) - L
            Vs_new = v_full_csa(x, payer, S, t - dt) - coll(t - dt, Vn)
            for i, rate in enumerate([x.sc * pos, -x.sb * ~pos, mc * pos, -mb * ~pos]):
                U[i] = step(U[i], rw, rate * Vs_old, rate * Vs_new)
        V = Vn
    j = lambda arr: float(np.interp(z0, zs, arr))
    return dict(v=j(V), vstar=float(v_full_csa(x, payer)), cva=j(U[0]), dva=j(U[1]), cfa=j(U[2]), dfa=j(U[3]))


def table(x: XVAInputs = XVAInputs(), **kw):
    """Lou's Table 3 layout: payer/receiver, no CSA and repo-style margin."""
    out = {}
    for coll in ["none", "margin"]:
        for payer in [True, False]:
            out[f"{'payer' if payer else 'receiver'}_{coll}"] = solve(x, payer, coll, **kw)
    return out


def checks(x: XVAInputs = XVAInputs(), **kw):
    """Solver against exact values: full CSA (Lou (13)) and r_b = r_c (linear) for no CSA and margin."""
    res = {"csa_payer": (solve(x, True, "csa", **kw)["v"], v_full_csa(x, True))}
    y = replace(x, rc=x.rb)
    for coll in ["none", "margin"]:
        for payer in [True, False]:
            res[f"{coll}_{'payer' if payer else 'receiver'}_rb=rc"] = (solve(y, payer, coll, **kw)["v"], v_linear(y, payer, coll))
    return res
