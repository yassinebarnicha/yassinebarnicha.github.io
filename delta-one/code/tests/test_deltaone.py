"""Implementation tests: identities the pricers must satisfy, independent solvers that must agree.

Run from code/: python -m pytest -q tests
"""
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import norm

from deltaone import cancellable as cc
from deltaone import products as pr
from deltaone import seclending as sl
from deltaone import xva
from deltaone.american import crr_american, crr_american_escrowed
from deltaone.curves import DividendSchedule, RepoCurve, ZeroCurve

T2 = np.array([0.0, 10.0])


def flat_market(S=100.0, r=0.05, box=0.055, b=0.0, divs=DividendSchedule()):
    return pr.EquityMarket("X", S, ZeroCurve(T2, np.full(2, r)), ZeroCurve(T2, np.full(2, box)), RepoCurve(T2, np.full(2, b)), divs)


# ---------------------------------------------------------------- linear products
def test_par_spread_zeroes_the_npv():
    m = flat_market(divs=DividendSchedule(1.2, 0.1, 4))
    for T, f, a in [(1.0, 4, 1.0), (2.0, 12, 0.85), (0.5, 2, 1.0)]:
        s = pr.par_spread(m, T, f, a)
        assert abs(pr.price_trs(m, pr.TRS(1000.0, T, f, s, a)).pv) < 1e-8


def test_par_spread_is_the_repo_spread_without_dividends():
    """Flat curves, no dividend: the stock grows at the repo rate, so s* = (P(a)/P(e))_repo - (P(a)/P(e))_ois per period,
    i.e. the simple-compounded repo spread."""
    m = flat_market(r=0.05, box=0.062)
    s = pr.par_spread(m, 1.0, 4)
    d = 0.25
    expected = ((np.exp(0.062 * d) - 1) - (np.exp(0.05 * d) - 1)) / d
    assert abs(s - expected) < 1e-12


def test_no_spread_when_repo_equals_ois():
    m = flat_market(r=0.05, box=0.05)
    assert abs(pr.par_spread(m, 2.0, 4)) < 1e-14


def test_seasoned_delta_is_the_quantity_when_repo_is_ois():
    """Repo = OIS, no dividend: future periods are worth zero whatever the spot, and the current one pays
    q (S_e - fixing) + fixed funding, worth q S - const: the delta is exactly q. (A spread would add delta:
    the later spread payments are on the reset notional q S_a.)"""
    from deltaone.risk import greeks
    m = flat_market(r=0.05, box=0.05)
    x = pr.TRS(1000.0, 1.0, 4, 0.0, elapsed=0.1, fixing=95.0, accrued_rate=0.05)
    assert abs(greeks(m, x)["delta_shares"] - 1000.0) < 1e-6


def test_futures_implied_repo_round_trip():
    m = flat_market(box=0.057, divs=DividendSchedule(0.8, 0.2, 4))
    for T in [0.3, 1.0, 2.5]:
        F = pr.futures_price(m, T)
        assert abs(pr.implied_repo_from_futures(m, T, F) - 0.057) < 1e-10


def test_bullet_against_quantlib():
    ql = pytest.importorskip("QuantLib")
    import validate_quantlib as vq
    for S0, r, rr, years, margin in [(100, 0.05, 0.056, 1.0, 0.004), (50, 0.055, 0.12, 0.6, 0.03)]:
        a = vq.quantlib_trs(S0, r, rr, 1e6, years, margin)
        b = vq.ours(S0, r, rr, 1e6, years, margin)
        assert abs(a[0] - b[0]) < 1e-6 and abs(a[1] - b[1]) < 1e-12


# ---------------------------------------------------------------- American trees
def test_tree_call_without_carry_is_european():
    S, K, T, r, s = 100.0, 105.0, 1.0, 0.04, 0.3
    d1 = (np.log(S / K) + (r + 0.5 * s * s) * T) / (s * np.sqrt(T))
    bs = S * norm.cdf(d1) - K * np.exp(-r * T) * norm.cdf(d1 - s * np.sqrt(T))
    assert abs(crr_american(S, K, T, r, 0.0, s, 2000, True) - bs) < 5e-3


def test_escrowed_tree_reduces_to_plain_tree_without_dividends():
    a = crr_american_escrowed(100, 100, 0.7, 0.05, 0.01, 0.25, [], 300, False)
    b = crr_american(100, 100, 0.7, 0.05, 0.01, 0.25, 300, False)
    assert abs(a - b) < 1e-12


# ---------------------------------------------------------------- cancellable TRS
@pytest.fixture
def canc():
    ois, box = ZeroCurve(T2, np.full(2, 0.05)), ZeroCurve(T2, np.full(2, 0.055))
    m = cc.CIR(0.05, 1.5, 0.08, 0.4)
    s = cc.fair_spread(cc.CancellableTRS(2.0, 4, 0.0, None, -0.002, ois, box), m, "closed")
    return ois, box, m, s


def test_pde_matches_closed_form_without_right(canc):
    ois, box, m, s = canc
    x = cc.CancellableTRS(2.0, 4, s + 0.01, None, -0.002, ois, box)
    assert abs(cc.value_pde(x, m)[0] - cc.value_closed(x, m)) < 1e-6


def test_lsmc_agrees_with_pde(canc):
    ois, box, m, s = canc
    for h in ["receiver", "payer"]:
        x = cc.CancellableTRS(2.0, 4, s, h, -0.002, ois, box)
        v, se = cc.value_lsmc(x, m, 200_000)
        assert abs(v - cc.value_pde(x, m)[0]) < 4 * se + 2e-4


def test_rights_have_the_right_sign(canc):
    ois, box, m, s = canc
    rec = cc.value_pde(cc.CancellableTRS(2.0, 4, s, "receiver", -0.002, ois, box), m)[0]
    pay = cc.value_pde(cc.CancellableTRS(2.0, 4, s, "payer", -0.002, ois, box), m)[0]
    assert rec > 0 > pay


# ---------------------------------------------------------------- collateral and adjustments
def test_xva_solver_against_exact_cases():
    for k, (a, b) in xva.checks(nS=800, nt=800).items():
        assert abs(a - b) < 1e-4, k


def test_adjustments_add_up():
    r = xva.solve(xva.XVAInputs(), True, "none", nS=400, nt=400)
    assert abs((r["vstar"] - r["v"]) - (r["cva"] - r["dva"] + r["cfa"] - r["dfa"])) < 2e-3


# ---------------------------------------------------------------- securities lending
def test_allocation_fills_demand_cheapest_first():
    fc = sl.FeeCurve.calibrate(0.0025, 0.05, 0.6)
    stocks = {"A": sl.Stock("A", 20.0, 1e6, 6e5, fc, inventory=1e4)}
    a = sl.allocate(stocks, {"A": 5e4})["A"]
    assert abs(a.internal - 1e4) < 1e-6
    got = a.internal + sum(s for _, s, _ in a.borrowed) + a.unfilled
    assert abs(got - 5e4) < 1e-6 and a.unfilled < 1e-6
    fees = [f for _, _, f in a.borrowed]
    assert fees == sorted(fees)


def test_value_limit_creates_fails():
    fc = sl.FeeCurve.calibrate(0.0025, 0.05, 0.6)
    stocks = {"A": sl.Stock("A", 20.0, 1e6, 6e5, fc)}
    a = sl.allocate(stocks, {"A": 5e4}, value_limit=2e5)["A"]
    assert abs(sum(s for _, s, _ in a.borrowed) * 20.0 - 2e5) < 1e-3
    assert abs(a.unfilled - (5e4 - 1e4)) < 1e-6


# ---------------------------------------------------------------- the page's JavaScript engine against the Python
@pytest.mark.skipif(shutil.which("node") is None, reason="Node.js not installed")
def test_javascript_port_matches_python():
    root = Path(__file__).resolve().parents[2]
    res = json.loads((root / "rapport" / "data" / "results.json").read_text(encoding="utf-8"))
    script = f"""
      const fs = require('fs');
      const D1 = require({json.dumps(str(root / 'fabrique' / 'd1.js'))});
      eval(fs.readFileSync({json.dumps(str(root / 'fabrique' / 'donnees.js'))}, 'utf8').replace('const DONNEES', 'globalThis.DONNEES'));
      const out = {{}};
      for (const n of ['AAPL', 'CVNA', 'JPM']) out[n] = D1.parSpread(D1.marketFrom(DONNEES, n), 1.0, 4, n === 'JPM' ? 0.85 : 1);
      console.log(JSON.stringify(out));
    """
    js = json.loads(subprocess.run(["node", "-e", script], capture_output=True, text=True, check=True).stdout)
    assert abs(js["AAPL"] * 1e4 - res["trs_gc"]["par_bp"]) < 0.01
    assert abs(js["CVNA"] * 1e4 - res["trs_htb"]["par_bp"]) < 0.01
    assert abs(js["JPM"] * 1e4 - res["trs_div"]["par_bp"]) < 0.01
