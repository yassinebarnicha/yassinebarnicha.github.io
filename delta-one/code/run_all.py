"""Runs the whole study on the ORATS snapshot of 3 January 2024 and writes:
  ../rapport/data/*.dat      tables read by the report's figures (pgfplots)
  ../rapport/data/results.json   the numbers quoted in the report
  ../fabrique/donnees.js     the market data of the web page (curves, repo, dividends, calibrations)

Usage: python run_all.py            (about 30 s; the implied repo curves are cached in data/cache_repo.json)
       python run_all.py --fresh    (recomputes them: about two more minutes of American trees)
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from deltaone import cancellable as cc
from deltaone import curves, market, products as pr, risk, seclending as sl, strategies as st, xva

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "rapport" / "data"
WEB = ROOT / "fabrique" / "donnees.js"
OUT.mkdir(parents=True, exist_ok=True)
R: dict = {}


def dat(name, header, rows):
    with open(OUT / name, "w", encoding="utf-8") as f:
        f.write(" ".join(header) + "\n")
        for r in rows:
            f.write(" ".join(f"{v:.10g}" if isinstance(v, (float, int, np.floating, np.integer)) else str(v) for v in r) + "\n")


def bp(x):
    return float(np.round(x * 1e4, 2))


t_start = time.time()
df = market.load()
spx = market.chains(df, "SPX")

# ------------------------------------------------------------------ 1. discount curves
ds = curves.strip_discount(spx)
box = ds.curve
ois = curves.ois_curve(spx)
rows = []
for f, o in zip(ds.fits, ds.orats_rate):
    z = -np.log(f.df) / f.T
    rows.append((f.T, z, f.se_df / f.df / f.T, float(box.zero(f.T)), o, f.n, f.rmse))
dat("box.dat", ["T", "zbox", "se", "zns", "zorats", "n", "rmse"], rows)
grid = np.linspace(0.02, 6.0, 120)
dat("curves.dat", ["T", "box", "ois"], [(t, float(box.zero(t)), float(ois.zero(t))) for t in grid])
R["box"] = dict(ns=list(map(float, ds.ns_params)), z3m=float(box.zero(0.25)), z1y=float(box.zero(1)), z5y=float(box.zero(5)),
                ois3m=float(ois.zero(0.25)), ois1y=float(ois.zero(1)), n_expiries=len(ds.fits),
                basis3m_bp=bp(box.zero(0.25) - ois.zero(0.25)), basis1y_bp=bp(box.zero(1) - ois.zero(1)),
                basis5y_bp=bp(box.zero(5) - ois.zero(5)),
                median_rmse=float(np.median([f.rmse for f in ds.fits])))

# ------------------------------------------------------------------ 2. index forwards and dividends
ic = curves.index_carry(spx, box)
dat("spx_carry.dat", ["T", "F", "seF", "pvdiv", "q"], list(zip(ic.T, ic.F, ic.se_F, ic.pv_div, ic.div_yield)))
orats_pv = [(c.T, ic.spot - (c.spot * 1.0)) for c in spx]  # ORATS's dividend-adjusted price per expiry
dat("spx_orats_pv.dat", ["T", "pv"], [(c.T, float(spx[0].spot - c.spot)) for c in spx])
pv_mono = np.maximum.accumulate(np.maximum(ic.pv_div, 0.0))
keep = ic.T >= 0.06
Tk, pvk = ic.T[keep], pv_mono[keep]
flows, prev = [], float(np.interp(0.06, ic.T, pv_mono))
for t, p in zip(Tk, pvk):
    D = (p - prev) / float(box.df(t))
    if D > 1e-9:
        flows.append((float(t), float(D)))
    prev = p
R["spx"] = dict(spot=ic.spot, F1y=float(np.interp(1.0, ic.T, ic.F)), pv1y=float(np.interp(1.0, ic.T, ic.pv_div)),
                q1y=float(np.interp(1.0, ic.T, ic.div_yield)), q3y=float(np.interp(3.0, ic.T, ic.div_yield)),
                pv5y=float(np.interp(5.0, ic.T, ic.pv_div)))
spx_mkt = pr.EquityMarket("SPX", ic.spot, ois, box, curves.RepoCurve(np.array([0.05, 6.0]), np.zeros(2)),
                          curves.DividendSchedule(flows=tuple(flows)))

# ------------------------------------------------------------------ 3. implied repo, universe
divs = curves.load_dividends()
names = list(divs.keys())
repos, mk = {}, {}
CACHE = Path(__file__).resolve().parent / "data" / "cache_repo.json"
cache = {} if ("--fresh" in sys.argv or not CACHE.exists()) else json.loads(CACHE.read_text(encoding="utf-8"))
for n in names:
    if n in cache:
        c = cache[n]
        A = lambda k: np.array(c[k], float)
        repos[n] = curves.ImpliedRepo(n, c["spot"], c["spot_adj"], A("T"), A("b_raw"), A("b"), A("b_euro"),
                                      curves.RepoCurve(A("curve_t"), A("curve_b")), A("orats"))
    else:
        ch = market.chains(df, n)
        if not ch:
            continue
        repos[n] = curves.implied_repo(ch, box, divs[n])
        ir = repos[n]
        cache[n] = dict(spot=ir.spot, spot_adj=ir.spot_adj, T=ir.T.tolist(), b_raw=ir.b_raw.tolist(), b=ir.b.tolist(),
                        b_euro=[float(v) for v in ir.b_euro], curve_t=ir.curve.t.tolist(), curve_b=ir.curve.b.tolist(),
                        orats=ir.orats_residual.tolist())
    ir = repos[n]
    mk[n] = pr.EquityMarket(n, ir.spot * (1 + ir.spot_adj), ois, box, ir.curve, divs[n])
    print(f"{n:5s} spot adj {ir.spot_adj * 1e4:6.1f} bp  b(1y) {float(ir.curve.avg(1.0)) * 1e4:8.1f} bp")
CACHE.write_text(json.dumps(cache), encoding="utf-8")
b1y = {n: float(repos[n].curve.avg(1.0)) for n in repos}
gc_names = [n for n in repos if abs(b1y[n]) < 0.01]
b_gc = float(np.median([b1y[n] for n in gc_names]))
rows, summary = [], []
for n in repos:
    ir = repos[n]
    m = mk[n]
    fee1 = b1y[n] - b_gc
    orats = float(np.median(ir.orats_residual))
    eu = float(np.nanmedian(ir.b_euro - ir.b))
    summary.append(dict(name=n, spot=m.spot, spot_adj_bp=bp(ir.spot_adj), b3m_bp=bp(ir.curve.avg(0.25)), b1y_bp=bp(b1y[n]),
                        fee1y_bp=bp(fee1), repo_ois_1y_bp=bp(m.repo_spread(1.0)), orats_bp=bp(orats), eu_bias_bp=bp(eu),
                        htb=bool(fee1 > 0.01), div_per_year=divs[n].per_year, div_amount=divs[n].amount,
                        expiries=len(ir.T)))
    rows.append((n, b1y[n], fee1, orats, eu))
    dat(f"repo_{n}.dat", ["T", "braw", "b", "beuro", "curve", "orats"],
        list(zip(ir.T, ir.b_raw, ir.b, ir.b_euro, ir.curve.b, ir.orats_residual)))
dat("repo_summary.dat", ["name", "b1y", "fee1y", "orats", "eubias"], rows)
rho = spearmanr([b1y[n] for n in repos], [float(np.median(repos[n].orats_residual)) for n in repos])
R["repo"] = dict(b_gc_bp=bp(b_gc), n_names=len(repos), n_gc=len(gc_names), spearman_orats=float(rho.statistic),
                 eu_bias_gc_median_bp=bp(np.median([np.nanmedian(repos[n].b_euro - repos[n].b) for n in gc_names])),
                 summary=summary)

# market-only decomposition (research): how well do options alone separate dividends from borrow?
decomp = []
for n in ["AAPL", "MSFT", "JPM", "XOM", "KO", "PFE", "VZ", "T", "INTC", "BAC"]:
    sc = curves.stock_carry(market.chains(df, n), box, steps=200)
    fit = curves.fit_div_borrow(sc, box)
    d = divs[n]
    decomp.append(dict(name=n, fit_amount=fit.amount, fit_first_ex_days=round(fit.first_ex * 365), fit_freq=fit.freq,
                       fit_borrow_bp=bp(fit.borrow), declared_amount=d.amount, declared_ex_days=round(d.first_ex * 365),
                       rmse_bp=fit.rmse_bp))
R["decomposition"] = decomp

# ------------------------------------------------------------------ 4. TRS on a GC name and on a special name
def trs_block(n, T=1.0, freq=4, alpha=1.0):
    m = mk[n]
    q = 1e7 / m.spot
    s = pr.par_spread(m, T, freq, alpha)
    x = pr.TRS(q, T, freq, s, alpha)
    v = pr.price_trs(m, x)
    g = risk.greeks(m, x)
    sc = risk.scenario_table(m, x)
    return dict(name=n, spot=m.spot, quantity=q, maturity=T, par_bp=bp(s), approx_bp=bp(pr.par_spread_approx(m, T, alpha)),
                pv_at_par=v.pv, annuity=v.annuity, greeks=g, scenarios=sc,
                repo_buckets=risk.repo_buckets(m, x), ois_buckets=risk.ois_buckets(m, x),
                div_buckets=risk.dividend_buckets(m, x),
                cashflows=[{k: (float(vv) if isinstance(vv, (float, np.floating)) else vv) for k, vv in r.items()} for r in v.cashflows])


R["trs_gc"] = trs_block("AAPL")
R["trs_htb"] = trs_block("CVNA")
R["trs_div"] = trs_block("JPM", 1.0, 4, 0.85)
mats = np.array([0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0])
term = {}
for n in ["AAPL", "JPM", "XOM", "TSLA", "CVNA", "GME", "BYND"]:
    term[n] = [bp(pr.par_spread(mk[n], T)) for T in mats]
dat("par_term.dat", ["T"] + list(term), [(T, *[term[n][i] for n in term]) for i, T in enumerate(mats)])
R["par_term"] = term
alphas = np.linspace(0.7, 1.0, 7)
dat("par_alpha.dat", ["alpha", "JPM", "XOM", "VZ"], [(a, *[bp(pr.par_spread(mk[n], 1.0, 4, a)) for n in ["JPM", "XOM", "VZ"]]) for a in alphas])

# seasoned trade: AAPL 1y TRS struck one month ago at 175, spread 50 bp, realised overnight 5.33 %
x_old = pr.TRS(1e7 / 175.0, 1.0, 4, 0.0050, 1.0, elapsed=1 / 12, fixing=175.0, accrued_rate=0.0533)
v_old = pr.price_trs(mk["AAPL"], x_old)
g_old = risk.greeks(mk["AAPL"], x_old)
R["seasoned"] = dict(pv=v_old.pv, delta_shares=g_old["delta_shares"], quantity=x_old.quantity, spot=mk["AAPL"].spot,
                     cash_delta_1pct=g_old["cash_delta_1pct"])

# ------------------------------------------------------------------ 5. futures
fut_dates = [("Mar-24", "2024-03-15"), ("Jun-24", "2024-06-21"), ("Sep-24", "2024-09-20"), ("Dec-24", "2024-12-20"),
             ("Dec-25", "2025-12-19")]
import pandas as pd  # noqa: E402
t0 = pd.Timestamp(market.VALUATION_DATE)
futs = []
for lab, d in fut_dates:
    T = (pd.Timestamp(d) - t0).days / 365.0
    F = pr.futures_price(spx_mkt, T)
    R_impl = pr.implied_repo_from_futures(spx_mkt, T, F)
    basis = F - spx_mkt.spot
    trs_par = pr.par_spread(spx_mkt, T, 1.0 / T)          # one period from today to the futures date
    futs.append(dict(contract=lab, T=T, fair=F, basis=basis, implied_repo=R_impl, box=float(box.zero(T)),
                     ois=float(ois.zero(T)), trs_par_bp=bp(trs_par), fut_repo_minus_ois_bp=bp(R_impl - ois.zero(T))))
R["futures"] = futs

# ------------------------------------------------------------------ 6. basket swap
bnames = ["AAPL", "MSFT", "NVDA", "JPM", "XOM", "KO", "TSLA", "AMZN", "CVNA", "BYND"]
bk = pr.Basket.from_weights([mk[n] for n in bnames], np.ones(len(bnames)), 1e8)
pv_b, par_b, parts = pr.price_basket_trs(bk, 1.0, 4, 0.0)
contrib = []
for n, p, q in zip(bnames, parts, bk.quantities):
    m = mk[n]
    g = risk.greeks(m, pr.TRS(q, 1.0, 4, par_b))
    contrib.append(dict(name=n, weight=1 / len(bnames), par_bp=bp(p.par_spread), contrib_bp=bp(p.par_spread * p.annuity / sum(pp.annuity for pp in parts)),
                        cash_delta_1pct=g["cash_delta_1pct"], repo_01=g["repo_01"], div_1pct=g["div_1pct"]))
R["basket"] = dict(par_bp=bp(par_b), notional=1e8, constituents=contrib,
                   par_ex_bynd_bp=bp(pr.price_basket_trs(pr.Basket.from_weights([mk[n] for n in bnames[:-1]], np.ones(len(bnames) - 1), 1e8), 1.0)[1]))

# ------------------------------------------------------------------ 7. cancellable TRS on a special stock
n_c = "CVNA"
ir = repos[n_c]
cal = {}
for sig in [0.2, 0.4, 0.6]:
    cir, err = cc.fit_cir(ir.T, ir.curve.b, b_gc, sig)
    cal[sig] = (cir, err)
cir, _ = cal[0.4]
dat("cir_fit.dat", ["T", "fee", "cir"], [(t, b - b_gc, float(cir.avg_fee(t))) for t, b in zip(ir.T, ir.curve.b)])
canc = []
for sig, (cm, err) in cal.items():
    base = cc.CancellableTRS(2.0, 4, 0.0, None, b_gc, ois, box)
    s_plain = cc.fair_spread(base, cm, "closed")
    ann = cc.annuity(cc.CancellableTRS(2.0, 4, s_plain, None, b_gc, ois, box), cm)
    row = dict(sigma=sig, x0=cm.x0, kappa=cm.kappa, theta=cm.theta, fit_rmse_bp=bp(err), plain_bp=bp(s_plain))
    for h in ["receiver", "payer"]:
        x = cc.CancellableTRS(2.0, 4, s_plain, h, b_gc, ois, box)
        v_pde = cc.value_pde(x, cm)[0]
        v_mc, se = cc.value_lsmc(x, cm, 200_000)
        row[h] = dict(value_pde=v_pde, value_lsmc=v_mc, se_lsmc=se, running_bp=bp(v_pde / ann),
                      fair_bp=bp(cc.fair_spread(cc.CancellableTRS(2.0, 4, 0.0, h, b_gc, ois, box), cm, "pde")))
    canc.append(row)
R["cancellable"] = dict(name=n_c, maturity=2.0, freq=4, rows=canc)
# convergence at sigma = 0.4, receiver right
x = cc.CancellableTRS(2.0, 4, cc.fair_spread(cc.CancellableTRS(2.0, 4, 0.0, None, b_gc, ois, box), cir, "closed"), "receiver", b_gc, ois, box)
conv_pde = [(nx, cc.value_pde(x, cir, nx=nx, nt_per_period=max(nx // 8, 10))[0]) for nx in [50, 100, 200, 400, 800, 1600]]
conv_mc = []
for N in [5_000, 10_000, 20_000, 50_000, 100_000, 200_000, 500_000]:
    v, se = cc.value_lsmc(x, cir, N)
    conv_mc.append((N, v, se))
dat("canc_pde.dat", ["nx", "v"], conv_pde)
dat("canc_mc.dat", ["N", "v", "lo", "hi"], [(N, v, v - 1.96 * s, v + 1.96 * s) for N, v, s in conv_mc])
plain_check = cc.CancellableTRS(2.0, 4, x.spread, None, b_gc, ois, box)
R["cancellable"]["check_plain"] = dict(closed=cc.value_closed(plain_check, cir), pde=cc.value_pde(plain_check, cir)[0],
                                       lsmc=cc.value_lsmc(plain_check, cir, 200_000))
R["cancellable"]["conv_pde"] = conv_pde
R["cancellable"]["conv_mc"] = conv_mc
cj = cc.CIR(cir.x0, cir.kappa, cir.theta, cir.sigma, lam=1.0, mu_j=0.05)
R["cancellable"]["jumps"] = dict(lam=1.0, mu_j=0.05, receiver=cc.value_lsmc(x, cj, 200_000), plain=cc.value_lsmc(plain_check, cj, 200_000))
# exercise boundary: specialness above which the receiver terminates, per reset (from the PDE grid)
_, xs, _ = cc.value_pde(x, cir)

# ------------------------------------------------------------------ 8. securities lending desk
fee_mkt = {n: max(b1y[n] - b_gc, 0.0) + 0.0025 for n in ["AAPL", "TSLA", "GME", "CVNA", "BYND"]}  # GC fee 25 bp
book = [sl.TRSTrade("AAPL", True, 200_000), sl.TRSTrade("GME", True, 1_000_000), sl.TRSTrade("CVNA", True, 150_000),
        sl.TRSTrade("TSLA", True, 50_000), sl.TRSTrade("GME", False, 1_500_000), sl.TRSTrade("CVNA", False, 400_000),
        sl.TRSTrade("BYND", False, 600_000), sl.TRSTrade("TSLA", False, 80_000), sl.TRSTrade("AAPL", False, 50_000)]
supply = {  # illustrative lendable supply and market utilisation (assumptions, not data)
    "AAPL": (2.0e9, 0.02), "TSLA": (4.0e8, 0.10), "GME": (6.0e7, 0.70), "CVNA": (4.0e7, 0.60), "BYND": (3.0e7, 0.90)}
firm_inventory = {"GME": 200_000, "CVNA": 100_000}
longs, shorts = sl.hedge_needs(book)
gross_short = {}
for t in book:
    if not t.client_receives_tr:
        gross_short[t.name] = gross_short.get(t.name, 0) + t.shares
stocks = {}
for n, (lend, u) in supply.items():
    fc = sl.FeeCurve.calibrate(0.0025, fee_mkt[n], u)
    stocks[n] = sl.Stock(n, mk[n].spot, lend, lend * u, fc, inventory=firm_inventory.get(n, 0) + longs.get(n, 0))
alloc = sl.allocate(stocks, shorts)
alloc_lim = sl.allocate(stocks, shorts, value_limit=5e6)
desk = []
for n in supply:
    a = alloc.get(n)
    gs = gross_short.get(n, 0)
    street = sum(s for _, s, _ in a.borrowed) if a else 0
    naive_cost = gs * stocks[n].price * float(stocks[n].fee_curve(supply[n][1] + 0.5 * gs / supply[n][0]))
    real_cost = sum(s * f for _, s, f in a.borrowed) * stocks[n].price if a else 0.0
    lend_rev = a.lent_out * a.lend_fee * stocks[n].price if a else 0.0
    al = alloc_lim.get(n)
    desk.append(dict(name=n, price=stocks[n].price, gross_short=gs, net_short=shorts.get(n, 0), inventory=stocks[n].inventory,
                     internal=a.internal if a else 0, street=street, street_fee_bp=bp(a.street_fee) if a else 0,
                     market_fee_bp=bp(fee_mkt[n]), blended_fee_bp=bp(a.blended_fee) if a else 0,
                     naive_cost=naive_cost, cost=real_cost, lent_out=a.lent_out if a else 0,
                     lend_fee_bp=bp(a.lend_fee) if a else 0, lend_revenue=lend_rev,
                     limited_street=sum(s for _, s, _ in al.borrowed) if al else 0, limited_fail=al.unfilled if al else 0))
costs, fails = sl.simulate_borrow_cost(stocks["BYND"], shorts["BYND"] - alloc["BYND"].internal, days=63)
R["seclending"] = dict(desk=desk, value_limit=5e6,
                       recall_bynd=dict(p5=bp(np.percentile(costs, 5)), p50=bp(np.percentile(costs, 50)), p95=bp(np.percentile(costs, 95)),
                                        mean=bp(costs.mean()), fail_prob=float((fails > 0).mean()), locked=bp(alloc["BYND"].street_fee)))
hist, edges = np.histogram(costs * 1e4, bins=40)
dat("recall_hist.dat", ["fee_bp", "density"], [(0.5 * (a + b), h / len(costs) / (b - a)) for a, b, h in zip(edges[:-1], edges[1:], hist)])

# ------------------------------------------------------------------ 9. hedging strategies and taxes (Gabrielli, Pallavicini, Scoleri 2020)
m = mk["XOM"]
ws = np.linspace(0, 1, 6)
rhos = np.linspace(0, 0.15, 7)
dat("gps_rho.dat", ["rhoB"] + [f"w{w:.1f}" for w in ws],
    [(rb, *[bp(st.par_spread(m, 1.0, 4, st.Strategy(w=w, rho_B=rb))) for w in ws]) for rb in rhos])
dat("gps_w.dat", ["w"] + [f"r{int(rb * 100)}" for rb in [0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30]],
    [(w, *[bp(st.par_spread(m, 1.0, 4, st.Strategy(w=w, rho_B=rb))) for rb in [0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30]])
     for w in np.linspace(0, 1, 11)])
gps_rows = []
for n in ["AAPL", "XOM", "JPM", "CVNA", "GME", "BYND"]:
    mm = mk[n]
    fee = max(b1y[n] - b_gc, 0.0)
    # stock-lending hedge earning the option-implied fee, no tax, no haircut, collateral at OIS: the market case
    sl_mkt = st.Strategy(w=1.0, f_spread=0.0, haircut=0.0, fee=fee, rho_B=0.0, rho_I=0.0, tau=0.0)
    gps_rows.append(dict(name=n, market_par_bp=bp(pr.par_spread(mm, 1.0, 4)), fee_bp=bp(fee),
                         sl_market_bp=bp(st.par_spread(mm, 1.0, 4, sl_mkt)),
                         bh_bp=bp(st.par_spread(mm, 1.0, 4, st.Strategy(w=0.0, tau=0.0))),
                         bh_ftt_bp=bp(st.par_spread(mm, 1.0, 4, st.Strategy(w=0.0, tau=0.003))),
                         detail=st.par_spread(mm, 1.0, 4, st.Strategy(w=0.5, rho_B=0.05), detail=True)))
R["strategies"] = dict(name="XOM", rows=gps_rows)

# ------------------------------------------------------------------ 10. collateral and valuation adjustments (Lou 2018)
xin = xva.XVAInputs()
R["xva"] = dict(inputs=xin.__dict__, table=xva.table(xin), checks={k: list(v) for k, v in xva.checks(xin).items()},
                convergence=[(nn, xva.solve(xin, True, "csa", nS=nn, nt=nn)["v"] - xva.v_full_csa(xin, True)) for nn in [100, 200, 400, 800, 1600]])

# ------------------------------------------------------------------ 11. web data
def curve_js(c):
    return dict(t=[round(float(v), 6) for v in c.t], z=[round(float(v), 8) for v in c.z])


web = dict(date=market.VALUATION_DATE, ois=curve_js(ois), box=curve_js(box), b_gc=b_gc,
           box_points=[dict(T=round(f.T, 5), z=round(-np.log(f.df) / f.T, 6), se=round(f.se_df / f.df / f.T, 6)) for f in ds.fits],
           spx=dict(spot=ic.spot, T=[round(float(v), 5) for v in ic.T], F=[round(float(v), 3) for v in ic.F],
                    pv=[round(float(v), 4) for v in ic.pv_div], flows=[[round(t, 6), round(D, 6)] for t, D in flows]),
           names={})
for n in repos:
    ir = repos[n]
    d = divs[n]
    web["names"][n] = dict(spot=round(mk[n].spot, 4), quoted=ir.spot, spot_adj=round(ir.spot_adj, 6),
                           repo=dict(t=[round(float(v), 5) for v in ir.curve.t], b=[round(float(v), 6) for v in ir.curve.b]),
                           b_raw=[round(float(v), 6) for v in ir.b_raw], b_euro=[round(float(v), 6) if np.isfinite(v) else None for v in ir.b_euro],
                           orats=[round(float(v), 6) for v in ir.orats_residual],
                           div=dict(amount=d.amount, first=round(d.first_ex, 6), per_year=d.per_year))
web["cir"] = {str(s): dict(x0=c.x0, kappa=c.kappa, theta=c.theta, sigma=c.sigma) for s, (c, _) in cal.items()}
web["cancellable_name"] = n_c
web["seclending"] = dict(supply={n: dict(lendable=v[0], util=v[1], fee=fee_mkt[n]) for n, v in supply.items()},
                         firm_inventory=firm_inventory,
                         book=[dict(name=t.name, client_long=t.client_receives_tr, shares=t.shares) for t in book])
WEB.write_text("// Market data of 3 January 2024 (ORATS option snapshot), produced by code/run_all.py: do not edit by hand.\n"
               "const DONNEES = " + json.dumps(web, separators=(",", ":")) + ";\n", encoding="utf-8")


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.bool_):
        return bool(o)
    return o


(OUT / "results.json").write_text(json.dumps(clean(R), indent=1), encoding="utf-8")
print(f"done in {time.time() - t_start:.0f} s")
