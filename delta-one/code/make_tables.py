"""Writes rapport/data/tables.tex (LaTeX macros and table bodies) from rapport/data/results.json, so that every number in
the report comes from the last run of run_all.py. Also runs the QuantLib comparison.

Usage: python make_tables.py      (after run_all.py; a few seconds)
"""
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
R = json.loads((ROOT / "rapport" / "data" / "results.json").read_text(encoding="utf-8"))
out = []


def mac(name, value):
    out.append(f"\\newcommand{{\\{name}}}{{{value}}}")


def body(name, rows):
    out.append(f"\\newcommand{{\\{name}}}{{%")
    out.extend(" & ".join(map(str, r)) + r" \\" for r in rows)
    out.append("}")


def f(x, d=1):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "--"
    return f"{x:,.{d}f}".replace(",", "{,}").replace("-", "$-$")


# ---------------------------------------------------------------- curves and carry
b = R["box"]
mac("boxThreeM", f(100 * b["z3m"], 2)); mac("boxOneY", f(100 * b["z1y"], 2)); mac("boxFiveY", f(100 * b["z5y"], 2))
mac("oisThreeM", f(100 * b["ois3m"], 2)); mac("oisOneY", f(100 * b["ois1y"], 2))
mac("basisThreeM", f(b["basis3m_bp"])); mac("basisOneY", f(b["basis1y_bp"])); mac("basisFiveY", f(b["basis5y_bp"]))
mac("nExpiries", b["n_expiries"]); mac("parityRmse", f(b["median_rmse"], 2))
s = R["spx"]
mac("spxSpot", f(s["spot"], 2)); mac("spxFOneY", f(s["F1y"], 1)); mac("spxPvOneY", f(s["pv1y"], 1)); mac("spxPvFiveY", f(s["pv5y"], 1))
mac("spxQOneY", f(100 * s["q1y"], 2)); mac("spxQThreeY", f(100 * s["q3y"], 2))

# ---------------------------------------------------------------- implied repo
r = R["repo"]
mac("bGC", f(r["b_gc_bp"])); mac("bGCnum", f"{r['b_gc_bp']:.2f}"); mac("nNames", r["n_names"]); mac("nGC", r["n_gc"]); mac("spearman", f(r["spearman_orats"], 2))
mac("euBias", f(r["eu_bias_gc_median_bp"]))
body("tabRepo", [(x["name"], f'{x["pillars"]}/{x["expiries"]}', x["div_per_year"] or "--", f(x["spot_adj_bp"]), f(x["b3m_bp"]), f(x["b1y_bp"]),
                  f(x["fee1y_bp"]), f(x["repo_ois_1y_bp"]), f(x["orats_bp"]), f(x["eu_bias_bp"]))
                 for x in sorted(r["summary"], key=lambda x: x["b1y_bp"])])

# ---------------------------------------------------------------- TRS
G = {k: R[k] for k in ["trs_gc", "trs_htb", "trs_div"]}
for k, tag in [("trs_gc", "GC"), ("trs_htb", "HTB"), ("trs_div", "Div")]:
    x = G[k]
    mac(f"par{tag}", f(x["par_bp"], 2)); mac(f"approx{tag}", f(x["approx_bp"], 2)); mac(f"spot{tag}", f(x["spot"], 2))
g = lambda k, key, d=0, sc=1: f(G[k]["greeks"][key] * sc, d)
body("tabGreeks", [
    ("par spread (bp)", *[f(G[k]["par_bp"], 2) for k in G]),
    ("approximation (bp)", *[f(G[k]["approx_bp"], 2) for k in G]),
    ("delta (shares)", *[g(k, "delta_shares") for k in G]),
    ("cash delta per 1\\,\\% spot", *[g(k, "cash_delta_1pct") for k in G]),
    ("repo01", *[g(k, "repo_01") for k in G]),
    ("OIS01", *[g(k, "ois_01") for k in G]),
    ("box01", *[g(k, "box_01") for k in G]),
    ("spread01", *[g(k, "spread_01") for k in G]),
    ("dividends $+1\\,\\%$", *[g(k, "div_1pct") for k in G]),
])
# worked example: AAPL, $10m, one year, quarterly (cash flows of the receiver, $)
cf = G["trs_gc"]["cashflows"]
body("tabCF", [(f(r["start"], 2), f(r["end"], 2), f(r["P"], 5), f(r["F_start"], 2), f(r["F_end"], 2), f(r["dividends"], 2),
                f(100 * r["fwd_rate"], 2), f(r["equity_pv"], 0), f(r["funding_pv"], 0), f(r["spread_pv"], 0)) for r in cf])
perf, fund = sum(r["equity_pv"] for r in cf), sum(r["funding_pv"] for r in cf)
mac("exQty", f(G["trs_gc"]["quantity"], 0)); mac("exPerf", f(perf, 0)); mac("exFund", f(-fund, 0))
mac("exAnn", f(G["trs_gc"]["annuity"], 0)); mac("exAnnBp", f(G["trs_gc"]["annuity"] * 1e-4, 0))
mac("exSpreadLeg", f(-sum(r["spread_pv"] for r in cf), 0)); mac("exDiff", f(perf + fund, 0))
names = list(G["trs_gc"]["scenarios"])
body("tabScen", [(n.replace("%", "\\%").replace("+", "$+$"), *[f(G[k]["scenarios"][n], 0) for k in G]) for n in names])
se = R["seasoned"]
mac("seasPv", f(se["pv"], 0)); mac("seasDelta", f(se["delta_shares"], 0)); mac("seasQty", f(se["quantity"], 0))

# ---------------------------------------------------------------- futures, basket
body("tabFut", [(x["contract"], f(x["T"], 3), f(x["fair"], 1), f(x["basis"], 1), f(100 * x["implied_repo"], 3),
                 f(100 * x["ois"], 3), f(x["fut_repo_minus_ois_bp"], 2), f(x["trs_par_bp"], 2)) for x in R["futures"]])
bk = R["basket"]
mac("basketPar", f(bk["par_bp"], 2)); mac("basketParEx", f(bk["par_ex_bynd_bp"], 2))
body("tabBasket", [(c["name"], f(100 * c["weight"], 0), f(c["par_bp"], 2), f(c["contrib_bp"], 2), f(c["repo_01"], 0),
                    f(c["div_1pct"], 1)) for c in bk["constituents"]])

# ---------------------------------------------------------------- cancellable
c = R["cancellable"]
mac("cancName", c["name"])
rows = []
for x in c["rows"]:
    for side in ["receiver", "payer"]:
        y = x[side]
        rows.append((f(x["sigma"], 1) if side == "receiver" else "", f(x["kappa"], 3) if side == "receiver" else "",
                     f(100 * x["theta"], 2) if side == "receiver" else "", f(x["plain_bp"], 1) if side == "receiver" else "",
                     side, f(1e4 * y["value_pde"], 2), f(1e4 * y["value_lsmc"], 2), f(1e4 * y["se_lsmc"], 2),
                     f((y["value_lsmc"] - y["value_pde"]) / y["se_lsmc"], 1), f(y["running_bp"], 1), f(y["fair_bp"], 1)))
body("tabCanc", rows)
rec = [x["receiver"] for x in c["rows"]]
mac("cancRecLo", f(min(y["running_bp"] for y in rec), 0)); mac("cancRecHi", f(max(y["running_bp"] for y in rec), 0))
mac("cancPlain", f(sum(x["plain_bp"] for x in c["rows"]) / len(c["rows"]), 0))
mac("cancFairLo", f(min(y["fair_bp"] for y in rec), 0)); mac("cancFairHi", f(max(y["fair_bp"] for y in rec), 0))
gaps = [(abs((x[sd]["value_lsmc"] - x[sd]["value_pde"]) / x[sd]["se_lsmc"]), x["sigma"], sd) for x in c["rows"] for sd in ("receiver", "payer")]
g = max(gaps)
mac("cancWorstGap", f(g[0], 1)); mac("cancWorstSigma", f(g[1], 1)); mac("cancWorstSide", g[2])
ck = c["check_plain"]
mac("cancClosedCheck", f"{ck['closed']:.1e}"); mac("cancPdeCheck", f"{ck['pde']:.1e}")
mac("cancLsmcCheck", f"{ck['lsmc'][0]:.1e}"); mac("cancLsmcCheckSe", f"{ck['lsmc'][1]:.1e}")

# ---------------------------------------------------------------- securities lending
d = R["seclending"]
body("tabDesk", [(x["name"], f(x["price"], 2), f(x["gross_short"], 0), f(x["net_short"], 0), f(x["internal"], 0),
                  f(x["street"], 0), f(x["market_fee_bp"], 0), f(x["street_fee_bp"], 0), f(x["naive_cost"], 0), f(x["cost"], 0),
                  f(x["lend_revenue"], 0), f(x["limited_fail"], 0)) for x in d["desk"]])
# ---------------------------------------------------------------- noise of the implied borrow from the bid-ask spread
# half bid-ask of the at-the-money C - P, divided by S T: how far the borrow can move inside the quotes
import numpy as np
import pandas as pd
odf = pd.read_csv(ROOT / "code" / "data" / "orats_20240103_subset.csv")
short, year = [], []
for n in R["repo"]["summary"]:
    g0 = odf[odf.ticker == n["name"]]
    for T, g in g0.groupby("yte"):
        S = g.stkPx.iloc[0]
        k = g.iloc[(g.strike - S).abs().argsort()[:1]]
        hs = float(((k.cAskPx - k.cBidPx) + (k.pAskPx - k.pBidPx)).iloc[0] / 2)
        band = 1e4 * hs / (S * T)
        if 0.015 < T < 1 / 12:
            short.append(band)
        elif 0.75 < T < 1.25:
            year.append(band)
mac("noiseShort", f(np.median(short), 0)); mac("noiseYear", f(np.median(year), 0))

# ---------------------------------------------------------------- QuantLib
try:
    import validate_quantlib as vq
    rows = []
    for S0, rr_, rp, years, margin in vq.CASES:
        a, b_ = vq.quantlib_trs(S0, rr_, rp, 1e6, years, margin), vq.ours(S0, rr_, rp, 1e6, years, margin)
        rows.append((f(S0, 0), f(100 * rr_, 2), f(100 * rp, 2), f(years, 2), f(1e4 * margin, 0), f(a[0], 4), f(b_[0], 4),
                     f"{abs(a[0] - b_[0]):.1e}", f(1e4 * a[1], 4), f(1e4 * b_[1], 4)))
    body("tabQL", rows)
except Exception as e:     # QuantLib not installed
    body("tabQL", [("\\multicolumn{10}{l}{QuantLib not available: " + type(e).__name__ + "}",)])

(ROOT / "rapport" / "data" / "tables.tex").write_text("% generated by code/make_tables.py\n" + "\n".join(out) + "\n", encoding="utf-8")
print("tables.tex:", len(out), "lines")
