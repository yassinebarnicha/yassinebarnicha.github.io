"""Cross-check of the bullet TRS pricer against QuantLib's EquityTotalReturnSwap (QuantLib 1.44).

QuantLib's equity leg is one cash flow N (I_T / I_0 - 1) at maturity; the interest leg pays a compounded overnight
rate plus a margin on the fixed notional N every period. That is the bullet TRS of deltaone.products with no
dividend. Flat curves: collateral (OIS) rate r, equity financing (repo) rate r_repo, both continuously compounded.
QuantLib works with dates, so the comparison uses Actual/365 Fixed, a calendar without holidays and 73-day periods
(five a year: every accrual fraction is exactly 0.2): what is left is the gap between the two implementations.
"""
import numpy as np
import QuantLib as ql

from deltaone.curves import DividendSchedule, RepoCurve, ZeroCurve
from deltaone.products import TRS, EquityMarket, price_trs


def quantlib_trs(S0, r, r_repo, notional, years, margin, freq=5):
    ql.IndexManager.instance().clearHistories()
    today = ql.Date(3, 1, 2024)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    cal = ql.NullCalendar()
    ois = ql.YieldTermStructureHandle(ql.FlatForward(today, r, dc, ql.Continuous))
    repo = ql.YieldTermStructureHandle(ql.FlatForward(today, r_repo, dc, ql.Continuous))
    divs = ql.YieldTermStructureHandle(ql.FlatForward(today, 0.0, dc, ql.Continuous))
    spot = ql.QuoteHandle(ql.SimpleQuote(S0))
    eq = ql.EquityIndex("STOCK", cal, ql.USDCurrency(), repo, divs, spot)
    eq.addFixing(today, S0)
    sofr = ql.OvernightIndex("OIS", 0, ql.USDCurrency(), cal, dc, ois)
    end = today + ql.Period(int(round(years * 365)), ql.Days)
    sched = ql.Schedule(today, end, ql.Period(int(round(365 / freq)), ql.Days), cal, ql.Unadjusted, ql.Unadjusted,
                        ql.DateGeneration.Forward, False)
    trs = ql.EquityTotalReturnSwap(ql.Swap.Payer, notional, sched, eq, sofr, dc, margin)
    trs.setPricingEngine(ql.DiscountingSwapEngine(ois))
    # QuantLib's Payer pays the equity return: flip the sign to the total-return receiver's view
    return -trs.NPV(), trs.fairMargin(), trs.equityLegNPV(), trs.interestRateLegNPV()


def ours(S0, r, r_repo, notional, years, margin, freq=5):
    t = np.array([0.0, 10.0])
    m = EquityMarket("STOCK", S0, ZeroCurve(t, np.full(2, r)), ZeroCurve(t, np.full(2, r_repo)),
                     RepoCurve(t, np.zeros(2)), DividendSchedule())
    v = price_trs(m, TRS(notional / S0, years, freq, margin, reset=False))
    return v.pv, v.par_spread, v.equity, v.funding + v.spread_leg


CASES = [(100, 0.05, 0.056, 1.0, 0.0), (100, 0.05, 0.056, 1.0, 0.004), (250, 0.04, 0.035, 2.0, -0.002), (50, 0.055, 0.12, 0.6, 0.03)]


def main():
    rows = []
    for S0, r, rr, years, margin in CASES:
        a = quantlib_trs(S0, r, rr, 1e6, years, margin)
        b = ours(S0, r, rr, 1e6, years, margin)
        rows.append((S0, r, rr, years, margin, a, b))
        print(f"S0={S0} r={r} repo={rr} T={years} margin={margin*1e4:.0f}bp | NPV QL {a[0]:12.4f} ours {b[0]:12.4f} "
              f"| fair margin QL {a[1]*1e4:9.4f}bp ours {b[1]*1e4:9.4f}bp | gap {abs(a[0]-b[0]):.2e}")
    return rows


if __name__ == "__main__":
    main()
