"""Securities lending and borrowing with an inventory of shares.

A Delta One desk hedges its TRS book in the cash market: when a client receives the total return the desk buys the
stock (a long hedge, which adds to the inventory); when a client pays it, the desk sells the stock short and has to
borrow it. The inventory covers the borrow needs first (internalisation); the rest is borrowed from lenders whose
fee rises with the utilisation of the lendable supply; whatever is left of the inventory is lent out.

The fee curve of a stock is calibrated to the option-implied fee: fee(u_ref) equals the fee over GC that the options
price, u_ref being an assumed utilisation of the market's lendable supply.
    fee(u) = fee_GC + a (u / (1 - u))^p
The allocation is a linear programme (scipy.optimize.linprog, HiGHS): cheapest tranches first, under capacities.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import linprog


@dataclass
class FeeCurve:
    gc: float           # general-collateral fee (annual, as a rate on the market value)
    a: float
    p: float = 1.5

    def __call__(self, u):
        u = np.clip(np.asarray(u, float), 0.0, 0.995)
        return self.gc + self.a * (u / (1 - u)) ** self.p

    @staticmethod
    def calibrate(gc: float, implied_fee: float, u_ref: float, p: float = 1.5) -> "FeeCurve":
        a = max(implied_fee - gc, 0.0) / (u_ref / (1 - u_ref)) ** p
        return FeeCurve(gc, a, p)


@dataclass
class Tranche:
    source: str
    capacity: float      # shares
    fee: float           # annual rate


@dataclass
class Stock:
    name: str
    price: float
    lendable: float              # shares in the market's lendable supply (agency lenders)
    on_loan: float               # shares already borrowed by the rest of the market
    fee_curve: FeeCurve
    inventory: float = 0.0       # the desk's own shares (hedges of client long TRS, firm positions)

    def tranches(self, n: int = 20) -> list[Tranche]:
        """Discretise the remaining supply into n tranches priced at the marginal fee of their mid-utilisation."""
        free = max(self.lendable - self.on_loan, 0.0)
        out = []
        for i in range(n):
            u_mid = (self.on_loan + (i + 0.5) * free / n) / self.lendable
            out.append(Tranche(f"agency {i + 1}", free / n, float(self.fee_curve(u_mid))))
        return out


@dataclass
class Allocation:
    name: str
    demand: float
    internal: float
    borrowed: list = field(default_factory=list)     # (source, shares, fee)
    unfilled: float = 0.0
    lent_out: float = 0.0
    lend_fee: float = 0.0

    @property
    def blended_fee(self) -> float:
        """Average annual fee paid on the demand (internal shares cost nothing)."""
        paid = sum(s * f for _, s, f in self.borrowed)
        return paid / self.demand if self.demand > 0 else 0.0

    @property
    def street_fee(self) -> float:
        b = sum(s for _, s, _ in self.borrowed)
        return sum(s * f for _, s, f in self.borrowed) / b if b > 0 else 0.0


def allocate(stocks: dict[str, Stock], demand: dict[str, float], fail_cost: float = 5.0,
             value_limit: float | None = None) -> dict[str, Allocation]:
    """Cover each stock's borrow demand at least cost: inventory first, then agency tranches; a failed delivery costs
    fail_cost (a buy-in), which the LP only uses when the supply is exhausted.

    Without value_limit the problem separates by stock and the LP returns the greedy cheapest-first fill. With a
    balance-sheet limit on the market value borrowed from the street, the stocks compete for it: the LP gives the
    limit to the stocks where a failed delivery would cost the most per dollar.
    """
    names = [n for n in demand if demand[n] > 0]
    var_idx, cost, ub, rows = [], [], [], {}
    for n in names:
        s = stocks[n]
        srcs = [("inventory", s.inventory, 0.0)] + [(t.source, t.capacity, t.fee) for t in s.tranches()] \
            + [("fail", demand[n], fail_cost)]
        rows[n] = []
        for src, cap, fee in srcs:
            rows[n].append(len(var_idx))
            var_idx.append((n, src, fee))
            cost.append(fee)
            ub.append(cap)
    nv = len(var_idx)
    A_eq = np.zeros((len(names), nv))
    b_eq = np.zeros(len(names))
    for i, n in enumerate(names):
        A_eq[i, rows[n]] = 1.0
        b_eq[i] = demand[n]
    A_ub = b_ub = None
    if value_limit is not None:
        A_ub = np.zeros((1, nv))
        for j, (n, src, _) in enumerate(var_idx):
            if src not in ("inventory", "fail"):
                A_ub[0, j] = stocks[n].price
        b_ub = np.array([value_limit])
    # costs in dollars per year: fee x market value
    cost = [c * stocks[n].price for c, (n, _, _) in zip(cost, var_idx)]
    res = linprog(cost, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=list(zip([0.0] * nv, ub)), method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    out = {}
    for n in names:
        a = Allocation(n, demand[n], 0.0)
        for j in rows[n]:
            _, src, fee = var_idx[j]
            x = float(res.x[j])
            if x < 1e-9:
                continue
            if src == "inventory":
                a.internal = x
            elif src == "fail":
                a.unfilled = x
            else:
                a.borrowed.append((src, x, fee))
        out[n] = a
    # what is left of the inventory is lent to the street at the marginal fee of the market
    for n, s in stocks.items():
        a = out.get(n, Allocation(n, 0.0, 0.0))
        spare = s.inventory - a.internal
        if spare > 0:
            u = min((s.on_loan + spare) / s.lendable, 0.99)
            a.lent_out, a.lend_fee = spare, float(s.fee_curve(0.5 * (s.on_loan / s.lendable + u)))
        out[n] = a
    return out


# ---------------------------------------------------------------- desk book: TRS hedges -> borrow demand
@dataclass
class TRSTrade:
    name: str
    client_receives_tr: bool      # True: client long the stock synthetically, the desk hedges long
    shares: float


def hedge_needs(trades: list[TRSTrade]) -> tuple[dict[str, float], dict[str, float]]:
    """Net hedge per stock: positive = shares the desk holds, negative = shares it must borrow."""
    net: dict[str, float] = {}
    for t in trades:
        net[t.name] = net.get(t.name, 0.0) + (t.shares if t.client_receives_tr else -t.shares)
    longs = {n: v for n, v in net.items() if v > 0}
    shorts = {n: -v for n, v in net.items() if v < 0}
    return longs, shorts


# ---------------------------------------------------------------- recalls and fee shocks (Monte Carlo)
def simulate_borrow_cost(stock: Stock, borrow: float, days: int = 63, recall_prob: float = 0.01,
                         fee_vol: float = 0.6, n_paths: int = 20_000, seed: int = 3, fail_cost: float = 5.0):
    """Cost over `days` of keeping `borrow` shares borrowed when a lender may recall each day.

    The market utilisation follows a mean-reverting log-odds process (daily vol fee_vol/sqrt(252)); a recall
    forces a re-borrow at the day's marginal fee, or a buy-in at fail_cost if the supply is exhausted. Returns the
    distribution of the annualised fee actually paid.
    """
    rng = np.random.default_rng(seed)
    u0 = stock.on_loan / stock.lendable
    z = np.full(n_paths, np.log(u0 / (1 - u0)))
    z_bar = z.copy()
    locked = np.full(n_paths, float(stock.fee_curve(u0 + 0.5 * borrow / stock.lendable)))
    cost = np.zeros(n_paths)
    fails = np.zeros(n_paths)
    dt = 1 / 252
    for _ in range(days):
        z = z + 3.0 * (z_bar - z) * dt + fee_vol * np.sqrt(dt) * rng.standard_normal(n_paths)
        u = 1 / (1 + np.exp(-z))
        recall = rng.random(n_paths) < recall_prob
        room = stock.lendable * (1 - u) >= borrow
        new_fee = stock.fee_curve(np.minimum(u + borrow / stock.lendable, 0.995))
        locked = np.where(recall & room, new_fee, locked)
        fails += recall & ~room
        locked = np.where(recall & ~room, fail_cost, locked)
        cost += locked * dt
    return cost / (days * dt), fails
