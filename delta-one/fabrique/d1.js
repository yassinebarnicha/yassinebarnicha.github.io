// Delta One engine of the page: JavaScript port of code/deltaone (curves, products, risk, cancellable, seclending).
// Same formulas as the Python; the test tab of the page compares the two on the numbers of the report.
"use strict";
const D1 = (() => {
  const BP = 1e-4;
  const interp = (x, xs, ys) => {
    if (x <= xs[0]) return ys[0];
    const n = xs.length;
    if (x >= xs[n - 1]) return ys[n - 1];
    let lo = 0, hi = n - 1;
    while (hi - lo > 1) { const m = (lo + hi) >> 1; if (xs[m] <= x) lo = m; else hi = m; }
    const w = (x - xs[lo]) / (xs[hi] - xs[lo]);
    return ys[lo] + w * (ys[hi] - ys[lo]);
  };

  // ---------------------------------------------------------------- curves
  class ZeroCurve {
    constructor(t, z) { this.t = t.slice(); this.z = z.slice(); }
    zero(T) { return interp(T, this.t, this.z); }
    df(T) { return Math.exp(-this.zero(T) * T); }
    bumped(h, i = null) { const z = this.z.slice(); if (i === null) for (let k = 0; k < z.length; k++) z[k] += h; else z[i] += h; return new ZeroCurve(this.t, z); }
  }
  class RepoCurve {               // borrow fee over the box curve; linear in b(T) T between pillars
    constructor(t, b) { this.t = t.slice(); this.b = b.slice(); }
    avg(T) {
      if (T <= this.t[0]) return this.b[0];
      const bt = interp(T, this.t, this.b.map((v, i) => v * this.t[i]));
      return T >= this.t[this.t.length - 1] ? this.b[this.b.length - 1] : bt / T;
    }
    bumped(h, i = null) { const b = this.b.slice(); if (i === null) for (let k = 0; k < b.length; k++) b[k] += h; else b[i] += h; return new RepoCurve(this.t, b); }
  }
  class Dividends {
    constructor({amount = 0, first = 0, per_year = 0, scale = 1, flows = null} = {}) { Object.assign(this, {amount, first, per_year, scale, flows}); }
    cashflows(tmax) {
      if (this.flows) return this.flows.filter(([t]) => t > 0 && t <= tmax).map(([t, D]) => [t, D * this.scale]);
      if (!this.per_year || this.amount <= 0) return [];
      const out = [];
      for (let t = this.first; t <= tmax + 1e-12; t += 1 / this.per_year) if (t > 0) out.push([t, this.amount * this.scale]);
      return out;
    }
    with(o) { return new Dividends(Object.assign({}, this, o)); }
  }

  // ---------------------------------------------------------------- market of one stock
  class Market {
    constructor(o) { Object.assign(this, o); }   // name, spot, ois, box, repo, divs
    pf(t) { return this.box.df(t) * Math.exp(this.repo.avg(t) * t); }
    repoRate(t) { t = Math.max(t, 1e-8); return -Math.log(this.pf(t)) / t; }
    repoSpread(t) { t = Math.max(t, 1e-8); return this.repoRate(t) - this.ois.zero(t); }
    forward(t) {
      let pvd = 0;
      for (const [tj, D] of this.divs.cashflows(t)) pvd += D * this.pf(tj);
      return (this.spot - pvd) / this.pf(t);
    }
    with(o) { return new Market(Object.assign({}, this, o)); }
  }
  function marketFrom(DON, name) {
    const ois = new ZeroCurve(DON.ois.t, DON.ois.z), box = new ZeroCurve(DON.box.t, DON.box.z);
    if (name === "SPX") return new Market({name, spot: DON.spx.spot, ois, box, repo: new RepoCurve([0.05, 6], [0, 0]), divs: new Dividends({flows: DON.spx.flows})});
    const d = DON.names[name];
    return new Market({name, spot: d.spot, ois, box, repo: new RepoCurve(d.repo.t, d.repo.b), divs: new Dividends(d.div)});
  }

  // ---------------------------------------------------------------- TRS
  // x: {quantity, maturity, freq, spread, divPass, elapsed, fixing, accrued, reset}
  function periods(x) {
    const n = Math.round(x.maturity * x.freq), out = [];
    for (let i = 0; i < n; i++) { const a = i / x.freq, e = (i + 1) / x.freq; if (e - (x.elapsed || 0) > 1e-10) out.push([a - (x.elapsed || 0), e - (x.elapsed || 0), e - a]); }
    return out;
  }
  function priceTRS(m, x) {
    const P = t => m.ois.df(t), el = x.elapsed || 0, alpha = x.divPass == null ? 1 : x.divPass;
    const cf = m.divs.cashflows(x.maturity + 1), rows = [];
    const accr = x.accrued == null ? m.ois.zero(1e-6) : x.accrued;
    let eq = 0, fu = 0, an = 0;
    if (x.reset === false) {
      const S0 = x.fixing == null ? m.spot : x.fixing, T = x.maturity - el, PT = P(T);
      const dv = cf.filter(([t]) => t > 0 && t <= T).reduce((s, [, D]) => s + D, 0);
      eq = PT * (m.forward(T) - S0) + alpha * dv * PT;
      for (const [a, e, d] of periods(x)) {
        const Pe = P(e), f = a <= 0 ? S0 * (Math.exp(accr * -a) - Pe) : S0 * (P(a) - Pe);
        fu += f; an += S0 * d * Pe;
        rows.push({start: a, end: e, P: Pe, Fstart: S0, Fend: NaN, div: 0, eqPV: 0, fuPV: -x.quantity * f, spPV: -x.quantity * x.spread * S0 * d * Pe});
      }
      rows.push({start: 0, end: T, P: PT, Fstart: S0, Fend: m.forward(T), div: dv, eqPV: x.quantity * eq, fuPV: 0, spPV: 0, bullet: true});
    } else {
      for (const [a, e, d] of periods(x)) {
        const Pe = P(e), Fe = m.forward(e);
        let el_, fl, al, Fa;
        if (a <= 0) {
          Fa = x.fixing == null ? m.spot : x.fixing;
          el_ = Pe * Fe - Pe * Fa; fl = Fa * (Math.exp(accr * -a) - Pe); al = Fa * d * Pe;
        } else {
          const Pa = P(a); Fa = m.forward(a);
          el_ = Pe * Fe - Pe * Fa; fl = Fa * (Pa - Pe); al = Fa * d * Pe;
        }
        const dv = cf.filter(([t]) => t > Math.max(a, 0) && t <= e).reduce((s, [, D]) => s + D, 0);
        el_ += alpha * dv * Pe;
        eq += el_; fu += fl; an += al;
        rows.push({start: a, end: e, P: Pe, Fstart: Fa, Fend: Fe, div: dv, eqPV: x.quantity * el_, fuPV: -x.quantity * fl, spPV: -x.quantity * x.spread * al,
          fwdRate: (P(Math.max(a, 0)) / Pe - 1) / (e - Math.max(a, 0))});
      }
    }
    const q = x.quantity;
    return {pv: q * (eq - fu - x.spread * an), equity: q * eq, funding: -q * fu, spreadLeg: -q * x.spread * an, annuity: q * an, par: (eq - fu) / an, rows};
  }
  const parSpread = (m, T, freq = 4, alpha = 1) => priceTRS(m, {quantity: 1, maturity: T, freq, spread: 0, divPass: alpha}).par;
  function parApprox(m, T, alpha = 1) {
    const y = m.divs.cashflows(T).reduce((s, [, D]) => s + D, 0) / m.spot / T;
    return m.repoSpread(T) - (1 - alpha) * y;
  }

  // ---------------------------------------------------------------- risk
  const seasoned = (m, x) => x.fixing == null ? Object.assign({}, x, {fixing: m.spot}) : x;
  function greeks(m, x) {
    x = seasoned(m, x);
    const pv = m2 => priceTRS(m2, x).pv, v0 = pv(m), h = 0.01 * m.spot;
    const up = pv(m.with({spot: m.spot + h})), dn = pv(m.with({spot: m.spot - h}));
    return {pv: v0, deltaShares: (up - dn) / (2 * h), cashDelta: (up - dn) / 2, gamma: up - 2 * v0 + dn,
      repo01: pv(m.with({repo: m.repo.bumped(BP)})) - v0, ois01: pv(m.with({ois: m.ois.bumped(BP)})) - v0,
      box01: pv(m.with({box: m.box.bumped(BP)})) - v0, spread01: -priceTRS(m, x).annuity * BP,
      div1: pv(m.with({divs: m.divs.with({scale: m.divs.scale * 1.01})})) - v0};
  }
  function buckets(m, x, which) {
    x = seasoned(m, x);
    const v0 = priceTRS(m, x).pv, c = which === "repo" ? m.repo : m.ois;
    return c.t.map((t, i) => [t, priceTRS(m.with({[which]: c.bumped(BP, i)}), x).pv - v0]);
  }
  const SCENARIOS = [
    ["spot −20 %", {spot: 0.8}], ["spot +10 %", {spot: 1.1}], ["dividends −50 %", {div: 0.5}], ["repo special +300 bp", {repo: 0.03}],
    ["GC repo +25 bp", {repo: 0.0025}], ["rates +100 bp", {ois: 0.01, box: 0.01}], ["OIS basis +25 bp", {ois: 0.0025}],
    ["crash: spot −20 %, dividends −50 %, repo +300 bp", {spot: 0.8, div: 0.5, repo: 0.03}]];
  function shock(m, s) {
    let mm = m;
    if (s.spot) mm = mm.with({spot: mm.spot * s.spot});
    if (s.div != null) mm = mm.with({divs: mm.divs.with({scale: mm.divs.scale * s.div})});
    if (s.repo) mm = mm.with({repo: mm.repo.bumped(s.repo)});
    if (s.ois) mm = mm.with({ois: mm.ois.bumped(s.ois)});
    if (s.box) mm = mm.with({box: mm.box.bumped(s.box)});
    return mm;
  }
  function scenarios(m, x) { x = seasoned(m, x); const v0 = priceTRS(m, x).pv; return SCENARIOS.map(([k, s]) => [k, priceTRS(shock(m, s), x).pv - v0]); }

  // ---------------------------------------------------------------- futures
  function impliedRepoFromFutures(m, T, fut) {
    const cf = m.divs.cashflows(T);
    const g = R => (m.spot - cf.reduce((s, [t, D]) => s + D * Math.exp(-R * t), 0)) * Math.exp(R * T) - fut;
    let a = -0.5, b = 1.0, ga = g(a);
    for (let k = 0; k < 200; k++) { const c = 0.5 * (a + b), gc = g(c); if ((gc > 0) === (ga > 0)) { a = c; ga = gc; } else b = c; }
    return 0.5 * (a + b);
  }

  // ---------------------------------------------------------------- cancellable TRS (CIR specialness)
  function cirA(tau, x, p) {
    const k = p.kappa, th = p.theta, s = p.sigma, g = Math.sqrt(k * k + 2 * s * s), e = Math.exp(g * tau);
    const den = (g + k) * (e - 1) + 2 * g;
    const a = Math.pow(2 * g * Math.exp((k + g) * tau / 2) / den, 2 * k * th / (s * s)), b = 2 * (e - 1) / den;
    return a * Math.exp(-b * x);
  }
  function cancCoeffs(c) {
    const n = Math.round(c.maturity * c.freq), d = 1 / c.freq, t = [], cc = [], f = [], ann = [];
    for (let k = 0; k <= n; k++) t.push(k * d);
    for (let k = 0; k < n; k++) {
      const po = c.ois.df(t[k + 1]) / c.ois.df(t[k]), pb = c.box.df(t[k + 1]) / c.box.df(t[k]);
      cc.push(po / pb * Math.exp(-c.bgc * d)); f.push(1 + c.spread * d * po); ann.push(d * po);
    }
    return {n, d, t, c: cc, f, ann};
  }
  function cancClosed(c, p) {
    const k_ = cancCoeffs(c); let out = 0, pref = 1;
    for (let k = 0; k < k_.n; k++) { out += pref * (k_.c[k] * cirA(k_.t[k] + k_.d, p.x0, p) - k_.f[k] * cirA(k_.t[k], p.x0, p)); pref *= k_.c[k]; }
    return out;
  }
  function cancAnnuity(c, p) {
    const k_ = cancCoeffs(c); let out = 0, pref = 1;
    for (let k = 0; k < k_.n; k++) { out += pref * k_.ann[k] * cirA(k_.t[k], p.x0, p); pref *= k_.c[k]; }
    return out;
  }
  function thomas(a, b, c, d) {   // a: sub, b: diag, c: super (length n, a[0] and c[n-1] unused)
    const n = b.length, cp = new Float64Array(n), dp = new Float64Array(n), x = new Float64Array(n);
    cp[0] = c[0] / b[0]; dp[0] = d[0] / b[0];
    for (let i = 1; i < n; i++) { const m = b[i] - a[i] * cp[i - 1]; cp[i] = c[i] / m; dp[i] = (d[i] - a[i] * dp[i - 1]) / m; }
    x[n - 1] = dp[n - 1];
    for (let i = n - 2; i >= 0; i--) x[i] = dp[i] - cp[i] * x[i + 1];
    return x;
  }
  function cancPDE(c, p, nx = 300, ntp = 40) {
    const xmax = Math.max(5 * p.theta, 5 * p.x0, p.theta + 6 * p.sigma * Math.sqrt(Math.max(p.theta, 0.05)), 0.5);
    const h = xmax / nx, N = nx + 1, xs = Float64Array.from({length: N}, (_, i) => i * h);
    const K = cancCoeffs(c), dt = K.d / ntp;
    const lo = new Float64Array(N), di = new Float64Array(N), up = new Float64Array(N);
    for (let i = 0; i < N; i++) {
      const dr = p.kappa * (p.theta - xs[i]), df = 0.5 * p.sigma * p.sigma * xs[i];
      lo[i] = df / (h * h) - dr / (2 * h); di[i] = -2 * df / (h * h) - xs[i]; up[i] = df / (h * h) + dr / (2 * h);
    }
    di[0] = -p.kappa * p.theta / h; up[0] = p.kappa * p.theta / h; lo[0] = 0;
    const drN = p.kappa * (p.theta - xs[N - 1]);
    lo[N - 1] = drN < 0 ? -drN / h : 0; di[N - 1] = (drN < 0 ? drN / h : 0) - xs[N - 1]; up[N - 1] = 0;
    const step = (v, w, theta) => {     // (I - theta w L) v_new = (I + (1 - theta) w L) v
      const rhs = new Float64Array(N);
      for (let i = 0; i < N; i++) {
        let Lv = di[i] * v[i];
        if (i > 0) Lv += lo[i] * v[i - 1];
        if (i < N - 1) Lv += up[i] * v[i + 1];
        rhs[i] = v[i] + (1 - theta) * w * Lv;
      }
      const a = lo.map(z => -theta * w * z), b = di.map(z => 1 - theta * w * z), cc = up.map(z => -theta * w * z);
      return thomas(a, b, cc, rhs);
    };
    let U = new Float64Array(N);
    const ex = u => c.holder === "receiver" ? u.map(z => Math.max(z, 0)) : c.holder === "payer" ? u.map(z => Math.min(z, 0)) : u;
    for (let k = K.n - 1; k >= 0; k--) {
      let v = U;
      const kink = c.holder && k + 1 <= K.n - 1;
      for (let j = 0; j < ntp; j++) v = (j === 0 && kink) ? step(step(v, dt / 2, 1), dt / 2, 1) : step(v, dt, 0.5);
      U = xs.map((x, i) => K.c[k] * cirA(K.d, x, p) - K.f[k] + K.c[k] * v[i]);
      if (k >= 1) U = ex(U);
    }
    return {value: interp(p.x0, Array.from(xs), Array.from(U)), xs: Array.from(xs), U: Array.from(U)};
  }
  function cancFair(c, p, method = "pde") {
    const g = s => { const y = Object.assign({}, c, {spread: s}); return method === "closed" ? cancClosed(y, p) : cancPDE(y, p).value; };
    let a = -3, b = 3, ga = g(a);
    for (let k = 0; k < 60; k++) { const m = 0.5 * (a + b), gm = g(m); if ((gm > 0) === (ga > 0)) { a = m; ga = gm; } else b = m; }
    return 0.5 * (a + b);
  }
  // Longstaff-Schwartz with a seeded generator (xorshift + Box-Muller)
  function rng(seed) {
    let s = (seed >>> 0) || 1, spare = null;
    const u = () => { s ^= s << 13; s >>>= 0; s ^= s >>> 17; s ^= s << 5; s >>>= 0; return (s + 0.5) / 4294967296; };
    return {u, n: () => { if (spare !== null) { const z = spare; spare = null; return z; } const r = Math.sqrt(-2 * Math.log(u())), t = 2 * Math.PI * u(); spare = r * Math.sin(t); return r * Math.cos(t); },
      poisson: lam => { let k = 0, p = Math.exp(-lam), sP = p; const x = u(); while (x > sP) { k++; p *= lam / k; sP += p; } return k; }};
  }
  function cancLSMC(c, p, npaths = 20000, spp = 20, seed = 7) {
    const K = cancCoeffs(c), R = rng(seed);
    const sim = np => {
      const X = Array.from({length: K.n + 1}, () => new Float64Array(np)), I = Array.from({length: K.n}, () => new Float64Array(np));
      for (let i = 0; i < np; i++) {
        let x = p.x0; X[0][i] = x;
        for (let k = 0; k < K.n; k++) {
          const dt = K.d / spp; let acc = 0;
          for (let j = 0; j < spp; j++) {
            const xp = Math.max(x, 0);
            let xn = x + p.kappa * (p.theta - xp) * dt + p.sigma * Math.sqrt(xp * dt) * R.n();
            if (p.lam > 0) { const nj = R.poisson(p.lam * dt); for (let q = 0; q < nj; q++) xn += -p.mu_j * Math.log(R.u()); }
            acc += 0.5 * (Math.max(x, 0) + Math.max(xn, 0)) * dt; x = xn;
          }
          I[k][i] = acc; X[k + 1][i] = Math.max(x, 0);
        }
      }
      return {X, I};
    };
    const run = (np, betas) => {
      const {X, I} = sim(np), fitted = [];
      let V = new Float64Array(np);
      for (let k = K.n - 1; k >= 0; k--) {
        const hk = Float64Array.from(X[k], (x, i) => p.lam > 0 ? K.c[k] * Math.exp(-I[k][i]) - K.f[k] : K.c[k] * cirA(K.d, x, p) - K.f[k]);
        const tot = Float64Array.from(V, (v, i) => hk[i] + K.c[k] * Math.exp(-I[k][i]) * v);
        if (k >= 1 && c.holder) {
          const sc = Math.max(p.theta, 1e-3);
          let beta = betas ? betas[K.n - 1 - k] : null;
          if (!beta) {   // normal equations, cubic in x/theta
            const A = Array.from({length: 4}, () => new Float64Array(4)), y = new Float64Array(4);
            for (let i = 0; i < np; i++) { const z = X[k][i] / sc, b = [z * z * z, z * z, z, 1]; for (let r = 0; r < 4; r++) { y[r] += b[r] * tot[i]; for (let s2 = 0; s2 < 4; s2++) A[r][s2] += b[r] * b[s2]; } }
            beta = solve4(A, y); fitted.push(beta);
          }
          for (let i = 0; i < np; i++) {
            const z = X[k][i] / sc, est = beta[0] * z * z * z + beta[1] * z * z + beta[2] * z + beta[3];
            const keep = c.holder === "receiver" ? est > 0 : est < 0;
            V[i] = keep ? tot[i] : 0;
          }
        } else V = tot;
      }
      return {V, fitted};
    };
    const {fitted} = run(Math.max(npaths >> 2, 5000), null);
    const {V} = run(npaths, fitted);
    let s = 0, s2 = 0; for (const v of V) { s += v; s2 += v * v; }
    const mean = s / npaths;
    return {value: mean, se: Math.sqrt(Math.max(s2 / npaths - mean * mean, 0) / npaths)};
  }
  function solve4(A, y) {
    const n = 4, M = A.map((r, i) => [...r, y[i]]);
    for (let c = 0; c < n; c++) {
      let piv = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[piv][c])) piv = r;
      [M[c], M[piv]] = [M[piv], M[c]];
      if (Math.abs(M[c][c]) < 1e-300) continue;
      for (let r = 0; r < n; r++) if (r !== c) { const f = M[r][c] / M[c][c]; for (let k = c; k <= n; k++) M[r][k] -= f * M[c][k]; }
    }
    return M.map((r, i) => r[n] / (r[i] || 1));
  }

  // ---------------------------------------------------------------- securities lending
  const feeCurve = (gc, fee, uref, p = 1.5) => { const a = Math.max(fee - gc, 0) / Math.pow(uref / (1 - uref), p); return u => { u = Math.min(Math.max(u, 0), 0.995); return gc + a * Math.pow(u / (1 - u), p); }; };
  // Cheapest-first fill. Without a value limit this is the LP optimum (the problem separates by stock); with a limit
  // on the market value borrowed and a buy-in cost proportional to value, filling the cheapest tranches across all
  // stocks first is still optimal (every dollar not borrowed costs the same).
  function allocate(stocks, demand, valueLimit = Infinity, nTr = 20) {
    const out = {}, tr = [];
    for (const n in demand) {
      const s = stocks[n], need = demand[n], internal = Math.min(s.inventory, need);
      out[n] = {demand: need, internal, borrowed: [], unfilled: need - internal, lentOut: 0, lendFee: 0};
      const free = Math.max(s.lendable - s.onLoan, 0);
      for (let i = 0; i < nTr; i++) { const u = (s.onLoan + (i + 0.5) * free / nTr) / s.lendable; tr.push({n, cap: free / nTr, fee: s.fee(u), price: s.price}); }
    }
    tr.sort((a, b) => a.fee - b.fee);
    let room = valueLimit;
    for (const t of tr) {
      const o = out[t.n]; if (o.unfilled <= 0) continue;
      const x = Math.min(t.cap, o.unfilled, room / t.price);
      if (x <= 0) continue;
      o.borrowed.push([x, t.fee]); o.unfilled -= x; room -= x * t.price;
    }
    for (const n in stocks) {
      const s = stocks[n], o = out[n] || (out[n] = {demand: 0, internal: 0, borrowed: [], unfilled: 0, lentOut: 0, lendFee: 0});
      const spare = s.inventory - o.internal;
      if (spare > 0) { const u = Math.min((s.onLoan + spare) / s.lendable, 0.99); o.lentOut = spare; o.lendFee = s.fee(0.5 * (s.onLoan / s.lendable + u)); }
      const b = o.borrowed.reduce((a, [x]) => a + x, 0);
      o.street = b; o.streetFee = b > 0 ? o.borrowed.reduce((a, [x, f]) => a + x * f, 0) / b : 0;
      o.blended = o.demand > 0 ? o.borrowed.reduce((a, [x, f]) => a + x * f, 0) / o.demand : 0;
    }
    return out;
  }

  // ---------------------------------------------------------------- hedging strategy and taxes (Gabrielli, Pallavicini, Scoleri 2020)
  const Phi = x => {   // normal cdf (Hart / West, double precision)
    const z = Math.abs(x); let p;
    if (z > 37) p = 0;
    else {
      const e = Math.exp(-z * z / 2);
      if (z < 7.07106781186547) {
        const n = ((((((0.0352624965998911 * z + 0.700383064443688) * z + 6.37396220353165) * z + 33.912866078383) * z + 112.079291497871) * z + 221.213596169931) * z + 220.206867912376);
        const d = (((((((0.0883883476483184 * z + 1.75566716318264) * z + 16.064177579207) * z + 86.7807322029461) * z + 296.564248779674) * z + 637.333633378831) * z + 793.826512519948) * z + 440.413735824752);
        p = e * n / d;
      } else p = e / (z + 1 / (z + 2 / (z + 3 / (z + 4 / (z + 0.65))))) / 2.506628274631;
    }
    return x > 0 ? 1 - p : p;
  };
  // s: {w, fSpread, haircut, fee, rhoB, rhoI, rhoT, tau, sigma}; same formula as code/deltaone/strategies.py
  function gpsPar(m, T, freq, s) {
    const c = t => m.ois.zero(Math.max(t, 1e-8));
    const zBH = t => c(t) + s.fSpread, zSL = t => -s.haircut * (c(t) + s.fSpread) + (1 + s.haircut) * c(t) - s.fee;
    const z = t => s.w * zSL(t) + (1 - s.w) * zBH(t), rho = s.w * s.rhoB + (1 - s.w) * s.rhoI;
    const Py = t => Math.exp(-c(t) * t), Pz = t => Math.exp(-z(t) * t);
    const n = Math.round(T * freq), ts = Array.from({length: n + 1}, (_, i) => i / freq);
    let ann = 0, carry = 0, flt = 0, divq = 0, puts = 0;
    for (let i = 1; i <= n; i++) { const a = ts[i - 1], e = ts[i]; ann += (e - a) * Py(e); carry += Py(e) * (Pz(a) / Pz(e) - 1); flt += Py(e) * (Py(a) / Py(e) - 1); }
    for (const [tk, D] of m.divs.cashflows(T)) {
      let i = ts.findIndex(t => t >= tk); if (i < 1) i = 1;
      const a = ts[i - 1], e = ts[i], Fa = a <= 0 ? m.spot : m.forward(a);
      const eInv = Math.exp(s.sigma * s.sigma * a) / Fa, roll = (Py(e) / Pz(e)) / (Py(tk) / Pz(tk));
      divq += Py(tk) * D * eInv * (1 - s.rhoT - (1 - rho) * roll);
    }
    for (let i = 2; i <= n; i++) {
      const a = ts[i - 1], e = ts[i], g = m.forward(e) / m.forward(a), v = s.sigma * Math.sqrt(e - a), d1 = (Math.log(g) + 0.5 * v * v) / v;
      puts += Py(e) * (Phi(-(d1 - v)) - g * Phi(-d1));
    }
    const tobin = s.tau * (1 + puts);
    return {K: (carry - flt + divq + tobin) / ann, carry: (carry - flt) / ann, dividends: divq / ann, tobin: tobin / ann, rho};
  }

  // ---------------------------------------------------------------- collateral and valuation adjustments (Lou 2018)
  // x: {S0, M0, sigma, T, r, rs, q, rf, rb, rc, sb, sc}; coll: "csa" | "none" | "margin"; same scheme as code/deltaone/xva.py
  function xvaFullCSA(x, payer, S = x.S0, t = 0) {
    const tau = x.T - t, v = (x.M0 * x.rf * x.T + x.S0) * Math.exp(-x.r * tau) - S * Math.exp((x.rs - x.r - x.q) * tau);
    return payer ? v : -v;
  }
  function xvaSolve(x, payer, coll, nS = 300, nt = 300, width = 6) {
    const z0 = Math.log(x.S0), sd = x.sigma * Math.sqrt(x.T), n = nS + 1, h = 2 * width * sd / nS, dt = x.T / nt;
    const zs = Float64Array.from({length: n}, (_, i) => z0 - width * sd + i * h), S = zs.map(Math.exp);
    const mu = x.rs - x.q - 0.5 * x.sigma ** 2, a = 0.5 * x.sigma ** 2 / h ** 2 - mu / (2 * h), c = 0.5 * x.sigma ** 2 / h ** 2 + mu / (2 * h), b = -(x.sigma ** 2) / h ** 2;
    const sg = payer ? 1 : -1;
    const L = (t, V) => coll === "csa" ? V : coll === "none" ? new Float64Array(n) : S.map(s => sg * (x.S0 - s + x.rf * x.M0 * t));
    const step = (V, kill, s0, s1) => {   // CN step back for V_t + A V - kill V + src = 0; linear in ln S at both edges
      const rhs = new Float64Array(n), lo = -0.5 * dt * a, up = -0.5 * dt * c;
      for (let i = 1; i < n - 1; i++) rhs[i] = V[i] + 0.5 * dt * (a * V[i - 1] + b * V[i] + c * V[i + 1] - kill[i] * V[i]) + 0.5 * dt * (s0[i] + s1[i]);
      const sub = new Float64Array(n), dia = new Float64Array(n), sup = new Float64Array(n);
      for (let i = 1; i < n - 1; i++) { sub[i] = lo; dia[i] = 1 + 0.5 * dt * (-b + kill[i]); sup[i] = up; }
      // V0 - 2 V1 + V2 = 0, with V2 eliminated through row 1 (and symmetrically at the top)
      let f = 1 / sup[1]; dia[0] = 1 - f * sub[1]; sup[0] = -2 - f * dia[1]; rhs[0] = -f * rhs[1];
      f = 1 / sub[n - 2]; dia[n - 1] = 1 - f * sup[n - 2]; sub[n - 1] = -2 - f * dia[n - 2]; rhs[n - 1] = -f * rhs[n - 2];
      return thomas(sub, dia, sup, rhs);
    };
    let V = S.map(s => sg * (x.M0 * x.rf * x.T - (s - x.S0)));
    const U = [0, 1, 2, 3].map(() => new Float64Array(n)), mb = x.rb - x.r - x.sb, mc = x.rc - x.r - x.sc, zero = new Float64Array(n);
    for (let k = nt; k > 0; k--) {
      const t = k * dt, Lt = L(t, V), pos = V.map((v, i) => v - Lt[i] > 0), rw = pos.map(p => p ? x.rc : x.rb);
      let Vn;
      if (coll === "csa") Vn = step(V, new Float64Array(n).fill(x.r), zero, zero);
      else if (coll === "none") Vn = step(V, rw, zero, zero);
      else { const L1 = L(t - dt, V); Vn = step(V, rw, rw.map((r, i) => (r - x.r) * Lt[i]), rw.map((r, i) => (r - x.r) * L1[i])); }
      if (coll !== "csa") {
        const L1 = L(t - dt, Vn), w0 = S.map((s, i) => xvaFullCSA(x, payer, s, t) - Lt[i]), w1 = S.map((s, i) => xvaFullCSA(x, payer, s, t - dt) - L1[i]);
        const rates = [p => p ? x.sc : 0, p => p ? 0 : -x.sb, p => p ? mc : 0, p => p ? 0 : -mb];
        rates.forEach((fr, j) => { const r = pos.map(fr); U[j] = step(U[j], rw, r.map((v, i) => v * w0[i]), r.map((v, i) => v * w1[i])); });
      }
      V = Vn;
    }
    const at = arr => interp(z0, Array.from(zs), Array.from(arr));
    return {v: at(V), vstar: xvaFullCSA(x, payer), cva: at(U[0]), dva: at(U[1]), cfa: at(U[2]), dfa: at(U[3])};
  }

  return {ZeroCurve, RepoCurve, Dividends, Market, marketFrom, priceTRS, parSpread, parApprox, greeks, buckets, scenarios, SCENARIOS,
    impliedRepoFromFutures, cirA, cancClosed, cancPDE, cancLSMC, cancFair, cancAnnuity, feeCurve, allocate, interp, rng,
    Phi, gpsPar, xvaFullCSA, xvaSolve};
})();
if (typeof module !== "undefined") module.exports = D1;
