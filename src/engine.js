/* XILEMA engine — bio-inspired cold plate morphogenesis.
   Same file runs in Node (training/validation) and in the browser (live UI). */
(function (root) {
  'use strict';

  const PHYS = {
    kPlate: 167,      // W/mK, aluminium 6061
    tPlate: 0.003,    // m
    depth: 0.002,     // channel depth, m
    mu: 0.89e-3, rho: 997, cp: 4180, kf: 0.6, Nu: 4.36,
    hAmb: 10,         // W/m2K natural convection (both faces)
  };

  function makeRng(seed) {
    let s = (seed >>> 0) || 1;
    return function () { s ^= s << 13; s >>>= 0; s ^= s >>> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };
  }

  // ---------------- grid & scenario ----------------
  function buildCase(spec, nx) {
    nx = nx || 48;
    const W = spec.W, H = spec.H;
    const dx = W / nx;
    const ny = Math.max(16, Math.min(64, Math.round(H / dx)));
    const N = nx * ny;
    const Q = new Float64Array(N);
    for (const s of spec.sources) {
      const x0 = (s.x - s.w / 2) * nx, x1 = (s.x + s.w / 2) * nx;
      const y0 = (s.y - s.h / 2) * ny, y1 = (s.y + s.h / 2) * ny;
      let area = 0; const cov = [];
      for (let y = Math.max(0, Math.floor(y0)); y < Math.min(ny, Math.ceil(y1)); y++)
        for (let x = Math.max(0, Math.floor(x0)); x < Math.min(nx, Math.ceil(x1)); x++) {
          const ox = Math.min(x + 1, x1) - Math.max(x, x0), oy = Math.min(y + 1, y1) - Math.max(y, y0);
          if (ox > 0 && oy > 0) { cov.push([y * nx + x, ox * oy]); area += ox * oy; }
        }
      for (const [i, a] of cov) Q[i] += s.P * a / area;
    }
    // edges: right and down neighbours
    const E = (nx - 1) * ny + nx * (ny - 1);
    const eA = new Int32Array(E), eB = new Int32Array(E);
    let k = 0;
    for (let y = 0; y < ny; y++) for (let x = 0; x < nx - 1; x++) { eA[k] = y * nx + x; eB[k] = y * nx + x + 1; k++; }
    for (let y = 0; y < ny - 1; y++) for (let x = 0; x < nx; x++) { eA[k] = y * nx + x; eB[k] = (y + 1) * nx + x; k++; }
    // cell -> incident edges (CSR)
    const deg = new Int32Array(N + 1);
    for (let e = 0; e < E; e++) { deg[eA[e] + 1]++; deg[eB[e] + 1]++; }
    for (let i = 0; i < N; i++) deg[i + 1] += deg[i];
    const adj = new Int32Array(2 * E), fill = deg.slice(0, N);
    for (let e = 0; e < E; e++) { adj[fill[eA[e]]++] = e; adj[fill[eB[e]]++] = e; }
    const portRows = (frac) => {
      const c = Math.round(frac * (ny - 1));
      const out = []; for (let d = -1; d <= 1; d++) { const y = Math.min(ny - 1, Math.max(0, c + d)); if (!out.includes(y)) out.push(y); }
      return out;
    };
    const inRows = portRows(spec.inlet), outRows = portRows(spec.outlet);
    const isIn = new Uint8Array(N), isOut = new Uint8Array(N);
    for (const y of inRows) isIn[y * nx] = 1;
    for (const y of outRows) isOut[y * nx + nx - 1] = 1;
    const budget = spec.phi * W * H; // channel planform area, m2
    const wmax = 0.8 * dx, wmin = 0.3e-3;
    return { spec, nx, ny, N, dx, W, H: ny * dx, Q, E, eA, eB, deg, adj, isIn, isOut,
             inY: Math.round(spec.inlet * (ny - 1)), outY: Math.round(spec.outlet * (ny - 1)),
             budget, wmax, wmin, flow: spec.flowLpm / 60000, Ptot: spec.sources.reduce((a, s) => a + s.P, 0) };
  }

  // ---------------- physics ----------------
  function edgeConductance(w, L) {
    if (w <= 0) return 0;
    const d = PHYS.depth, a = Math.min(w, d), b = Math.max(w, d);
    return a * a * a * b / (12 * PHYS.mu * L) * (1 - 0.63 * a / b);
  }

  function cg(apply, b, x, diag, tol, maxIt, fixed) {
    const n = b.length;
    const r = new Float64Array(n), z = new Float64Array(n), p = new Float64Array(n), Ap = new Float64Array(n);
    apply(x, Ap);
    let bn = 0;
    for (let i = 0; i < n; i++) { r[i] = fixed && fixed[i] ? 0 : b[i] - Ap[i]; bn += b[i] * b[i]; }
    bn = Math.sqrt(bn) || 1;
    for (let i = 0; i < n; i++) { z[i] = r[i] / diag[i]; p[i] = z[i]; }
    let rz = 0; for (let i = 0; i < n; i++) rz += r[i] * z[i];
    let it = 0;
    for (; it < maxIt; it++) {
      apply(p, Ap);
      if (fixed) for (let i = 0; i < n; i++) if (fixed[i]) Ap[i] = 0;
      let pAp = 0; for (let i = 0; i < n; i++) pAp += p[i] * Ap[i];
      if (pAp <= 0) break;
      const a = rz / pAp; let rn = 0;
      for (let i = 0; i < n; i++) { x[i] += a * p[i]; r[i] -= a * Ap[i]; rn += r[i] * r[i]; }
      if (Math.sqrt(rn) / bn < tol) break;
      for (let i = 0; i < n; i++) z[i] = r[i] / diag[i];
      let rz2 = 0; for (let i = 0; i < n; i++) rz2 += r[i] * z[i];
      const beta = rz2 / rz; rz = rz2;
      for (let i = 0; i < n; i++) p[i] = z[i] + beta * p[i];
    }
    return it;
  }

  // State holds widths per edge and warm-start fields.
  function makeState(C) {
    return { w: new Float64Array(C.E), p: new Float64Array(C.N), Ts: new Float64Array(C.N), Tf: new Float64Array(C.N),
             q: new Float64Array(C.E), G: new Float64Array(C.N), wc: new Float64Array(C.N), dp: 0, ok: false };
  }

  function solveFlow(C, S, tol) {
    const { N, E, eA, eB, isIn, isOut, dx } = C;
    const D = new Float64Array(E);
    for (let e = 0; e < E; e++) D[e] = edgeConductance(S.w[e], dx);
    const diag = new Float64Array(N);
    let Dref = 0; for (let e = 0; e < E; e++) if (D[e] > Dref) Dref = D[e];
    if (Dref === 0) { S.ok = false; return; }
    const eps = Dref * 1e-9;
    for (let e = 0; e < E; e++) { diag[eA[e]] += D[e]; diag[eB[e]] += D[e]; }
    const fixed = new Uint8Array(N);
    for (let i = 0; i < N; i++) { diag[i] += eps; if (isIn[i] || isOut[i]) fixed[i] = 1; }
    const p = S.p;
    for (let i = 0; i < N; i++) { if (isIn[i]) p[i] = 1; else if (isOut[i]) p[i] = 0; }
    const apply = (v, out) => {
      for (let i = 0; i < N; i++) out[i] = eps * v[i];
      for (let e = 0; e < E; e++) { const a = eA[e], b = eB[e], f = D[e] * (v[a] - v[b]); out[a] += f; out[b] -= f; }
    };
    const b = new Float64Array(N);
    // move Dirichlet values to rhs: solve for correction with fixed rows
    const Ap = new Float64Array(N); apply(p, Ap);
    for (let i = 0; i < N; i++) b[i] = fixed[i] ? 0 : -Ap[i];
    const dpv = new Float64Array(N);
    cg(apply, b, dpv, diag, tol || 1e-10, 4 * N, fixed);
    for (let i = 0; i < N; i++) if (!fixed[i]) p[i] += dpv[i];
    // flows at unit pressure, scale to target flow
    let Qin = 0;
    for (let e = 0; e < E; e++) {
      const a = eA[e], b2 = eB[e];
      S.q[e] = D[e] * (p[a] - p[b2]);
      if (isIn[a] && !isIn[b2]) Qin += S.q[e];
      else if (isIn[b2] && !isIn[a]) Qin -= S.q[e];
    }
    if (!(Qin > 0)) { S.ok = false; return; }
    const s = C.flow / Qin;
    for (let e = 0; e < E; e++) S.q[e] *= s;
    S.dp = s; S.ok = true;
  }

  function solveHeat(C, S, outerMax, tol, cgTol) {
    const { N, E, eA, eB, adj, deg, dx, Q, isIn } = C;
    const kc = PHYS.kPlate * PHYS.tPlate;
    const Gamb = 2 * PHYS.hAmb * dx * dx;
    const d = PHYS.depth;
    // per-cell channel width and wall conductance
    for (let i = 0; i < N; i++) {
      let wm = 0; for (let k = deg[i]; k < deg[i + 1]; k++) { const w = S.w[adj[k]]; if (w > wm) wm = w; }
      S.wc[i] = wm;
      if (wm > 0) { const Dh = 2 * wm * d / (wm + d), h = PHYS.Nu * PHYS.kf / Dh; S.G[i] = h * (wm + 2 * d) * dx; }
      else S.G[i] = 0;
    }
    // inflow heat-capacity rates per cell, topological order by pressure
    const Cin = new Float64Array(N);
    const rcp = PHYS.rho * PHYS.cp;
    for (let e = 0; e < E; e++) { const q = S.q[e]; if (q > 0) Cin[eB[e]] += rcp * q; else if (q < 0) Cin[eA[e]] -= rcp * q; }
    const order = Array.from({ length: N }, (_, i) => i).sort((a, b) => S.p[b] - S.p[a]);
    const diag = new Float64Array(N);
    for (let e = 0; e < E; e++) { diag[eA[e]] += kc; diag[eB[e]] += kc; }
    for (let i = 0; i < N; i++) diag[i] += S.G[i] + Gamb;
    const apply = (v, out) => {
      for (let i = 0; i < N; i++) out[i] = (S.G[i] + Gamb) * v[i];
      for (let e = 0; e < E; e++) { const a = eA[e], b = eB[e], f = kc * (v[a] - v[b]); out[a] += f; out[b] -= f; }
    };
    const rhs = new Float64Array(N);
    const Ts = S.Ts, Tf = S.Tf;
    let it = 0;
    for (; it < outerMax; it++) {
      // coolant sweep
      for (const i of order) {
        if (isIn[i]) { Tf[i] = 0; continue; }
        let acc = 0;
        for (let k = deg[i]; k < deg[i + 1]; k++) {
          const e = adj[k], q = S.q[e];
          if (eB[e] === i && q > 0) acc += rcp * q * Tf[eA[e]];
          else if (eA[e] === i && q < 0) acc += -rcp * q * Tf[eB[e]];
        }
        const den = Cin[i] + S.G[i];
        Tf[i] = den > 0 ? (acc + S.G[i] * Ts[i]) / den : 0;
      }
      for (let i = 0; i < N; i++) rhs[i] = Q[i] + S.G[i] * Tf[i];
      const old = Ts.slice();
      cg(apply, rhs, Ts, diag, cgTol || 1e-9, 3 * N);
      let ch = 0; for (let i = 0; i < N; i++) { const c = Math.abs(Ts[i] - old[i]); if (c > ch) ch = c; }
      if (ch < tol) break;
    }
    return it;
  }

  function metrics(C, S, lambda) {
    if (!S.ok) return { ok: false, J: 1e9 };
    let Tmax = -1e9, Tmin = 1e9, sumQT = 0, sumQ = 0, area = 0;
    for (let i = 0; i < C.N; i++) {
      const t = S.Ts[i]; if (t > Tmax) Tmax = t; if (t < Tmin) Tmin = t;
      if (C.Q[i] > 0) { sumQT += C.Q[i] * t; sumQ += C.Q[i]; }
    }
    for (let e = 0; e < C.E; e++) area += S.w[e] * C.dx;
    const dpkPa = S.dp / 1000;
    const pump = S.dp * C.flow; // W
    // outlet temperature (mixed)
    let Hout = 0, Qo = 0;
    for (let e = 0; e < C.E; e++) {
      const a = C.eA[e], b = C.eB[e], q = S.q[e];
      if (C.isOut[b] && !C.isOut[a] && q > 0) { Hout += q * S.Tf[a]; Qo += q; }
      if (C.isOut[a] && !C.isOut[b] && q < 0) { Hout += -q * S.Tf[b]; Qo += -q; }
    }
    const Tout = Qo > 0 ? Hout / Qo : 0;
    const heatToFluid = PHYS.rho * PHYS.cp * C.flow * Tout;
    const J = Tmax + lambda * dpkPa;
    return { ok: true, Tmax, spread: Tmax - Tmin, Tsrc: sumQ ? sumQT / sumQ : 0, dpkPa, pumpmW: pump * 1000,
             area_mm2: area * 1e6, Tout, captured: heatToFluid / C.Ptot, J };
  }

  function evaluate(C, S, lambda) {
    solveFlow(C, S);
    if (!S.ok) return { ok: false, J: 1e9 };
    S.Ts.fill(0); S.Tf.fill(0);
    solveHeat(C, S, 60, 1e-4);
    return metrics(C, S, lambda);
  }

  // ---------------- volume projection ----------------
  function project(C, w) {
    const target = C.budget / C.dx;
    for (let r = 0; r < 6; r++) {
      let s = 0; for (let e = 0; e < C.E; e++) s += w[e];
      if (s <= 0) return;
      const f = target / s;
      let clipped = false;
      for (let e = 0; e < C.E; e++) { w[e] *= f; if (w[e] > C.wmax) { w[e] = C.wmax; clipped = true; } }
      if (!clipped && Math.abs(f - 1) < 1e-6) return;
    }
  }

  // ---------------- conventional baselines ----------------
  function rasterPath(C, pts, w, out) {
    const { nx } = C;
    for (let k = 0; k + 1 < pts.length; k++) {
      let [x0, y0] = pts[k]; const [x1, y1] = pts[k + 1];
      while (x0 !== x1 || y0 !== y1) {
        const nx0 = x0 + Math.sign(x1 - x0) * (x0 !== x1), ny0 = y0 + (x0 === x1 ? Math.sign(y1 - y0) : 0);
        const a = y0 * nx + x0, b = ny0 * nx + nx0;
        const e = edgeIndex(C, a, b);
        out[e] = Math.max(out[e], w);
        x0 = nx0; y0 = ny0;
      }
    }
  }
  function edgeIndex(C, a, b) {
    if (a > b) { const t = a; a = b; b = t; }
    const { nx, ny } = C, ya = Math.floor(a / nx), xa = a % nx;
    if (b === a + 1) return ya * (nx - 1) + xa;
    return (nx - 1) * ny + ya * nx + xa;
  }
  function serpentine(C, passes) {
    const { nx, ny } = C, m = 1;
    const ys = []; for (let k = 0; k < passes; k++) ys.push(Math.round(m + (ny - 1 - 2 * m) * (passes === 1 ? 0.5 : k / (passes - 1))));
    const pts = [[0, C.inY], [0, ys[0]], [1, ys[0]]];
    for (let k = 0; k < passes; k++) {
      const xr = k % 2 === 0 ? nx - 2 : 1;
      pts.push([xr, ys[k]]);
      if (k + 1 < passes) pts.push([xr, ys[k + 1]]);
    }
    pts.push([nx - 1, ys[passes - 1]], [nx - 1, C.outY]);
    const w = new Float64Array(C.E); rasterPath(C, pts, 1, w);
    let L = 0; for (let e = 0; e < C.E; e++) L += w[e];
    const width = Math.min(C.wmax, C.budget / (L * C.dx));
    for (let e = 0; e < C.E; e++) w[e] *= width;
    return w;
  }
  function parallel(C, n) {
    const { nx, ny } = C, m = 1;
    const w = new Float64Array(C.E);
    const ys = []; for (let k = 0; k < n; k++) ys.push(Math.round(m + (ny - 1 - 2 * m) * (n === 1 ? 0.5 : k / (n - 1))));
    const chan = new Float64Array(C.E), man = new Float64Array(C.E);
    for (const y of ys) rasterPath(C, [[1, y], [nx - 2, y]], 1, chan);
    rasterPath(C, [[0, C.inY], [1, C.inY]], 1, man); rasterPath(C, [[1, ys[0]], [1, ys[n - 1]]], 1, man);
    rasterPath(C, [[nx - 2, ys[0]], [nx - 2, ys[n - 1]]], 1, man); rasterPath(C, [[nx - 2, C.outY], [nx - 1, C.outY]], 1, man);
    rasterPath(C, [[1, C.inY], [1, ys[0]]], 1, man); rasterPath(C, [[nx - 2, C.outY], [nx - 2, ys[0]]], 1, man);
    rasterPath(C, [[1, C.inY], [1, ys[n - 1]]], 1, man); rasterPath(C, [[nx - 2, C.outY], [nx - 2, ys[n - 1]]], 1, man);
    let Lc = 0, Lm = 0; for (let e = 0; e < C.E; e++) { if (man[e]) Lm++; else if (chan[e]) Lc++; }
    // manifold twice the channel width: wc*(Lc + 2Lm)*dx = budget
    let wc = C.budget / ((Lc + 2 * Lm) * C.dx);
    const wm = Math.min(C.wmax, 2 * wc);
    wc = Math.min(C.wmax, (C.budget / C.dx - wm * Lm) / Lc);
    for (let e = 0; e < C.E; e++) w[e] = man[e] ? wm : (chan[e] ? wc : 0);
    return w;
  }
  function bestBaseline(C, kind, lambda) {
    let best = null;
    const range = kind === 'serp' ? [3, 5, 7, 9, 11, 13, 15] : [4, 6, 8, 10, 12, 14, 16, 20];
    for (const n of range) {
      if (kind === 'serp' && n > C.ny - 2) continue;
      if (kind === 'par' && n > C.ny - 2) continue;
      const S = makeState(C);
      S.w = kind === 'serp' ? serpentine(C, n) : parallel(C, n);
      const m = evaluate(C, S, lambda);
      if (m.ok && (!best || m.J < best.m.J)) best = { n, m, S };
    }
    return best;
  }

  // ---------------- bio generator: vascular adaptation ----------------
  // Arterial tree (inlet -> tissue) and venous tree (tissue -> outlet) grow under
  // flow-shear reinforcement (Physarum/Murray) with demand set by heat ("hypoxia").
  const GENES = ['gamma', 'beta', 'delta', 'treeW', 'heatW', 'tempW', 'pexp', 'eta'];
  function decode(g) {
    return { gamma: 0.05 + 1.25 * g[0], beta: 12 * g[1], delta: 0.5 + 0.49 * g[2], treeW: 2 * g[3] * g[3], heatW: 3 * g[4], tempW: 3 * g[5],
             pexp: 1 + 4 * g[6], eta: 0.05 + 0.55 * g[7] };
  }
  // Pries-Secomb style conducted response: tissue deficit travels up- and downstream along vessels
  function conducted(C, S, M, delta) {
    const N = C.N, E = C.E;
    const order = Array.from({ length: N }, (_, i) => i).sort((a, b) => S.p[b] - S.p[a]);
    const Sd = new Float64Array(N), Su = new Float64Array(N), qin = new Float64Array(N), qout = new Float64Array(N);
    for (let e = 0; e < E; e++) { const q = S.q[e]; if (q > 0) { qout[C.eA[e]] += q; qin[C.eB[e]] += q; } else if (q < 0) { qout[C.eB[e]] -= q; qin[C.eA[e]] -= q; } }
    for (const i of order) {
      let acc = 0;
      for (let k = C.deg[i]; k < C.deg[i + 1]; k++) {
        const e = C.adj[k], q = S.q[e];
        if (C.eB[e] === i && q > 0) acc += q * Sd[C.eA[e]]; else if (C.eA[e] === i && q < 0) acc -= q * Sd[C.eB[e]];
      }
      Sd[i] = M[i] + (qin[i] > 0 ? delta * acc / qin[i] : 0);
    }
    for (let n = N - 1; n >= 0; n--) {
      const i = order[n]; let acc = 0;
      for (let k = C.deg[i]; k < C.deg[i + 1]; k++) {
        const e = C.adj[k], q = S.q[e];
        if (C.eA[e] === i && q > 0) acc += q * Su[C.eB[e]]; else if (C.eB[e] === i && q < 0) acc -= q * Su[C.eA[e]];
      }
      Su[i] = M[i] + (qout[i] > 0 ? delta * acc / qout[i] : 0);
    }
    const sig = new Float64Array(E); let m = 0;
    for (let e = 0; e < E; e++) {
      const up = S.q[e] >= 0 ? C.eA[e] : C.eB[e], dn = S.q[e] >= 0 ? C.eB[e] : C.eA[e];
      sig[e] = Su[dn] + Sd[up]; m += sig[e];
    }
    m = m / E || 1; for (let e = 0; e < E; e++) sig[e] /= m;
    return sig;
  }

  function solvePotential(C, D, src, fixed, fixedVal, x) {
    // L x = src with Dirichlet rows; warm start in x
    const { N, E, eA, eB } = C;
    const diag = new Float64Array(N);
    let Dref = 0; for (let e = 0; e < E; e++) { if (D[e] > Dref) Dref = D[e]; diag[eA[e]] += D[e]; diag[eB[e]] += D[e]; }
    const eps = Dref * 1e-10;
    for (let i = 0; i < N; i++) { diag[i] += eps; if (fixed[i]) x[i] = fixedVal[i]; }
    const apply = (v, out) => {
      for (let i = 0; i < N; i++) out[i] = eps * v[i];
      for (let e = 0; e < E; e++) { const a = eA[e], b = eB[e], f = D[e] * (v[a] - v[b]); out[a] += f; out[b] -= f; }
    };
    const Ap = new Float64Array(N); apply(x, Ap);
    const b = new Float64Array(N);
    for (let i = 0; i < N; i++) b[i] = fixed[i] ? 0 : src[i] - Ap[i];
    const dxv = new Float64Array(N);
    cg(apply, b, dxv, diag, 1e-4, 2 * N, fixed);
    for (let i = 0; i < N; i++) if (!fixed[i]) x[i] += dxv[i];
  }

  function Grower(C, genome, lambda, seed, total) {
    this.total = total || 30;
    this.C = C; this.par = decode(genome); this.lambda = lambda;
    this.S = makeState(C); this.iter = 0;
    const rng = makeRng(seed || 7);
    for (let e = 0; e < C.E; e++) this.S.w[e] = 0.8 + 0.4 * rng();
    project(C, this.S.w);
    this.floor = 0.1 * C.wmin;
    this.pa = new Float64Array(C.N); this.pv = new Float64Array(C.N);
    this.inV = new Float64Array(C.N); this.outV = new Float64Array(C.N);
    let Qs = 0; for (let i = 0; i < C.N; i++) Qs += C.Q[i];
    this.heat = new Float64Array(C.N); for (let i = 0; i < C.N; i++) this.heat[i] = C.Q[i] / (Qs || 1);
    this.demand = new Float64Array(C.N);
  }
  Grower.prototype.step = function () {
    const C = this.C, S = this.S, P = this.par, N = C.N, E = C.E;
    const D = new Float64Array(E);
    for (let e = 0; e < E; e++) D[e] = edgeConductance(Math.max(S.w[e], this.floor), C.dx);
    // real two-port flow + temperature (with floor so every cell is reachable)
    const wsave = S.w; S.w = S.w.map(v => Math.max(v, this.floor));
    solveFlow(C, S, 1e-6);
    if (S.ok) solveHeat(C, S, 4, 2e-2, 1e-5);
    S.w = wsave;
    // tissue demand: static heat map + dynamic "hypoxia" from temperature + small basal need
    let Tmin = 1e9, Tmax = -1e9;
    for (let i = 0; i < N; i++) { if (S.Ts[i] < Tmin) Tmin = S.Ts[i]; if (S.Ts[i] > Tmax) Tmax = S.Ts[i]; }
    const span = Math.max(1e-9, Tmax - Tmin);
    let dsum = 0;
    for (let i = 0; i < N; i++) {
      const hyp = Math.pow((S.Ts[i] - Tmin) / span, P.pexp);
      const d = 0.15 / N + P.heatW * this.heat[i] + P.tempW * hyp / N * 4;
      this.demand[i] = d; dsum += d;
    }
    const src = new Float64Array(N);
    // arterial: inlet held at 1, every cell withdraws its demand
    for (let i = 0; i < N; i++) { this.demand[i] /= dsum; src[i] = -this.demand[i]; }
    const fixA = C.isIn, valA = this.inV; for (let i = 0; i < N; i++) valA[i] = 0;
    solvePotential(C, D, src, fixA, valA, this.pa);
    // venous: outlet held at 0, every cell injects its demand
    for (let i = 0; i < N; i++) src[i] = this.demand[i];
    solvePotential(C, D, src, C.isOut, this.outV, this.pv);
    // stimulus: real flow amplified by local heat (angiogenesis) + arterial/venous tree flow
    const V = new Float64Array(N);
    for (let i = 0; i < N; i++) V[i] = Math.pow((S.Ts[i] - Tmin) / span, P.pexp);
    let qr = 0, tr = 0;
    const ft = new Float64Array(E);
    for (let e = 0; e < E; e++) {
      const a = C.eA[e], b = C.eB[e];
      ft[e] = Math.abs(D[e] * (this.pa[a] - this.pa[b])) + Math.abs(D[e] * (this.pv[a] - this.pv[b]));
      qr += Math.abs(S.q[e]); tr += ft[e];
    }
    qr = qr / E || 1; tr = tr / E || 1;
    const sig = S.ok ? conducted(C, S, V, P.delta) : new Float64Array(E);
    const F = new Float64Array(E); let Fm = 0;
    for (let e = 0; e < E; e++) {
      F[e] = Math.pow(Math.abs(S.q[e]) / qr * (1 + P.beta * sig[e]) + P.treeW * ft[e] / tr, P.gamma);
      Fm += F[e];
    }
    Fm /= E;
    const target = C.budget / C.dx / E;
    for (let e = 0; e < E; e++) S.w[e] = (1 - P.eta) * S.w[e] + P.eta * target * F[e] / Fm;
    // apoptosis: the manufacturability threshold rises during growth
    const ramp = Math.min(1, this.iter / (0.75 * this.total));
    const thr = this.floor + (C.wmin - this.floor) * ramp * ramp;
    for (let r = 0; r < 3; r++) {
      project(C, S.w);
      for (let e = 0; e < E; e++) if (S.w[e] < thr) S.w[e] = 0;
    }
    this.iter++;
    return true;
  };
  Grower.prototype.finalize = function () {
    const C = this.C, S = this.S;
    for (let pass = 0; pass < 3; pass++) {
      for (let e = 0; e < C.E; e++) if (S.w[e] < C.wmin) S.w[e] = 0;
      project(C, S.w);
      solveFlow(C, S);
      if (!S.ok) break;
      // regression of vessels that carry (almost) no flow
      let qm = 0; for (let e = 0; e < C.E; e++) qm = Math.max(qm, Math.abs(S.q[e]));
      let cut = 0;
      for (let e = 0; e < C.E; e++) if (S.w[e] > 0 && Math.abs(S.q[e]) < 2e-3 * qm) { S.w[e] = 0; cut++; }
      project(C, S.w);
      if (!cut) break;
    }
    for (let e = 0; e < C.E; e++) if (S.w[e] < C.wmin) S.w[e] = 0;
    return evaluate(C, S, this.lambda);
  };

  function grow(C, genome, lambda, iters, seed) {
    const g = new Grower(C, genome, lambda, seed, iters || 30);
    for (let k = 0; k < (iters || 30); k++) if (!g.step()) break;
    const m = g.finalize();
    return { m, S: g.S };
  }

  // ---------------- per-case evolutionary search (CMA-lite) ----------------
  function optimize(C, lambda, opts) {
    opts = opts || {};
    const rng = makeRng(opts.seed || 11);
    const D = GENES.length, pop = opts.pop || 8, gens = opts.gens || 6, iters = opts.iters || 40;
    let mean = opts.start ? opts.start.slice() : new Array(D).fill(0.5);
    let sig = opts.sigma || 0.25;
    const log = opts.log || null;
    let best = { g: mean.slice(), ...grow(C, mean, lambda, iters) };
    if (log) log.push([mean.slice(), best.m.J, best.m.Tmax, best.m.dpkPa]);
    let evals = 1;
    for (let gen = 0; gen < gens; gen++) {
      const cand = [];
      for (let k = 0; k < pop; k++) {
        const g = mean.map(v => Math.min(1, Math.max(0, v + sig * gauss(rng))));
        const r = grow(C, g, lambda, iters); evals++;
        if (log) log.push([g, r.m.J, r.m.Tmax, r.m.dpkPa]);
        cand.push({ g, ...r });
        if (r.m.J < best.m.J) best = { g, ...r };
      }
      cand.sort((a, b) => a.m.J - b.m.J);
      const mu = Math.max(2, pop >> 1);
      mean = new Array(D).fill(0);
      for (let k = 0; k < mu; k++) for (let d = 0; d < D; d++) mean[d] += cand[k].g[d] / mu;
      // pull toward the best found so far
      for (let d = 0; d < D; d++) mean[d] = 0.7 * mean[d] + 0.3 * best.g[d];
      sig *= 0.8;
    }
    best.evals = evals;
    return best;
  }
  function gauss(rng) { let u = 0, v = 0; while (u === 0) u = rng(); v = rng(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); }

  // ---------------- learned designer (MLP, weights injected) ----------------
  function features(spec) {
    // 8x6 normalised heat map + ports + flow + lambda + aspect + phi
    const gx = 8, gy = 6, f = new Array(gx * gy).fill(0);
    let Pt = 0;
    for (const s of spec.sources) {
      Pt += s.P;
      for (let y = 0; y < gy; y++) for (let x = 0; x < gx; x++) {
        const cx = (x + 0.5) / gx, cy = (y + 0.5) / gy;
        const ox = Math.max(0, Math.min(s.x + s.w / 2, cx + 0.5 / gx) - Math.max(s.x - s.w / 2, cx - 0.5 / gx));
        const oy = Math.max(0, Math.min(s.y + s.h / 2, cy + 0.5 / gy) - Math.max(s.y - s.h / 2, cy - 0.5 / gy));
        f[y * gx + x] += s.P * ox * oy / (s.w * s.h);
      }
    }
    for (let i = 0; i < f.length; i++) f[i] /= Pt || 1;
    const qflux = Pt / (spec.W * spec.H) / 1e4; // W/cm2
    f.push(spec.inlet, spec.outlet, Math.log(spec.flowLpm), Math.log(spec.lambda + 0.05), spec.H / spec.W, spec.phi * 5, Math.log(qflux + 1e-3),
           spec.sources.length / 4);
    return f;
  }
  function mlpPredict(Wt, x) {
    let h = x.map((v, i) => (v - Wt.mu[i]) / Wt.sd[i]);
    for (let l = 0; l < Wt.layers.length; l++) {
      const L = Wt.layers[l], out = new Array(L.b.length);
      for (let j = 0; j < L.b.length; j++) { let s = L.b[j]; for (let i = 0; i < h.length; i++) s += L.W[i][j] * h[i]; out[j] = s; }
      h = l < Wt.layers.length - 1 ? out.map(v => Math.tanh(v)) : out.map(v => 1 / (1 + Math.exp(-v)));
    }
    return h;
  }

  // learned cost model: (scenario features, genome) -> predicted log(J / J_conventional)
  function mlpRaw(Wt, x) {
    let h = x.map((v, i) => (v - Wt.mu[i]) / Wt.sd[i]);
    for (let l = 0; l < Wt.layers.length; l++) {
      const L = Wt.layers[l], n = L.b.length, out = new Array(n);
      for (let j = 0; j < n; j++) { let s = L.b[j]; for (let i = 0; i < h.length; i++) s += L.W[i][j] * h[i]; out[j] = l < Wt.layers.length - 1 ? Math.tanh(s) : s; }
      h = out;
    }
    return h[0] * Wt.ysd + Wt.ymu;
  }
  function halton(i, b) { let f = 1, r = 0; while (i > 0) { f /= b; r += f * (i % b); i = Math.floor(i / b); } return r; }
  const PRIMES = [2, 3, 5, 7, 11, 13, 17, 19];
  // the designer: score many candidate genomes with the cost model, keep the best
  function design(Wt, spec, n) {
    const f = features(spec); n = n || 2048;
    let best = null, bestY = Infinity;
    const consider = g => { const y = mlpRaw(Wt, f.concat(g)); if (y < bestY) { bestY = y; best = g; } };
    for (let i = 1; i <= n; i++) consider(PRIMES.map(p => halton(i, p)));
    const rng = makeRng(99);
    for (let k = 0; k < 256; k++) consider(best.map(v => Math.min(1, Math.max(0, v + 0.08 * gauss(rng)))));
    return { genome: best, predicted: bestY };
  }

  // designer + growth with a safety net: a disconnected or choked network falls back to the robust median genome
  function designAndGrow(Wt, spec, C, fallback, iters) {
    const d = design(Wt, spec);
    let r = grow(C, d.genome, spec.lambda, iters || 30); r.genome = d.genome; r.fellBack = false;
    if (fallback && (!r.m.ok || r.m.dpkPa > 50)) {
      const r2 = grow(C, fallback, spec.lambda, iters || 30);
      if (r2.m.J < r.m.J) { r2.genome = fallback; r2.fellBack = true; r = r2; }
    }
    return r;
  }

  // ---------------- random scenarios ----------------
  function randomSpec(rng) {
    const W = 0.06 + 0.08 * rng();
    const H = W * (0.45 + 0.55 * rng());
    const n = 1 + Math.floor(rng() * 4);
    const sources = [];
    for (let k = 0; k < n; k++) {
      const w = 0.1 + 0.25 * rng(), h = 0.1 + 0.3 * rng();
      sources.push({ x: w / 2 + 0.05 + (0.9 - w) * rng(), y: h / 2 + 0.05 + (0.9 - h) * rng(), w, h, P: 15 + 120 * rng() });
    }
    return { W, H, sources, inlet: rng(), outlet: rng(), flowLpm: 0.2 + 1.3 * rng(), lambda: [0.05, 0.3, 1, 3][Math.floor(rng() * 4)], phi: 0.12 + 0.12 * rng() };
  }

  const api = { PHYS, buildCase, makeState, evaluate, solveFlow, solveHeat, metrics, serpentine, parallel, bestBaseline,
                Grower, grow, optimize, decode, GENES, features, mlpPredict, mlpRaw, design, designAndGrow, randomSpec, makeRng, edgeIndex };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.XILEMA = api;
})(typeof window !== 'undefined' ? window : globalThis);
