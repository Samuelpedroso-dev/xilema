/* XILEMA geo — turns a grown channel network into a printable 3D solid.
   Signed distance field on a voxel grid (the PicoGK idea), smooth unions, surface nets mesh, binary STL. */
(function (root) {
  'use strict';

  // ---------- network graph -> smoothed polylines (mm) ----------
  function polylines(C, w, q) {
    const nx = C.nx, dxm = C.dx * 1000;
    const nodeQ = new Map();
    const nb = new Map();
    const add = (a, b, ww) => { if (!nb.has(a)) nb.set(a, []); nb.get(a).push([b, ww]); };
    for (let e = 0; e < C.E; e++) if (w[e] > 0) {
      add(C.eA[e], C.eB[e], w[e] * 1000); add(C.eB[e], C.eA[e], w[e] * 1000);
      const f = q ? Math.abs(q[e]) : 0; for (const n of [C.eA[e], C.eB[e]]) nodeQ.set(n, Math.max(nodeQ.get(n) || 0, f));
    }
    const P = i => [((i % nx) + 0.5) * dxm, (Math.floor(i / nx) + 0.5) * dxm, nodeQ.get(i) || 0];
    const used = new Set(), key = (a, b) => a < b ? a + '_' + b : b + '_' + a;
    const isNode = i => nb.get(i).length !== 2 || C.isIn[i] || C.isOut[i];
    const chains = [];
    const walk = (s, first) => {
      const pts = [P(s)], ws = []; let prev = s, cur = first[0], ww = first[1];
      used.add(key(s, cur));
      for (;;) {
        pts.push(P(cur)); ws.push(ww);
        if (isNode(cur)) break;
        const nxt = nb.get(cur).find(([n]) => !used.has(key(cur, n)));
        if (!nxt) break;
        used.add(key(cur, nxt[0])); prev = cur; cur = nxt[0]; ww = nxt[1];
      }
      chains.push({ pts, ws });
    };
    for (const [i, list] of nb) if (isNode(i)) for (const nbx of list) if (!used.has(key(i, nbx[0]))) walk(i, nbx);
    for (const [i, list] of nb) for (const nbx of list) if (!used.has(key(i, nbx[0]))) walk(i, nbx); // pure loops
    return chains;
  }
  function chaikin(ch, iters) {
    let pts = ch.pts, ws = ch.ws.map((v, k) => v); // ws per segment -> per point
    let pw = pts.map((_, k) => k === 0 ? ws[0] : k === pts.length - 1 ? ws[ws.length - 1] : 0.5 * (ws[k - 1] + ws[k]));
    for (let it = 0; it < iters; it++) {
      if (pts.length < 3) break;
      const np = [pts[0]], nw = [pw[0]];
      for (let k = 0; k + 1 < pts.length; k++) {
        const a = pts[k], b = pts[k + 1], wa = pw[k], wb = pw[k + 1];
        if (k > 0) { np.push([0.75 * a[0] + 0.25 * b[0], 0.75 * a[1] + 0.25 * b[1], 0.75 * a[2] + 0.25 * b[2]]); nw.push(0.75 * wa + 0.25 * wb); }
        if (k + 2 < pts.length) { np.push([0.25 * a[0] + 0.75 * b[0], 0.25 * a[1] + 0.75 * b[1], 0.25 * a[2] + 0.75 * b[2]]); nw.push(0.25 * wa + 0.75 * wb); }
      }
      np.push(pts[pts.length - 1]); nw.push(pw[pw.length - 1]);
      pts = np; pw = nw;
    }
    return { pts, pw };
  }

  // ---------- Murray trees: one bifurcating manifold per port, feeding K points of the in-plate network ----------
  function murrayTrees(C, w, q, o, zc, W, yIn, yOut) {
    const nx = C.nx, dxm = C.dx * 1000, nodeQ = new Float64Array(C.N);
    for (let e = 0; e < C.E; e++) if (w[e] > 0) { const f = Math.abs(q[e]); nodeQ[C.eA[e]] = Math.max(nodeQ[C.eA[e]], f); nodeQ[C.eB[e]] = Math.max(nodeQ[C.eB[e]], f); }
    const segs = [], K = o.leaves;
    const side = (lo, hi, portX, portY) => {
      const pts = [];
      for (let i = 0; i < C.N; i++) { const x = ((i % nx) + 0.5) * dxm, y = (Math.floor(i / nx) + 0.5) * dxm; if (nodeQ[i] > 0 && x >= lo * W && x <= hi * W) pts.push([x, y, nodeQ[i]]); }
      if (!pts.length) return;
      // farthest-point seeds then weighted k-means
      let cen = [pts.reduce((a, p) => p[2] > a[2] ? p : a)];
      while (cen.length < Math.min(K, pts.length)) { let best = null, bd = -1; for (const p of pts) { const dd = Math.min(...cen.map(c => Math.hypot(p[0] - c[0], p[1] - c[1]))); if (dd > bd) { bd = dd; best = p; } } cen.push(best); }
      cen = cen.map(c => [c[0], c[1]]);
      for (let it = 0; it < 12; it++) {
        const acc = cen.map(() => [0, 0, 0]);
        for (const p of pts) { let bi = 0, bd = 1e9; cen.forEach((c, k) => { const dd = Math.hypot(p[0] - c[0], p[1] - c[1]); if (dd < bd) { bd = dd; bi = k; } }); const wq = Math.sqrt(p[2]); acc[bi][0] += p[0] * wq; acc[bi][1] += p[1] * wq; acc[bi][2] += wq; }
        cen = cen.map((c, k) => acc[k][2] ? [acc[k][0] / acc[k][2], acc[k][1] / acc[k][2]] : c);
      }
      // snap leaves to the nearest channel cell so they plunge into the network
      let nodes = cen.map(c => { let b = pts[0], bd = 1e9; for (const p of pts) { const dd = Math.hypot(p[0] - c[0], p[1] - c[1]); if (dd < bd) { bd = dd; b = p; } } return { x: b[0], y: b[1], r: o.leafR, n: 1, kids: [] }; });
      const leaves = nodes.length;
      // agglomerative pairing toward the port: merge the closest pair, parent pulled toward the port
      while (nodes.length > 1) {
        let bi = 0, bj = 1, bd = 1e9;
        for (let i = 0; i < nodes.length; i++) for (let j = i + 1; j < nodes.length; j++) { const dd = Math.hypot(nodes[i].x - nodes[j].x, nodes[i].y - nodes[j].y); if (dd < bd) { bd = dd; bi = i; bj = j; } }
        const A = nodes[bi], B = nodes[bj], n = A.n + B.n, f = 0.35 * n / leaves;
        const cx = (A.x * A.n + B.x * B.n) / n, cy = (A.y * A.n + B.y * B.n) / n;
        const P = { x: cx + (portX - cx) * f, y: cy + (portY - cy) * f, r: Math.cbrt(A.r ** 3 + B.r ** 3), n, kids: [A, B] };
        nodes = nodes.filter((_, k) => k !== bi && k !== bj); nodes.push(P);
      }
      const root = nodes[0];
      const zOf = nd => zc + o.lift * Math.pow(nd.n / leaves, 0.55);
      const curve = (a, b, ra, rb, ctrl) => { const S = 10; let prev = a; for (let s2 = 1; s2 <= S; s2++) { const t = s2 / S, u = 1 - t;
        const p = [u * u * a[0] + 2 * u * t * ctrl[0] + t * t * b[0], u * u * a[1] + 2 * u * t * ctrl[1] + t * t * b[1], u * u * a[2] + 2 * u * t * ctrl[2] + t * t * b[2]];
        segs.push([prev, p, ra + (rb - ra) * (s2 - 1) / S, ra + (rb - ra) * s2 / S]); prev = p; } };
      const walk = nd => { const pz = zOf(nd); for (const k of nd.kids) { const kz = k.kids.length ? zOf(k) : zc;
        curve([nd.x, nd.y, pz], [k.x, k.y, kz], nd.r, k.r, [k.x * 0.6 + nd.x * 0.4, k.y * 0.6 + nd.y * 0.4, pz]); walk(k); } };
      walk(root);
      const rz = zOf(root), px = portX < W / 2 ? 0.5 : W - 0.5;
      curve([px, portY, rz], [root.x, root.y, rz], root.r, root.r, [(px + root.x) / 2, portY, rz]);
      return { root, rz };
    };
    const a = side(0, 0.5, 0, yIn), b = side(0.5, 1, W, yOut);
    return { segs, zIn: a ? a.rz : zc, zOut: b ? b.rz : zc };
  }

  // ---------- SDF helpers ----------
  const smin = (a, b, k) => { if (k <= 0) return Math.min(a, b); const h = Math.max(k - Math.abs(a - b), 0) / k; return Math.min(a, b) - h * h * k * 0.25; };
  // rounded-slot channel around a 2D segment, half width a, half height b, centre height zc
  function slot(dxy, dz, a, b) {
    const r = Math.min(a, b), qx = dxy - a + r, qy = dz - b + r;
    return Math.hypot(Math.max(qx, 0), Math.max(qy, 0)) + Math.min(Math.max(qx, qy), 0) - r;
  }
  function roundBox(x, y, z, x0, x1, y0, y1, z0, z1, r) {
    const cx = (x0 + x1) / 2, cy = (y0 + y1) / 2, cz = (z0 + z1) / 2;
    const qx = Math.abs(x - cx) - ((x1 - x0) / 2 - r), qy = Math.abs(y - cy) - ((y1 - y0) / 2 - r), qz = Math.abs(z - cz) - ((z1 - z0) / 2 - r);
    return Math.hypot(Math.max(qx, 0), Math.max(qy, 0), Math.max(qz, 0)) + Math.min(Math.max(qx, qy, qz), 0) - r;
  }
  // cylinder along x from xa to xb (xa<xb), radius r, axis at (y0,z0)
  function cylX(x, y, z, xa, xb, y0, z0, r) {
    const dr = Math.hypot(y - y0, z - z0) - r, dx = Math.max(xa - x, x - xb);
    return Math.hypot(Math.max(dr, 0), Math.max(dx, 0)) + Math.min(Math.max(dr, dx), 0);
  }

  // ---------- build the solid ----------
  function build(C, w, o) {
    o = Object.assign({ mode: 'placa', wall: 1.2, depth: 2.0, blend: 0.8, smooth: 3, portLen: 10, voxel: 0.4, base: 1.0, widthScale: 1, corner: 1.5, lift: 12 }, o || {});
    const W = C.nx * C.dx * 1000, H = C.ny * C.dx * 1000, d = o.depth, wall = o.wall;
    const coletor = o.mode === 'coletor';
    const plateLike = o.mode === 'placa' || coletor;
    const T = plateLike ? d + 2 * wall : 0;
    const zc = plateLike ? T / 2 : o.base + wall + d / 2 - 0.25;
    // node height: big-flow vessels rise above the plate as an organic manifold (coletor mode)
    let qmax = 0; if (o.q) for (const v of o.q) qmax = Math.max(qmax, Math.abs(v));
    const lift = 0;
    const yInT = (C.inY + 0.5) * C.dx * 1000, yOutT = (C.outY + 0.5) * C.dx * 1000;
    const tree = coletor && qmax > 0 ? murrayTrees(C, w, o.q, Object.assign({ leaves: 7, leafR: 0.9 }, o), zc, W, yInT, yOutT) : null;
    const zOf = qn => { if (!lift) return zc; const s = Math.min(1, Math.max(0, (qn / qmax - 0.18) / 0.82)); return zc + lift * Math.pow(s, 0.6); };
    const chains = polylines(C, w, o.q).map(ch => ({ pts: ch.pts.map(p => [p[0], p[1], zOf(p[2])]), ws: ch.ws })).map(ch => chaikin(ch, o.smooth + (lift ? 2 : 0)));
    const yIn = (C.inY + 0.5) * C.dx * 1000, yOut = (C.outY + 0.5) * C.dx * 1000;
    const boreR = Math.min(2.2, Math.max(1.2, 1.5 * C.dx * 1000 / 2)), bossR = boreR + wall + 0.6;
    // ports become chains too (straight, wide)
    const x0p = 0.5 * C.dx * 1000, x1p = W - 0.5 * C.dx * 1000;
    const zIn = tree ? tree.zIn : zc, zOut = tree ? tree.zOut : zc;
    const ports = [{ pts: [[x0p, yIn, zIn], [-o.portLen - 2, yIn, zIn]], pw: [2 * boreR, 2 * boreR] }, { pts: [[x1p, yOut, zOut], [W + o.portLen + 2, yOut, zOut]], pw: [2 * boreR, 2 * boreR] }];
    const segs = [];
    for (const ch of chains.concat(ports)) for (let k = 0; k + 1 < ch.pts.length; k++) segs.push([ch.pts[k], ch.pts[k + 1], ch.pw[k] * o.widthScale, ch.pw[k + 1] * o.widthScale, ch === ports[0] || ch === ports[1]]);
    // grid
    const h = o.voxel, pad = 3 * h + Math.max(wall, 1);
    const zTop = plateLike ? Math.max(T, zIn + bossR, zOut + bossR, zc + (coletor ? o.lift : 0) + 4 + wall) : zc + d / 2 + wall + 0.5;
    const zBot = plateLike ? Math.min(0, zc - bossR) : 0;
    const X0 = -o.portLen - pad, Y0 = -pad, Z0 = zBot - pad;
    const NX = Math.ceil((W + 2 * o.portLen + 2 * pad) / h) + 1, NY = Math.ceil((H + 2 * pad) / h) + 1, NZ = Math.ceil((zTop - zBot + 2 * pad) / h) + 1;
    const N = NX * NY * NZ;
    const bore = new Float32Array(N).fill(1e3), outer = (o.mode === 'vasos' || coletor) ? new Float32Array(N).fill(1e3) : null;
    const idx = (i, j, k) => (k * NY + j) * NX + i;
    const kb = o.blend;
    for (const [p, q, wa, wb, isPort] of segs) {
      const amax = Math.max(Math.max(wa, wb) / 2, 2) + wall + kb + 2 * h;
      const i0 = Math.max(0, Math.floor((Math.min(p[0], q[0]) - amax - X0) / h)), i1 = Math.min(NX - 1, Math.ceil((Math.max(p[0], q[0]) + amax - X0) / h));
      const j0 = Math.max(0, Math.floor((Math.min(p[1], q[1]) - amax - Y0) / h)), j1 = Math.min(NY - 1, Math.ceil((Math.max(p[1], q[1]) + amax - Y0) / h));
      const za = p[2], zb2 = q[2];
      const liftedSeg = lift > 0 && Math.max(za, zb2) > zc + 0.5;
      const bz = (isPort ? boreR : liftedSeg ? 2.2 : d / 2) + wall + kb + 2 * h;
      const k0 = Math.max(0, Math.floor((Math.min(za, zb2) - bz - Z0) / h)), k1 = Math.min(NZ - 1, Math.ceil((Math.max(za, zb2) + bz - Z0) / h));
      const vx = q[0] - p[0], vy = q[1] - p[1], vz = zb2 - za, L2 = vx * vx + vy * vy || 1e-9, L3 = L2 + vz * vz;
      const lifted = lift > 0 && Math.max(za, zb2) > zc + 0.5;
      for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) {
        const x = X0 + i * h, y = Y0 + j * h;
        const t2 = Math.max(0, Math.min(1, ((x - p[0]) * vx + (y - p[1]) * vy) / L2));
        const dxy = Math.hypot(x - p[0] - t2 * vx, y - p[1] - t2 * vy);
        const a2 = (wa + (wb - wa) * t2) / 2;
        for (let k = k0; k <= k1; k++) {
          const z = Z0 + k * h, id = idx(i, j, k);
          let sb, so;
          if (isPort) { const dz = Math.abs(z - za); sb = Math.hypot(dxy, dz) - boreR; so = sb - wall; }
          else if (lifted) {
            const t = Math.max(0, Math.min(1, ((x - p[0]) * vx + (y - p[1]) * vy + (z - za) * vz) / L3));
            const r = Math.max(0.6, Math.sqrt(((wa + (wb - wa) * t) * d) / Math.PI) * 1.15);
            const dd = Math.hypot(x - p[0] - t * vx, y - p[1] - t * vy, z - za - t * vz);
            sb = dd - r; so = dd - r - wall;
          } else { const dz = Math.abs(z - (za + t2 * vz)); sb = slot(dxy, dz, a2, d / 2); so = slot(dxy, dz, a2 + wall, d / 2 + wall); }
          bore[id] = smin(bore[id], sb, kb * 0.5);
          if (outer && !isPort) outer[id] = smin(outer[id], so, kb);
        }
      }
    }
    if (tree) for (const [p, q, ra, rb] of tree.segs) {
      const m = Math.max(ra, rb) + wall + kb + 2 * h;
      const i0 = Math.max(0, Math.floor((Math.min(p[0], q[0]) - m - X0) / h)), i1 = Math.min(NX - 1, Math.ceil((Math.max(p[0], q[0]) + m - X0) / h));
      const j0 = Math.max(0, Math.floor((Math.min(p[1], q[1]) - m - Y0) / h)), j1 = Math.min(NY - 1, Math.ceil((Math.max(p[1], q[1]) + m - Y0) / h));
      const k0 = Math.max(0, Math.floor((Math.min(p[2], q[2]) - m - Z0) / h)), k1 = Math.min(NZ - 1, Math.ceil((Math.max(p[2], q[2]) + m - Z0) / h));
      const vx = q[0] - p[0], vy = q[1] - p[1], vz = q[2] - p[2], L = vx * vx + vy * vy + vz * vz || 1e-9;
      for (let k = k0; k <= k1; k++) for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) {
        const x = X0 + i * h, y = Y0 + j * h, z = Z0 + k * h, id = idx(i, j, k);
        const t = Math.max(0, Math.min(1, ((x - p[0]) * vx + (y - p[1]) * vy + (z - p[2]) * vz) / L));
        const dd = Math.hypot(x - p[0] - t * vx, y - p[1] - t * vy, z - p[2] - t * vz), r = ra + (rb - ra) * t;
        bore[id] = smin(bore[id], dd - r, kb * 0.4); outer[id] = smin(outer[id], dd - r - wall, kb * 1.4);
      }
    }
    // compose final field
    const F = new Float32Array(N);
    for (let k = 0; k < NZ; k++) { const z = Z0 + k * h;
      for (let j = 0; j < NY; j++) { const y = Y0 + j * h;
        for (let i = 0; i < NX; i++) { const x = X0 + i * h, id = idx(i, j, k);
          const bossA = cylX(x, y, z, -o.portLen, 1, yIn, zIn, bossR), bossB = cylX(x, y, z, W - 1, W + o.portLen, yOut, zOut, bossR);
          let solid;
          if (o.mode === 'placa') solid = smin(smin(roundBox(x, y, z, 0, W, o.wrap ? -50 : 0, o.wrap ? H + 50 : H, 0, T, Math.min(o.corner, T / 2 - 0.05)), bossA, 1.2), bossB, 1.2);
          else if (coletor) solid = smin(smin(smin(roundBox(x, y, z, 0, W, o.wrap ? -50 : 0, o.wrap ? H + 50 : H, 0, T, Math.min(o.corner, T / 2 - 0.05)), outer[id], kb * 1.5), bossA, kb), bossB, kb);
          else { solid = smin(smin(outer[id], bossA, kb), bossB, kb); if (o.base > 0) solid = smin(solid, roundBox(x, y, z, -0.5, W + 0.5, o.wrap ? -50 : -0.5, o.wrap ? H + 50 : H + 0.5, 0, o.base, 0.4), kb); }
          // open the ports: bore runs past the boss ends
          F[id] = Math.max(solid, -bore[id]);
        }
      }
    }
    // relax the field a little: removes one-voxel pinches so the mesh stays manifold
    for (let pass = 0; pass < (o.relax || 0); pass++) {
      const G = F.slice();
      for (let k = 1; k < NZ - 1; k++) for (let j = 1; j < NY - 1; j++) for (let i = 1; i < NX - 1; i++) {
        const id = idx(i, j, k);
        F[id] = 0.4 * G[id] + 0.1 * (G[id - 1] + G[id + 1] + G[id - NX] + G[id + NX] + G[id - NX * NY] + G[id + NX * NY]);
      }
    }
    let mesh;
    if (o.wrap) {
      // roll the plate around the engine axis: plate x = axis, plate y = arc length, plate z = distance out from the hot wall
      const prof = o.wrap.profile, hw = o.wrap.voxel || Math.max(h, 0.45);
      let Rmax = 0; for (let x = -o.portLen; x <= W + o.portLen; x += 1) Rmax = Math.max(Rmax, prof(Math.min(W, Math.max(0, x))));
      const Rout = Rmax + (zTop - zBot) + 3 * hw + 2;
      const AX0 = X0, ANX = Math.ceil((NX - 1) * h / hw) + 1, AN = Math.ceil(2 * Rout / hw) + 1;
      const G = new Float32Array(ANX * AN * AN);
      const sample = (x, y, z) => {
        const fi = (x - X0) / h, fj = (y - Y0) / h, fk = (z - Z0) / h;
        if (fi < 0 || fj < 0 || fk < 0 || fi >= NX - 1 || fj >= NY - 1 || fk >= NZ - 1) return 1;
        const i = fi | 0, j = fj | 0, k = fk | 0, a = fi - i, b = fj - j, c = fk - k;
        const g = (ii, jj, kk) => F[((k + kk) * NY + j + jj) * NX + i + ii];
        return (((g(0, 0, 0) * (1 - a) + g(1, 0, 0) * a) * (1 - b) + (g(0, 1, 0) * (1 - a) + g(1, 1, 0) * a) * b) * (1 - c)
              + ((g(0, 0, 1) * (1 - a) + g(1, 0, 1) * a) * (1 - b) + (g(0, 1, 1) * (1 - a) + g(1, 1, 1) * a) * b) * c);
      };
      for (let kz = 0; kz < AN; kz++) { const Z = -Rout + kz * hw;
        for (let jy = 0; jy < AN; jy++) { const Y = -Rout + jy * hw, rho = Math.hypot(Y, Z);
          let th = Math.atan2(Z, Y); if (th < 0) th += 2 * Math.PI; const v = th / (2 * Math.PI) * H;
          for (let ix = 0; ix < ANX; ix++) { const x = AX0 + ix * hw, r = prof(Math.min(W, Math.max(0, x)));
            G[(kz * AN + jy) * ANX + ix] = sample(x, v, rho - r); } } }
      mesh = surfaceNets(G, ANX, AN, AN, hw, [AX0, -Rout, -Rout]);
      // re-centre so the part lies like the plate parts: axis along x, centred on the plate footprint
      const P = mesh.positions; for (let n = 0; n < P.length; n += 3) { P[n + 1] += H / 2; P[n + 2] += Rout; }
      mesh.bounds = { W, H: 2 * Rout, T: 2 * Rout, portLen: o.portLen, wrapped: true };
      mesh.volume_mm3 = 0; for (let n = 0; n < G.length; n++) if (G[n] < 0) mesh.volume_mm3 += hw * hw * hw;
      mesh.grid = [ANX, AN, AN];
      return mesh;
    }
    mesh = surfaceNets(F, NX, NY, NZ, h, [X0, Y0, Z0]);
    mesh.bounds = { W, H, T: o.mode === 'placa' ? T : zTop, portLen: o.portLen };
    mesh.grid = [NX, NY, NZ]; if (o.debug) { mesh.F = F; mesh.org = [X0, Y0, Z0]; mesh.h = h; }
    // printable-volume estimate
    let solidVox = 0; for (let i = 0; i < N; i++) if (F[i] < 0) solidVox++;
    mesh.volume_mm3 = solidVox * h * h * h;
    return mesh;
  }

  // ---------- naive surface nets ----------
  function surfaceNets(F, NX, NY, NZ, h, org) {
    const vid = new Int32Array(NX * NY * NZ).fill(-1);
    const pos = [];
    const id = (i, j, k) => (k * NY + j) * NX + i;
    const corners = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1]];
    const edges = [[0, 1], [2, 3], [4, 5], [6, 7], [0, 2], [1, 3], [4, 6], [5, 7], [0, 4], [1, 5], [2, 6], [3, 7]];
    const v = new Float32Array(8);
    for (let k = 0; k < NZ - 1; k++) for (let j = 0; j < NY - 1; j++) for (let i = 0; i < NX - 1; i++) {
      let neg = 0;
      for (let c = 0; c < 8; c++) { const [a, b, e] = corners[c]; v[c] = F[id(i + a, j + b, k + e)]; if (v[c] < 0) neg++; }
      if (neg === 0 || neg === 8) continue;
      let sx = 0, sy = 0, sz = 0, n = 0;
      for (const [a, b] of edges) {
        if ((v[a] < 0) === (v[b] < 0)) continue;
        const t = v[a] / (v[a] - v[b]), A = corners[a], B = corners[b];
        sx += A[0] + (B[0] - A[0]) * t; sy += A[1] + (B[1] - A[1]) * t; sz += A[2] + (B[2] - A[2]) * t; n++;
      }
      vid[id(i, j, k)] = pos.length / 3;
      pos.push(org[0] + (i + sx / n) * h, org[1] + (j + sy / n) * h, org[2] + (k + sz / n) * h);
    }
    const tri = [];
    const quad = (a, b, c, d, flip) => { if (a < 0 || b < 0 || c < 0 || d < 0) return; if (flip) tri.push(a, b, c, a, c, d); else tri.push(a, c, b, a, d, c); };
    for (let k = 1; k < NZ - 1; k++) for (let j = 1; j < NY - 1; j++) for (let i = 1; i < NX - 1; i++) {
      const s = F[id(i, j, k)] < 0;
      if (i < NX - 1 && s !== (F[id(i + 1, j, k)] < 0)) quad(vid[id(i, j - 1, k - 1)], vid[id(i, j, k - 1)], vid[id(i, j, k)], vid[id(i, j - 1, k)], s);
      if (j < NY - 1 && s !== (F[id(i, j + 1, k)] < 0)) quad(vid[id(i - 1, j, k - 1)], vid[id(i - 1, j, k)], vid[id(i, j, k)], vid[id(i, j, k - 1)], s);
      if (k < NZ - 1 && s !== (F[id(i, j, k + 1)] < 0)) quad(vid[id(i - 1, j - 1, k)], vid[id(i, j - 1, k)], vid[id(i, j, k)], vid[id(i - 1, j, k)], s);
    }
    return { positions: new Float32Array(pos), indices: new Uint32Array(tri) };
  }

  // ---------- STL ----------
  function stl(mesh) {
    const P = mesh.positions, I = mesh.indices, nt = I.length / 3;
    const buf = new ArrayBuffer(84 + 50 * nt), dv = new DataView(buf);
    const head = 'XILEMA bio-inspired cold plate, units mm';
    for (let i = 0; i < head.length; i++) dv.setUint8(i, head.charCodeAt(i));
    dv.setUint32(80, nt, true);
    let o = 84;
    for (let t = 0; t < nt; t++) {
      const a = I[3 * t] * 3, b = I[3 * t + 1] * 3, c = I[3 * t + 2] * 3;
      const ux = P[b] - P[a], uy = P[b + 1] - P[a + 1], uz = P[b + 2] - P[a + 2], vx = P[c] - P[a], vy = P[c + 1] - P[a + 1], vz = P[c + 2] - P[a + 2];
      let nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx; const l = Math.hypot(nx, ny, nz) || 1;
      dv.setFloat32(o, nx / l, true); dv.setFloat32(o + 4, ny / l, true); dv.setFloat32(o + 8, nz / l, true); o += 12;
      for (const q of [a, b, c]) { dv.setFloat32(o, P[q], true); dv.setFloat32(o + 4, P[q + 1], true); dv.setFloat32(o + 8, P[q + 2], true); o += 12; }
      o += 2;
    }
    return buf;
  }

  // ---------- watertight check ----------
  function check(mesh) {
    const I = mesh.indices, m = new Map(); let bad = 0;
    for (let t = 0; t < I.length; t += 3) for (let e = 0; e < 3; e++) {
      const a = I[t + e], b = I[t + (e + 1) % 3]; const k = a < b ? a * 4294967296 + b : b * 4294967296 + a;
      m.set(k, (m.get(k) || 0) + (a < b ? 1 : 1000));
    }
    for (const v of m.values()) if (v !== 1001) bad++;
    return { triangles: I.length / 3, vertices: mesh.positions.length / 3, edges: m.size, nonManifoldOrOpen: bad };
  }

  // retry on a slightly shifted grid until the mesh is a closed 2-manifold (rare pinch points)
  function buildClean(C, w, o) {
    let best = null;
    for (let t = 0; t < 2; t++) {
      const m = build(C, w, Object.assign({}, o, { voxel: (o && o.voxel || 0.4) * (1 - 0.035 * t) }));
      m.quality = check(m);
      if (!best || m.quality.nonManifoldOrOpen < best.quality.nonManifoldOrOpen) best = m;
      if (m.quality.nonManifoldOrOpen === 0) break;
    }
    return best;
  }
  // chamber contour along the axis (x from nozzle exit to injector), all in mm
  function nozzleProfile(g) {
    const { Re, Rt, Rc, Ln, Lcv } = g;
    return x => {
      if (x <= Ln) { const t = x / Ln; return Rt + (Re - Rt) * Math.pow(1 - t, 1.6); }
      if (x <= Ln + Lcv) { const t = (x - Ln) / Lcv; return Rt + (Rc - Rt) * (0.5 - 0.5 * Math.cos(Math.PI * t)); }
      return Rc;
    };
  }
  const api = { build, buildClean, stl, check, polylines, nozzleProfile };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.XILEMA_GEO = api;
})(typeof window !== 'undefined' ? window : globalThis);
