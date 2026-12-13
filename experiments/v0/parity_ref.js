// Produces reference numbers from the v0 JavaScript engine for the Python parity tests.
const X = require('../../web/engine.js'); const fs = require('fs');
const Wt = JSON.parse(fs.readFileSync(__dirname + '/dados/weights.json'));
const spec = {W:0.1,H:0.06,sources:[{x:.25,y:.3,w:.2,h:.25,P:60},{x:.7,y:.7,w:.15,h:.2,P:40}],inlet:.5,outlet:.5,flowLpm:.5,lambda:.3,phi:.18};
const C = X.buildCase(spec, 48), out = {};
const S = X.makeState(C); for (let e = 0; e < C.E; e++) S.w[e] = C.wmax * 0.5; out.uniform = X.evaluate(C, S, .3);
for (const k of ['serp','par']) { const b = X.bestBaseline(C, k, .3); out[k] = { n: b.n, m: b.m }; }
const g = [0.0,0.40,0.70,0.31,0.76,0.30,0.67,0.47]; const r = X.grow(C, g, .3, 30); out.grow = r.m; out.growArea = r.m.area_mm2;
const d = X.design(Wt, spec); out.design = d.genome;
const rd = X.optimize(C, .3, { pop: 8, gens: 1, iters: 30, start: d.genome, sigma: 0.1, seed: 5 }); out.refined = rd.m; out.refinedG = rd.g;
const rng = X.makeRng(123); out.rng = [rng(), rng(), rng()];
out.random = X.randomSpec(X.makeRng(1000));
fs.writeFileSync(__dirname + '/../../tests/golden/parity_v0.json', JSON.stringify(out, null, 1));
console.log(JSON.stringify({ uniform: out.uniform.Tmax, serp: out.serp, par: out.par.n, grow: out.grow.Tmax, refined: out.refined.Tmax }));
