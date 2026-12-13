// Held-out evaluation: every number comes from the full physics solver, never from the network.
const X = require('./engine.js'); const fs = require('fs');
const T = JSON.parse(fs.readFileSync('test_set.json')); const Wt = JSON.parse(fs.readFileSync('weights.json'));
const [part, parts] = (process.argv[2] || '0/1').split('/').map(Number);
const rows = [];
T.test.forEach((t, k) => {
  if (k % parts !== part) return;
  const C = X.buildCase(t.spec, 48), lam = t.spec.lambda;
  const t0 = Date.now(); const gl = X.design(Wt, t.spec).genome; const tD = Date.now() - t0; const dg = X.designAndGrow(Wt, t.spec, C, T.const, 30); const learned = dg.m; const ms = Date.now() - t0;
  const cst = X.grow(C, T.const, lam, 30).m;
  const ref = X.optimize(C, lam, { pop: 8, gens: 1, iters: 30, start: gl, sigma: 0.1, seed: 5 });
  const conv = [t.serp.m, t.par.m].filter(m => m && m.ok).sort((a, b) => a.J - b.J)[0];
  rows.push({ id: t.id, spec: t.spec, conv, convKind: conv === t.par.m ? 'par' : 'serp', serp: t.serp.m, par: t.par.m,
              learned, cst, refined: ref.m, refEvals: ref.evals, opt: t.opt, msLearned: ms, msDesign: tD, gLearned: gl, fellBack: dg.fellBack });
  console.error(t.id, 'conv', conv.J.toFixed(1), 'const', cst.J.toFixed(1), 'learned', learned.J.toFixed(1), 'refined', ref.m.J.toFixed(1), 'opt', t.opt.J.toFixed(1));
});
fs.writeFileSync(`eval_${part}.json`, JSON.stringify(rows));
