"""Train the XILEMA cost model: (scenario features, growth genome) -> percentile rank of its cost among genomes for that plate.
Every row is a real physics evaluation logged during evolutionary search. Split is by plate, so test
plates are never seen. Pure numpy MLP with Adam and early stopping."""
import json, glob, hashlib, numpy as np

recs = [json.loads(l) for f in sorted(glob.glob('data_*.jsonl')) for l in open(f) if l.strip()]
recs = [r for r in recs if r['bio']['ok'] and r['par']['m'] and r['serp']['m']]
is_test = lambda r: int(hashlib.md5(r['id'].encode()).hexdigest(), 16) % 5 == 0
tr = [r for r in recs if not is_test(r)]; te = [r for r in recs if is_test(r)]

def rows(rs):
    X, Y, G = [], [], []
    for gi, r in enumerate(rs):
        Js = np.array([e[1] for e in r['log']])
        rank = (np.argsort(np.argsort(Js)) + 0.5) / len(Js)          # within-plate percentile: 0 = best genome
        for (g, J, *_), y in zip(r['log'], rank):
            X.append(r['f'] + g); Y.append(y); G.append(gi)
    return np.array(X), np.array(Y), np.array(G)

Xtr, Ytr, Gtr = rows(tr); Xte, Yte, Gte = rows(te)
mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-6; ymu, ysd = Ytr.mean(), Ytr.std()
n = lambda X: (X - mu) / sd
print(f'plates: train {len(tr)}, test {len(te)}; evaluations: train {len(Xtr)}, test {len(Xte)}')

def fwd(P, x):
    hs = [x]
    for i, (W, b) in enumerate(P):
        z = hs[-1] @ W + b; hs.append(np.tanh(z) if i < len(P) - 1 else z)
    return hs

def train(X, Y, hidden, wd, epochs, Xv=None, Yv=None, seed=0):
    rng = np.random.default_rng(seed); sizes = [X.shape[1], *hidden, 1]
    P = [[rng.normal(0, np.sqrt(1 / a), (a, b)), np.zeros(b)] for a, b in zip(sizes[:-1], sizes[1:])]
    M = [[np.zeros_like(W), np.zeros_like(b)] for W, b in P]; V = [[np.zeros_like(W), np.zeros_like(b)] for W, b in P]
    t, best, bestP, curve, Yn = 0, 1e9, None, [], ((Y - ymu) / ysd)[:, None]
    Yvn = None if Yv is None else ((Yv - ymu) / ysd)[:, None]
    for ep in range(epochs):
        lr = 2e-3 * (0.5 ** (ep / 60))
        idx = rng.permutation(len(X))
        for s in range(0, len(X), 128):
            bi = idx[s:s + 128]; hs = fwd(P, X[bi]); d = 2 * (hs[-1] - Yn[bi]) / len(bi); t += 1
            for i in range(len(P) - 1, -1, -1):
                W = P[i][0]; grads = [hs[i].T @ d + wd * W, d.sum(0)]
                if i > 0: d = (d @ W.T) * (1 - hs[i] ** 2)
                for j in range(2):
                    M[i][j] = 0.9 * M[i][j] + 0.1 * grads[j]; V[i][j] = 0.999 * V[i][j] + 0.001 * grads[j] ** 2
                    P[i][j] -= lr * (M[i][j] / (1 - 0.9 ** t)) / (np.sqrt(V[i][j] / (1 - 0.999 ** t)) + 1e-8)
        if Xv is not None:
            l = float(((fwd(P, Xv)[-1] - Yvn) ** 2).mean()); curve.append(l)
            if l < best: best, bestP = l, [[W.copy(), b.copy()] for W, b in P]
    return (bestP or P), best, curve

# choose architecture with a plate-wise validation split inside the training set
val = np.isin(Gtr, np.arange(len(tr))[::5])
results = []
for hidden, wd in [((64, 64), 1e-4), ((128, 64), 1e-4), ((64, 64), 1e-3), ((128, 64, 32), 1e-4)]:
    _, l, c = train(n(Xtr[~val]), Ytr[~val], hidden, wd, 150, n(Xtr[val]), Ytr[val])
    results.append((l, hidden, wd, int(np.argmin(c)) + 1)); print(f'{hidden} wd={wd}: val mse {l:.4f} (normalised), best epoch {int(np.argmin(c)) + 1}')
l, hidden, wd, ep = min(results)
P, _, _ = train(n(Xtr), Ytr, hidden, wd, max(ep, 20))
pred = fwd(P, n(Xte))[-1][:, 0] * ysd + ymu

def spearman(a, b):
    ra, rb = np.argsort(np.argsort(a)), np.argsort(np.argsort(b)); return float(np.corrcoef(ra, rb)[0, 1])
r2 = 1 - ((pred - Yte) ** 2).sum() / ((Yte - Yte.mean()) ** 2).sum()
rho = [spearman(pred[Gte == g], Yte[Gte == g]) for g in np.unique(Gte)]
top = np.mean([Yte[Gte == g][np.argmin(pred[Gte == g])] <= np.quantile(Yte[Gte == g], 0.25) for g in np.unique(Gte)])
print(f'test R2 {r2:.3f}; mean within-plate Spearman {np.mean(rho):.3f}; model top pick in true best quartile {100*top:.0f}% of plates')

json.dump({'mu': mu.tolist(), 'sd': sd.tolist(), 'ymu': float(ymu), 'ysd': float(ysd),
           'layers': [{'W': W.tolist(), 'b': b.tolist()} for W, b in P], 'hidden': list(hidden), 'wd': wd, 'epochs': ep,
           'stats': {'trainPlates': len(tr), 'testPlates': len(te), 'trainRows': int(len(Xtr)), 'testRows': int(len(Xte)),
                     'r2': float(r2), 'spearman': float(np.mean(rho)), 'topQuartilePct': float(100 * top), 'valMse': l}},
          open('weights.json', 'w'))
const = np.median(np.array([r['g'] for r in tr]), 0)
json.dump({'test': [{'id': r['id'], 'spec': r['spec'], 'serp': r['serp'], 'par': r['par'], 'opt': r['bio'], 'g_opt': r['g']} for r in te],
           'const': const.tolist()}, open('test_set.json', 'w'))
print('saved; chosen', hidden, wd, ep)
