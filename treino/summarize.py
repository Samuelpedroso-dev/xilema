import json, glob, numpy as np
recs = [json.loads(l) for f in sorted(glob.glob('data_*.jsonl')) for l in open(f) if l.strip()]
rows = [r for f in sorted(glob.glob('eval_*.json')) for r in json.load(open(f))]
W = json.load(open('weights.json'))
conv = lambda r: r['conv']
def rel(a, b): return (1 - a / b) * 100
methods = [('Serpentina otimizada', lambda r: r['serp'], False), ('Paralelos otimizados', lambda r: r['par'], False),
           ('Genoma fixo, sem rede', lambda r: r['cst'], False), ('Projetista treinado', lambda r: r['learned'], True),
           ('Treinado e 1 geração de refino', lambda r: r['refined'], False), ('Busca evolutiva completa', lambda r: r['opt'], False)]
table = []
for name, get, me in methods:
    ms = [get(r) for r in rows]
    ok = [m for m in ms if m and m.get('ok')]
    win = None if name.startswith(('Serp', 'Para')) else 100 * np.mean([get(r)['J'] < conv(r)['J'] for r in rows])
    table.append({'name': name, 'T': float(np.mean([m['Tmax'] for m in ok])), 'dp': float(np.mean([m['dpkPa'] for m in ok])),
                  'J': float(np.mean([m['J'] for m in ok])), 'win': win, 'me': me})
L = lambda k: [rel(r[k]['Tmax'], conv(r)['Tmax']) for r in rows]
LJ = lambda k: [rel(r[k]['J'], conv(r)['J']) for r in rows]
P = [sum(s['P'] for s in r['spec']['sources']) for r in recs]
summary = {
    'nTest': len(rows), 'nTrain': len(recs) - len(rows), 'Prange': f"{min(P):.0f} a {max(P):.0f}",
    'cpuHours': sum(r['sec'] for r in recs) / 3600, 'searchSec': float(np.median([r['sec'] for r in recs])),
    'model': W['stats'],
    'learned': {'dTmaxMed': float(np.median(L('learned'))), 'dTmaxMean': float(np.mean(L('learned'))), 'dJMean': float(np.mean(LJ('learned'))),
                'dJMed': float(np.median(LJ('learned'))), 'winPct': float(100 * np.mean([r['learned']['J'] < conv(r)['J'] for r in rows])),
                'msMed': float(np.median([r['msLearned'] for r in rows])), 'msDesign': float(np.median([r['msDesign'] for r in rows]))},
    'refined': {'dJMean': float(np.mean(LJ('refined'))), 'dJMed': float(np.median(LJ('refined'))), 'dTmaxMed': float(np.median(L('refined'))),
                'winPct': float(100 * np.mean([r['refined']['J'] < conv(r)['J'] for r in rows]))},
    'const': {'dJMean': float(np.mean(LJ('cst'))), 'winPct': float(100 * np.mean([r['cst']['J'] < conv(r)['J'] for r in rows]))},
    'opt': {'dJMean': float(np.mean(LJ('opt'))), 'dTmaxMed': float(np.median(L('opt'))), 'winPct': float(100 * np.mean([r['opt']['J'] < conv(r)['J'] for r in rows]))},
    'convKinds': {k: sum(r['convKind'] == k for r in rows) for k in ('par', 'serp')},
    'regretLearnedVsOpt': float(np.mean([rel(r['opt']['J'], r['learned']['J']) for r in rows])),
}
strip = sorted(L('learned'), reverse=True)
json.dump({'summary': summary, 'table': table, 'strip': [round(v, 2) for v in strip]}, open('results.json', 'w'))
print(json.dumps(summary, indent=1))
for t in table: print(t)
