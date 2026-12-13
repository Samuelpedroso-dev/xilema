import json, sys
local = len(sys.argv) > 1 and sys.argv[1] == 'local'
wdir = sys.argv[2] if len(sys.argv) > 2 else '.'
src = open('page3.src.html').read()
eng, geo = open('engine.js').read(), open('geo.js').read()
assert '</script' not in eng + geo
W = json.load(open(f'{wdir}/weights.json'))
for L in W['layers']:
    L['W'] = [[round(v, 5) for v in r] for r in L['W']]; L['b'] = [round(v, 5) for v in L['b']]
W['mu'] = [round(v, 6) for v in W['mu']]; W['sd'] = [round(v, 6) for v in W['sd']]
R = json.load(open(f'{wdir}/results.json')); R = {'summary': R['summary'], 'const': json.load(open(f'{wdir}/test_set.json'))['const']}
base = 'file:///home/claude/npm3/node_modules/three/' if local else 'https://cdn.jsdelivr.net/npm/three@0.128.0/'
out = (src.replace('/*ENGINE*/', eng).replace('/*GEO*/', geo)
       .replace('/*THREE*/', base + 'build/three.min.js').replace('/*ORBIT*/', base + 'examples/js/controls/OrbitControls.js')
       .replace('/*FFLATE*/', base + 'examples/js/libs/fflate.min.js').replace('/*EXR*/', base + 'examples/js/loaders/EXRLoader.js').replace('/*GLTF*/', base + 'examples/js/loaders/GLTFLoader.js').replace('/*ASSETS*/', open('assets.json').read())
       .replace('/*WEIGHTS*/', json.dumps(W, separators=(',', ':'))).replace('/*RESULTS*/', json.dumps(R, separators=(',', ':')).replace('<', '\\u003c')))
open('index.html' if not local else 'index_local.html', 'w').write(out)
print('ok', len(out) // 1024, 'KB')
