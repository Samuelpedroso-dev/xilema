const X=require('./engine.js');const fs=require('fs');
const [shard,count,seed0]=process.argv.slice(2).map(Number);
const out={write:s=>fs.appendFileSync(`data_${shard}.jsonl`,s)};
const done=fs.existsSync(`data_${shard}.jsonl`)?fs.readFileSync(`data_${shard}.jsonl`,'utf8').split('\n').filter(Boolean).length:0;
const r6=v=>typeof v==='number'?+v.toFixed(5):v;
for(let k=done;k<count;k++){
  const seed=seed0+k*7919;
  const spec=X.randomSpec(X.makeRng(seed));
  const C=X.buildCase(spec,48);
  const t=Date.now();
  const serp=X.bestBaseline(C,'serp',spec.lambda), par=X.bestBaseline(C,'par',spec.lambda);
  const log=[];const best=X.optimize(C,spec.lambda,{pop:8,gens:5,iters:30,seed:seed+1,log});
  const rec={id:`${shard}_${k}`,seed,spec,f:X.features(spec),serp:{n:serp&&serp.n,m:serp&&serp.m},par:{n:par&&par.n,m:par&&par.m},g:best.g,bio:best.m,evals:best.evals,log,sec:(Date.now()-t)/1000};
  out.write(JSON.stringify(rec,(k,v)=>r6(v))+'\n');
  console.log(rec.id,'serp',serp&&serp.m.J.toFixed(1),'par',par&&par.m.J.toFixed(1),'bio',best.m.J.toFixed(1),rec.sec.toFixed(1)+'s');
}
