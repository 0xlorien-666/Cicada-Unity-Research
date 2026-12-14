from pathlib import Path
import numpy as np
exec((Path(__file__).parent/'lp1_f_reset_audit.py').read_text().split('rng=np.random')[0])
# Compare fixed mod29 model with a reversible mod28 non-F cycle; no new key fitting.
for s in [15,11,9,13,16,17]:
 x=seq(text(s));n=len(x);i=np.arange(n);f=np.cumsum(x==0)-(x==0);cut=len(seq(D[s]['pages'][0]['text'])) if s==15 else n//2
 sh=np.choose(f%3,[-C13[i%13],-D8[i%8]+C13[i%13]-1,-D8[i%8]])
 y=np.where(x==0,0,(x+sh)%29); z=np.where(x==0,0,1+(x-1+sh)%28)
 back=np.where(z==0,0,1+(z-1-sh)%28); assert np.array_equal(back,x)
 raw=score(x); print('section',s,'n',n,'cipher F',int(sum(x==0)),'new F produced by mod29',int(sum((y==0)&(x!=0))))
 for nm,q in [('mod29',y),('mod28',z)]:
  v=score(q); print(nm,'full gain',round(float((v-raw).mean()),5),'first gain',round(float((v-raw)[:cut-2].mean()),5) if cut>=3 else None,'last gain',round(float((v-raw)[cut:].mean()),5) if cut<n-2 else None,'hits',hits(q,spans(text(s))))
 if s==15:
  # phase search only as sensitivity, not new independent validation
  q=[]
  for a in range(104):
   h=np.choose(f%3,[-C13[(i+a)%13],-D8[(i+a)%8]+C13[(i+a)%13]-1,-D8[(i+a)%8]])
   q.append(np.where(x==0,0,1+(x-1+h)%28))
  v=score(np.array(q));print('mod28 phase rank',1+sum(v[:,:cut-2].mean(1)>v[0,:cut-2].mean()),1+sum(v[:,cut:].mean(1)>v[0,cut:].mean()))
