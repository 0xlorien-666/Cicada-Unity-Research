from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('H=seq(text(15))')[0])
from itertools import product
raw=D[15]['pages'][1]['text']; x=seq(raw); N=len(x)
print('page length',N,'printed lines',[len(seq(s)) for s in raw.splitlines()],'F one-based',np.where(x==0)[0]+1)
# Exact documented cipher + direct reading, with switches selected before scoring.
idx=np.arange(N); maskdict={}
def add(name,m): maskdict.setdefault(np.array(m,dtype=bool).tobytes(),(name,np.array(m,dtype=bool)))
add('direct',idx<0);add('all totient',idx>=0)
for k in range(1,N):
 add(f'totient prefix {k}',idx<k);add(f'totient suffix {k}',idx>=k)
line=np.repeat(np.arange(4),[len(seq(s)) for s in raw.splitlines()])
for b in product([0,1],repeat=4):add('line mask '+''.join(map(str,b)),np.array(b)[line])
# Switch at F; leave F unchanged in this model. The F itself marks a new block.
blocks=np.cumsum(x==0)
for b in product([0,1],repeat=4):add('F block mask '+''.join(map(str,b)),np.array(b)[blocks])
# word boundary and periodic switching; word index counts punctuation only, not line wraps.
w=[];j=0
for c in raw:
 if c in A:w.append(j)
 elif c=='-':j+=1
w=np.array(w)
for unit,groups in [('word',w),('rune',idx),('25-cell layer',idx//25)]:
 for period in ([2,3,4] if unit!='25-cell layer' else [3,4]):
  for b in product([0,1],repeat=period):add(unit+' '+''.join(map(str,b)),np.array(b)[groups%period])
# keep natural output order, try reading primes from either end of page. Offsets zero-based.
rows=[]; labels=[]
for name,m0 in maskdict.values():
 for skip in [False,True]:
  m=m0&((x!=0) if skip else True)
  for reverse in [False,True]:
   ix=idx[::-1] if reverse else idx; active=ix[m[ix]]
   for mode in ['pause','advance','restart']:
    if mode=='pause': steps=np.arange(len(active))
    elif mode=='advance':steps=np.flatnonzero(m[ix])
    else:
     u=np.flatnonzero(m[ix]); steps=np.arange(len(u))-np.maximum.accumulate(np.where(np.r_[True,np.diff(u)>1] if len(u) else np.array([],bool),np.arange(len(u)),0)) if len(u) else u
    for off in [0,55,84,232,229]:
     for sign in [-1,1]:
      k=np.zeros(N,dtype=np.int8);k[active]=sign*(P[off+steps]-1)%29
      rows.append(k);labels.append((name,skip,reverse,mode,off,sign))
K=np.array(rows,dtype=np.int8); K,i=np.unique(K,axis=0,return_index=True);labels=[labels[j] for j in i]
# same bigram model as preceding experiments, plus held-out solved controls.
def best(q):
 y=(q[:,None,:]+K[None,:,:])%29
 return score(y)
obs=best(x[None])[0]; top=np.argsort(obs)[-5:][::-1]; print('distinct key schedules',len(K),'mask count',len(maskdict),'raw',score(x));print('top',[(labels[j],float(obs[j])) for j in top]);
# Familywise test: shuffles preserve line rune inventory and F positions, apply identical schedules.
rng=np.random.default_rng(551756);groups=[np.where((line==i)&(x!=0))[0] for i in range(4)];B=400;hit=0;vals=[]
for _ in range(B//4):
 q=np.tile(x,(4,1))
 for ids in groups:q[:,ids]=rng.permuted(q[:,ids],axis=1)
 v=best(q).max(1);vals.extend(v.tolist());hit+=sum(v>=obs.max())
print('familywise line-preserving shuffle',hit,B,'mean maximum',np.mean(vals))
# Additional exact, constrained versions using standard decryption sign, prime start, forward order.
for name in ['direct','all totient','line mask 0101','line mask 1010','F block mask 0101','F block mask 1010','rune 01','rune 10']:
 m0=next((v for n,v in maskdict.values() if n==name),None)
 if m0 is None: continue
 m=m0&(x!=0); k=np.zeros(N,int);k[m]=-(P[:m.sum()]-1); print('fixed',name,'active',m.sum(),'score',score((x+k)%29))
# Positive test: artificially encrypt 76 runes of solved p57 using same line mask (F skip chosen from original ciphertext positions is not necessary here).
p=decode(17)[:N]; m=(line%2==1);k=np.zeros(N,int);k[m]=-(P[:m.sum()]-1);cipher=(p-k)%29; print('synthetic mixed positive raw',score(cipher),'known recovery',score((cipher+k)%29),'exact',np.array_equal((cipher+k)%29,p))
