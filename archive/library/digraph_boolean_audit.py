from pathlib import Path
import numpy as np, math, ast, itertools
from collections import Counter
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
# Extract Latin labels from the archive itself, without executing its code.
core=ast.parse(z.read('cicada_tools-main/core.py').decode()); cls=next(n for n in core.body if isinstance(n,ast.ClassDef) and n.name=='RuneUtils'); latin=ast.literal_eval(next(n.value for n in cls.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='_LATIN' for t in n.targets)))
idx={v:i for i,v in enumerate(latin) if len(v)==1}; multi=[i for i,v in enumerate(latin) if len(v)==2]; single=[i for i in range(29) if i not in multi]
ops={'OR':lambda x,y:x|y,'XOR':lambda x,y:x^y,'AND':lambda x,y:x&y,'ADD':lambda x,y:x+y}
print('DIGRAPH TABLE rune label idx GP; index OR XOR AND ADD; GP OR XOR AND ADD')
for i in multi:
 x,y=map(idx.get,latin[i]);print(a[i],latin[i],i,gp[i], [op(x,y) for op in ops.values()],[int(op(gp[x],gp[y])) for op in ops.values()])
print('matches of own rune code (mod29)')
for rep in [np.arange(29),gp]:
 for name,op in ops.items():
  print('index' if rep[1]==1 else 'GP',name,[latin[i] for i in multi if op(*(int(rep[idx[c]]) for c in latin[i]))%29==rep[i]%29])
# For each symbol form a 22-bit set of its Latin components. Ordered pair versus set ambiguity.
masks=[sum(1<<idx[c] for c in set(s)) for s in latin]; print('unique component OR masks',len(set(masks)))
# Count ambiguous expansions, and compare actual six pages and solved corpus.
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}; N=[11,17,21,25,41,44]; X=np.array([P[p] for p in N]); mask=np.isin(X,multi)
print('six pages: page, digraph count, expanded length, GP sum, expanded GP sum, expanded GP delta')
expanded=np.array([sum(int(gp[idx[c]]) for c in s) for s in latin]);
for p,r in zip(N,X):print(p,int(np.isin(r,multi).sum()),len(r)+int(np.isin(r,multi).sum()),int(gp[r].sum()),int(expanded[r].sum()),int((expanded[r]-gp[r]).sum()))
print('section digraph rates raw/decoded')
for i in range(18):
 r=raw(i);s=decode(i) if i in solved else r;print(i,len(r),round(np.isin(r,multi).mean(),4),round(np.isin(s,multi).mean(),4))
# fixed six pages, binary selector masks: test if digraph positions align or avoid one another.
rng=np.random.default_rng(20261209); hist=lambda x:np.bincount(x.sum(axis=0),minlength=7); obs=hist(mask); B=9999; h=np.array([hist(np.stack([rng.permutation(row) for row in mask])) for _ in range(B)]); score=lambda x: np.sum((x-h.mean(0))**2/(h.mean(0)+1e-9),axis=-1)
print('digraph multiplicity per column',obs.tolist(),'null mean',h.mean(0).round(3).tolist(),'p',(1+np.sum(score(h)>=score(obs)))/(B+1))
# preselect two-channel operations on 6-page alternating sum; test including full quotient/remainder rather than residue alone.
counts=np.ones((29,29))
for i in solved:
 r=decode(i);np.add.at(counts,(r[:-1],r[1:]),1)
log=np.log(counts/counts.sum(1,keepdims=True)); sc=lambda v:log[v[...,:-1],v[...,1:]].mean(-1)
w=np.array([-1,1,-1,1,-1,1]); ords=list(itertools.permutations(range(3))); names=[]
# test digit arithmetic carry and component switch, fixed alternating signs, six axis orders.
def models(x):
 v=gp[x]; q,r=np.divmod(v,29); Q=w@q;R=w@r; V=w@v
 # quotient output, carry from low digits, no-carry, and mixed channel variants
 out=[V%29, (V//29)%29, (R//29)%29, Q%29,(Q+R)%29, (Q-R)%29, (w@expanded[x])%29]
 # Compare the two possible branches from a digraph in same index space.
 first=np.array([idx[s[0]] for s in latin]);last=np.array([idx[s[-1]] for s in latin]);
 for op in [lambda a,b:a|b,lambda a,b:a^b,lambda a,b:a&b,lambda a,b:a+b]:
  t=np.arange(29);t[multi]=op(first[multi],last[multi])%29;out.append((w@t[x])%29)
 out.extend([(w@first[x])%29,(w@last[x])%29]);return np.array(out)
names=['prime residue (old)','carried high digit','carry only','uncarried high digit','high+low','high-low','expanded prime sum','digraph OR','digraph XOR','digraph AND','digraph ADD','first letter','last letter']
def evaluate(x):
 y=models(x).reshape(-1,7,3,13); return np.array([sc(y.transpose((0,)+tuple(k+1 for k in o)).reshape(-1,273)) for o in ords])
obs=evaluate(X);best=np.unravel_index(obs.argmax(),obs.shape); print('six-page model best original order by model',list(zip(names,obs[0].round(5).tolist())));print('best overall',ords[best[0]],names[best[1]],obs[best]);B=1999; hits=0; hitsfix=0;hitnew=0
for j in range(B):
 x=X.copy()
 for i in range(6):
  ids=np.flatnonzero(x[i]!=0);x[i,ids]=rng.permutation(x[i,ids])
 s=evaluate(x);hits+=s.max()>=obs.max();hitsfix+=s[best]>=obs[best];hitnew+=s[:,1:].max()>=obs[:,1:].max()
print('max model controls',hits,'/',B,'fixed winner descriptive',hitsfix,'new-only search',hitnew,'best new',np.unravel_index(obs[:,1:].argmax(),obs[:,1:].shape),obs[:,1:].max());print('solved score range',min(sc(decode(i)) for i in solved),max(sc(decode(i)) for i in solved))
# Exact information preservation for two digit representations; compare high digit known/low digit known.
print('quotient remainder pairs',len(set(zip(gp//29,gp%29))),'quotients',Counter(gp//29),'residue count',len(set(gp%29)))
# Check the seven-rune checksum columns under component expansion, OR encoding and selection.
G=X.reshape(6,7,39);print('columns page col GP sum digraph count expanded sum first GP last GP')
firstgp=np.array([gp[idx[s[0]]] for s in latin]);lastgp=np.array([gp[idx[s[-1]]] for s in latin])
for p,c in [(17,6),(25,22),(41,10),(11,15),(11,35),(25,20)]:
 x=G[N.index(p),:,c-1];print(p,c,int(gp[x].sum()),int(np.isin(x,multi).sum()),int(expanded[x].sum()),int(firstgp[x].sum()),int(lastgp[x].sum()))
# Cross-check the two Wing Tree links with fresh extraction.
from scipy.stats import hypergeom
r=np.concatenate([raw(i) for i in range(7,16)]); n=X.size; k=int(mask.sum()); K=int(np.isin(r,multi).sum());
t=''.join(p['text'] for p in d[12][1]['pages']); fragments=[seq(f) for f in t.split('.') if len(seq(f))]; hits=[(i+1,len(f),int(gp[f].sum())) for i,f in enumerate(fragments) if sp.isprime(int(gp[f].sum()))]
print('six-page total runes, digraphs, expanded letters',n,k,n+k,'Wing prime sentences',hits,'combined length',sum(h[1] for h in hits),'2029 prime index',sp.primepi(2029)); print('unsolved total/digraphs',len(r),K,'hypergeom expected',n*K/len(r),'point probability',hypergeom.pmf(k,len(r),K,n),'lower-tail probability',hypergeom.cdf(k,len(r),K,n))
