from pathlib import Path
import ast,itertools,math
from collections import Counter
import numpy as np
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
core=ast.parse(z.read('cicada_tools-main/core.py').decode());cls=next(n for n in core.body if isinstance(n,ast.ClassDef) and n.name=='RuneUtils');latin=ast.literal_eval(next(n.value for n in cls.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='_LATIN' for t in n.targets)))
idx={v:i for i,v in enumerate(latin) if len(v)==1};multi=[i for i,v in enumerate(latin) if len(v)==2]; A=np.zeros(29,int);I=A.copy();O=A.copy();X=A.copy();D=A.copy()
for i in multi:
 x,y=map(idx.get,latin[i]);A[i]=gp[x]-gp[y];I[i]=x-y;O[i]=gp[x]|gp[y];X[i]=gp[x]^gp[y];D[i]=gp[x]&gp[y]
print('label, GP, component difference, /6, index diff, mod29, OR, XOR, AND')
for i in multi:print(latin[i],gp[i],A[i],A[i]//6,I[i],A[i]%29,O[i],X[i],D[i])
print('single letter prime mod6 distribution',Counter(int(gp[i]%6) for i in idx.values()))
# exact null permutes prime assignments of the 22 single-letter symbols. The graph has components of sizes 4,2,2.
cnt=Counter(int(gp[i]%6) for i in idx.values()); numerator=0; den=math.prod(range(22-8+1,23));
for groups in itertools.product(cnt,repeat=3):
 c=cnt.copy();w=1
 for g,k in zip(groups,[4,2,2]):
  for _ in range(k):w*=max(0,c[g]);c[g]-=1
 numerator+=w
print('exact null all same mod6 within graph',numerator,den,numerator/den)
# Cipher sections: test whether digraphs predict known decryption shift on same/next rune, or shift changes.
for i in solved:
 r=raw(i); p=decode(i); m=np.isin(r,multi); shift=(r-p)%29;change=np.diff(shift,prepend=shift[0])%29
 if np.array_equal(r,p):continue
 print('solved',i,'n',len(r),'digraphs',m.sum(),'known shift same vs next, best signed prediction')
 for v in [shift,np.roll(shift,-1),change,np.roll(change,-1)]:
  best=max((int(np.sum((s*A[r][m]-v[m]+k)%29==0)),s,k) for s in [-1,1] for k in range(29)); print(best,'/',m.sum(), 'majority',max(Counter(v[m]).values()))
# check adjacency of digraphs in cipher vs solved plaintext: boundaries measured by punctuation preserved
print('section raw/decoded digraph count, digraph at word ends, start')
for i in range(18):
 for plain in ([False,True] if i in solved else [False]):
  words=[seq(w) for p,t,r in page_arrays(i,plain) for w in __import__('re').split(r'[^'+a+']+',t) if len(seq(w))]; rr=np.concatenate(words); n=np.isin(rr,multi).sum(); e=sum(w[-1] in multi for w in words);s=sum(w[0] in multi for w in words);print(i,plain,len(rr),n,len(words),e,s)
# Position-dependent keystream: operator values are read without altering checksum; after each rune they shift following runes.
ops=np.stack([A,A//6,I,O,X,D]); names=['GP difference','GP difference / 6','index difference','GP OR','GP XOR','GP AND'];
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}; pageids=[11,17,21,25,41,44];G=np.stack([P[p] for p in pageids]);w=np.array([-1,1,-1,1,-1,1]);
# Train only on solved LP1, use other known pages as calibration, with no copied plaintext output.
counts=np.ones((29,29));
for i in range(7):
 r=decode(i); np.add.at(counts,(r[:-1],r[1:]),1)
log=np.log(counts/counts.sum(1,keepdims=True)); score=lambda y:log[y[...,:-1],y[...,1:]].mean(-1)
# 3 directions of a 7x3x13 tensor; forward or backward; cumulative shifts reset at each fiber or use just preceding operator.
def models(r):
 arr=r.reshape(7,3,13); result=[]; labels=[]
 for axis in range(3):
  for rev in [False,True]:
   x=np.flip(arr,axis=axis) if rev else arr
   for oi,op in enumerate(ops):
    v=op[x]; dim=axis; z=np.zeros_like(v); sl=[slice(None)]*3; sl[dim]=slice(1,None); ss=[slice(None)]*3;ss[dim]=slice(None,-1); z[tuple(sl)]=v[tuple(ss)]
    for mode,key in [('next',z),('cumulative',np.cumsum(z,axis=axis))]:
     for sign in [-1,1]:
      y=(x+sign*key)%29; y=np.flip(y,axis=axis) if rev else y; result.append(y.ravel());labels.append((axis,rev,names[oi],mode,sign))
 return np.array(result),labels
Y,labels=models(G[0]);print('operator models per page',len(labels))
def eval_all(g):
 m=np.stack([models(r)[0] for r in g]); s=score(m); superp=score((w@gp[m].transpose(1,0,2))%29) if False else score(np.einsum('i,imn->mn',w,gp[m])%29); return s,superp
obs,ss=eval_all(G); print('raw page scores',score(G));print('best per page',[(p,labels[s.argmax()],float(s.max()),float(s.max()-score(r))) for p,r,s in zip(pageids,G,obs)]); print('best common model mean',labels[obs.mean(0).argmax()],obs.mean(0).max(),'raw mean',score(G).mean()); print('superposition best',labels[ss.argmax()],ss.max(),'baseline',score((w@gp[G])%29));print('held out solved 16,17 raw/known',[(i,float(score(raw(i))),float(score(decode(i)))) for i in [16,17]])
# F-preserving random shuffle; repeat complete search; test mean and max improvements, and superposition score
rng=np.random.default_rng(1209); B=499; hits=np.zeros(3,int); base=score(G);stats=np.array([(obs-base[:,None]).max(),(obs-base[:,None]).mean(0).max(),ss.max()]);
for j in range(B):
 g=G.copy()
 for r in g:
  ids=np.flatnonzero(r!=0);r[ids]=rng.permutation(r[ids])
 v,s=eval_all(g);bb=score(g);st=np.array([(v-bb[:,None]).max(),(v-bb[:,None]).mean(0).max(),s.max()]);hits+=st>=stats
print('full search null stats',stats,'hits',hits,'/',B)
# graph directional model: operators are moves along a cyclic 29-rune alphabet; quantify ciphertext neighbors obeying it without language model
for i in [*solved, *range(7,16)]:
 r=decode(i) if i in solved else raw(i); ids=np.flatnonzero(np.isin(r,multi));ids=ids[(ids>0)&(ids<len(r)-1)]; delta=(r[ids+1]-r[ids-1])%29; print('neighbor signed diff',i,len(ids),int(np.sum(delta==A[r[ids]]%29)),int(np.sum(delta==(-A[r[ids]])%29)))
