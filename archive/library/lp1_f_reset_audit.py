from pathlib import Path
import numpy as np
from collections import Counter
from itertools import product
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
D8=seq(D[1]['transformers'][0]['key']); C13=seq(D[5]['transformers'][0]['key'])
def spans(t):
 n=0;st=0;out=[]
 for c in t:
  if c in A:n+=1
  elif c in '-.<>':
   if n>st:out.append((st,n));st=n
 if n>st:out.append((st,n))
 return out
lex=set();bc=np.ones((29,29));tc=np.zeros((29,29,29))
for s in range(7):
 x=decode(s);lex.update(tuple(x[l:r]) for l,r in spans(text(s)) if r-l>=3);np.add.at(bc,(x[:-1],x[1:]),1);np.add.at(tc,(x[:-2],x[1:-1],x[2:]),1)
bp=bc/bc.sum(-1,keepdims=True);L=np.log((tc+8*bp[None,:,:])/(tc.sum(-1,keepdims=True)+8))
def score(x):return L[x[...,:-2],x[...,1:-1],x[...,2:]]
roman=['F','U','TH','O','R','C','G','W','H','N','I','J','EO','P','X','S','T','B','E','M','L','ING','OE','D','A','AE','Y','IA','EA']
def hits(y,sp):return [(l+1,''.join(roman[v] for v in y[l:r])) for l,r in sp if r-l>=3 and tuple(y[l:r]) in lex]
# fixed prior operation cycle; change only counters and whether F is literal. Reset immediately after each F.
models=list(product(['continuous','skipF','resetF','resetPage','resetPageSkipF','resetBoth'],[False,True]))
def apply(x,pages,markers,model):
 mode,keep=model;i=np.arange(len(x));m=np.asarray(markers,bool);f=np.cumsum(m,axis=-1)-m
 pg=np.r_[0,np.flatnonzero(np.diff(pages))+1];start=pg[pages];prev=np.maximum.accumulate(np.where(m,i+1,0),axis=-1);prev=np.concatenate([np.zeros_like(prev[...,:1]),prev[...,:-1]],axis=-1)
 if mode=='continuous':k=i
 elif mode=='skipF':k=i-f
 elif mode=='resetF':k=i-prev
 elif mode=='resetPage':k=i-start
 elif mode=='resetPageSkipF':k=i-start-(f-f[...,start])
 else:k=i-np.maximum(prev,start)
 shifts=np.choose(f%3,[-C13[k%13],-D8[k%8]+C13[k%13]-1,-D8[k%8]])
 y=(x+shifts)%29
 if keep:y=np.where(x==0,x,y)
 return y
rng=np.random.default_rng(122944)
for s in [11,13,15,8]:
 x=seq(text(s));n=len(x);pages=np.repeat(np.arange(len(D[s]['pages'])),[len(seq(p['text'])) for p in D[s]['pages']]);sp=spans(text(s));m=x==0;cut=n//2;tr=np.arange(n-2)+2<cut;te=np.arange(n-2)>=cut
 ys=np.array([apply(x,pages,m,model) for model in models]);scores=score(ys);raw=score(x);best=int(scores[:,tr].mean(1).argmax());obs=(scores[best,te]-raw[te]).mean();print('section',s,'n',n,'F',m.sum(),'raw words',hits(x,sp),'eligible',sum(r-l>=3 for l,r in sp))
 for j,mod in enumerate(models):print(' model',mod,'train gain',round(float((scores[j,tr]-raw[tr]).mean()),4),'test gain',round(float((scores[j,te]-raw[te]).mean()),4),'words',hits(ys[j],sp))
 # null randomizes marker positions within each page, holds ciphertext fixed. Reselect model on training half each time.
 B=1999;ge=0;gefixed=0;fixedobs=float((scores[0]-raw).mean());nwords=[]
 for st in range(0,B,100):
  b=min(B-st,100);q=np.zeros((b,n),bool)
  for pg in np.unique(pages):
   ix=np.flatnonzero(pages==pg);cnt=m[ix].sum()
   if cnt:q[np.arange(b)[:,None],ix[np.argpartition(rng.random((b,len(ix))),cnt-1,axis=1)[:,:cnt]]]=True
  yy=np.array([apply(x,pages,q,mod) for mod in models]);v=score(yy);sel=v[:,:,tr].mean(2).argmax(0);gain=(v[sel,np.arange(b)][:,te]-raw[te]).mean(1);ge+=sum(gain>=obs-1e-12);gefixed+=sum((v[0]-raw).mean(1)>=fixedobs-1e-12)
 print(' SELECTED',models[best],'heldout gain',round(float(obs),5),'reselected null tail',(1+ge)/(B+1),'fixed full tail',(1+gefixed)/(B+1))
 if s==11:
  print(' MAYFLY fixed per-page:')
  for pg,p in enumerate(D[s]['pages']):
   ix=np.flatnonzero(pages==pg);q=ix[:-2];print(p['number'],'runes',len(ix),'F',m[ix].sum(),'gain',round(float((scores[0,q]-raw[q]).mean()),5),'words',[(l,w) for l,w in hits(ys[0],sp) if ix[0]<=l-1<=ix[-1]])
 if s==13:
  l,r=1051,1055;f=np.flatnonzero(m);print(' EDIT nearest F section 1-based',int(f[f<l][-1]+1),int(f[f>=r][0]+1),'distances',l-f[f<l][-1],f[f>=r][0]-(r-1));p=D[s]['pages'][4];print(' PAGE',p['number'],'lines lengths',[len(seq(v)) for v in p['text'].splitlines()]);i=np.arange(n);base=(x-D8[i%8]+C13[i%13]-1)%29;print(' EDIT fixed hits',hits(base,sp));print(' EDIT key indices',list(zip((i[l:r]%8).tolist(),(i[l:r]%13).tolist())),'F count before word',int(m[:l].sum()))
