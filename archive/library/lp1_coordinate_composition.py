from pathlib import Path
import numpy as np,itertools
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
D8=seq(D[1]['transformers'][0]['key']); C13=seq(D[5]['transformers'][0]['key'])
# 104-position CRT grid; coordinate shears, each invertible.
i=np.arange(104); a=i%8;b=i%13
A1=(a+0)%8; B1=(b+D8[a])%13
A2=(a+C13[b])%8; B2=b
crt=lambda a,b:(65*a+40*b)%104
S=crt(A1,B1);T=crt(A2,B2);I=i
assert len(set(S))==len(set(T))==104
print('CRT identities',np.all(crt(a,b)==i),'noncommuting positions',np.sum(S[T]!=T[S]))
# Do not fit arbitrary phase. 9 geometry paths, fixed LP1 additive formula, and p-1 option.
paths={'identity':I,'S':S,'S^-1':np.argsort(S),'T':T,'T^-1':np.argsort(T),'ST':S[T],'TS':T[S],'ST^-1':S[np.argsort(T)],'TS^-1':T[np.argsort(S)]}
# smoothed trigram, backing off to bigram. LP1 only.
bc=np.ones((29,29));tc=np.zeros((29,29,29))
for s in range(7):
 x=decode(s);np.add.at(bc,(x[:-1],x[1:]),1);np.add.at(tc,(x[:-2],x[1:-1],x[2:]),1)
bp=bc/bc.sum(-1,keepdims=True);L=np.log((tc+8*bp[None,:,:])/(tc.sum(-1,keepdims=True)+8))
def score(y):return L[y[...,:-2],y[...,1:-1],y[...,2:]].mean(-1)
k=(-D8[a]+C13[b]-1)%29
# fixed candidate and totient variants, order of position and value transformations.
labels=[]; maps=[]; shifts=[]
for name,p in paths.items():
 for sign in [1,-1]:
  for order in ['position-first','value-first']:
   for prime in [False,True]:
    labels.append((name,sign,order,prime));maps.append(p);shifts.append((sign*k,order,prime))
maps=np.array(maps)
def apply(x):
 # x shape blocks x 104, return models x blocks x 104
 out=[]
 for p,(key,order,prime) in zip(maps,shifts):
  K=key[None,:]-(P[:x.size].reshape(x.shape)-1 if prime else 0)
  out.append((x[:,p]+K)%29 if order=='position-first' else ((x+K)%29)[:,p])
 return np.array(out,dtype=np.int16)
# Simulated known construction, exact recovery of two blocks of LP1 text excluded from score training? use source p57 + p56 plus LP1, test exact only.
plain=np.concatenate([decode(17),decode(16),decode(0)])[:208].reshape(-1,104)
if plain.size==208:
 p=paths['ST'];cipher=((plain-k)%29)[:,np.argsort(p)];y=apply(cipher);hit=np.flatnonzero(np.all(y==plain,axis=(1,2)));print('positive control exact candidates',[(int(j),labels[j]) for j in hit])
rng=np.random.default_rng(102413);B=999
for s in range(7,16):
 x=seq(text(s));n=len(x)//104; x=x[:n*104].reshape(n,104)
 if n<2:continue
 y=apply(x);v=score(y);raw=score(x);tr=np.arange(n)%2==0;te=~tr;best=int(v[:,tr].mean(1).argmax());obs=float((v[best,te]-raw[te]).mean());p=maps[best];key,order,prime=shifts[best];K=key[None,:]-(P[:x.size].reshape(x.shape)-1 if prime else 0)
 # compare phase controls: rotate each holdout block; preserves all but 2 internal triples per rotation
 qs=np.array([np.roll(x[te],rng.integers(104),axis=1) for _ in range(B)])
 w=(qs[:,:,p]+(K if np.ndim(K)==0 else np.broadcast_to(K,x.shape)[te]))%29 if order=='position-first' else ((qs+np.broadcast_to(K,x.shape)[te])%29)[:,:,p]
 null=(score(w)-score(qs)).mean(1); print('section',s,'blocks',n,'selected',labels[best],'gain',round(obs,5),'null_tail',round((1+np.sum(null>=obs))/(B+1),4),'absolute',round(float(v[best,te].mean()),4),'raw',round(float(raw[te].mean()),4))
 # fixed additive score per block, compare known original key phase to rank 104 alternatives.
 if s in [9,13,15]:
  fixed=score((x+k)%29);z=np.array([score((x+np.roll(k,j))%29) for j in range(104)]); print('fixed phase ranks by block', (1+(z>fixed+1e-12).sum(0)).tolist(),'fixed mean gain',round(float((fixed-raw).mean()),5))
# Independent word-boundary score: exact known solved words of >=3 runes.
import re
from collections import Counter
def spans(s):
 t=text(s); n=0; start=0; w=[]
 for c in t:
  if c in A:n+=1
  elif c in '-.<>':
   if n>start:w.append((start,n));start=n
 if n>start:w.append((start,n))
 return w
lex=Counter()
for s in range(7):
 x=decode(s);lex.update(tuple(x[l:r]) for l,r in spans(s) if r-l>=3)
def wordhits(x,sp):return sum(tuple(x[l:r]) in lex for l,r in sp)
print('lexicon types',len(lex))
for s in [16,17,9,13,15]:
 x=seq(text(s));sp=[(l,r) for l,r in spans(s) if r-l>=3];idx=np.arange(len(x));key=(-D8[idx%8]+C13[idx%13]-1)%29
 if s in [16,17]:print('word positive',s,'words',len(sp),'hits raw',wordhits(x,sp),'hits decoded',wordhits(decode(s),sp));continue
 obs=wordhits((x+key)%29,sp);z=np.array([wordhits((x-D8[(idx+a)%8]+C13[(idx+b)%13]-1)%29,sp) for a in range(8) for b in range(13)]);print('word fixed',s,'words',len(sp),'raw',wordhits(x,sp),'fixed',obs,'phase mean',z.mean(),'phase maximum',z.max(),'tail',np.mean(z>=obs))
