"""Controlled LP1 test: known plaintext line checksums, no plaintext/key supplied to search.
Requires cicada_tools-main.zip alongside this script, NumPy and SymPy.
"""
import json,zipfile,itertools
from pathlib import Path
import numpy as np
from sympy import primerange
z=zipfile.ZipFile(Path(__file__).with_name('cicada_tools-main.zip'))
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
gp=np.array(list(primerange(2,110)),dtype=np.int64)
def seq(s): return np.array([a.index(c) for c in s if c in a],dtype=np.int64)
def load(i):
 d=json.loads(z.read(next(n for n in z.namelist() if n.endswith('section.json') and f'/{i:03d}_' in n)))
 lines=[seq(l) for p in d['pages'] for l in p['text'].splitlines() if len(seq(l))]; c=np.concatenate(lines); spans=np.split(np.arange(len(c)),np.cumsum(list(map(len,lines)))[:-1]); p=c.copy(); phase=np.full(len(c),-1,dtype=int)
 for t in d['transformers']:
  if t['type']=='AtbashTransformer':p=28-p
  elif t['type']=='ShiftTransformer':p=(p+t['shift'])%29
  elif t['type']=='VigenereTransformer':
   key=seq(t['key']); ids=np.setdiff1d(np.arange(len(c)),t['interrupt_indices']);phase[ids]=np.arange(len(ids))%len(key);p[ids]=(p[ids]-key[phase[ids]])%29
 return d,c,p,spans,phase
for i in [0,3]:
 d,c,p,spans,phase=load(i); maps=np.array([(u,v) for u in range(1,29) for v in range(29)]); candidates=(maps[:,0,None]*c+maps[:,1,None])%29
 alive=np.ones(len(maps),bool); print('AFFINE',i,'initial',len(maps))
 for j,s in enumerate(spans[:8]):
  target=gp[p[s]].sum();alive&=gp[candidates[:,s]].sum(1)==target;print('line',j+1,'length',len(s),'sum',target,'survivors',alive.sum())
  if alive.sum()==1:break
 print('recovered',maps[alive].tolist(),'exact',np.array_equal(candidates[alive][0],p))
# Meet in the middle, known period and interruption locations. Only line sums enter search.
d,c,p,spans,phase=load(1); period=8
T=np.array([gp[p[s]].sum()-gp[c[s[phase[s]<0]]].sum() for s in spans]); A=np.array([[gp[(c[s[phase[s]==k],None]-np.arange(29))%29].sum(0) for k in range(period)] for s in spans])
keys=np.array(list(itertools.product(range(29),repeat=4)),dtype=np.int8); left=np.zeros(len(keys),dtype=np.int64);right=left.copy();base=1
print('WELCOME',len(c),'period',period,'initial keys',29**8,'half keys',len(keys))
for j in range(5):
 l=A[j,np.arange(4),keys].sum(1);r=A[j,np.arange(4,8),keys].sum(1)
 # encode each exact line-sum equation as a base-4096 digit; no carry possible.
 assert len(spans[j])*109<4096
 left+=base*l;right+=base*r;base*=4096
 target=int(sum(int(T[k])*4096**k for k in range(j+1)))
 ix=np.argsort(left); ls=left[ix]; want=target-right; lo=np.searchsorted(ls,want,'left');hi=np.searchsorted(ls,want,'right');count=int((hi-lo).sum());print('line',j+1,'length',len(spans[j]),'sum',gp[p[spans[j]]].sum(),'survivors',count)
 if count<=10000:
  pairs=np.array([(int(ix[h]),r) for r in np.flatnonzero(hi>lo) for h in range(lo[r],hi[r])],dtype=int)
  cand=np.concatenate([keys[pairs[:,0]],keys[pairs[:,1]]],axis=1);break
for k in range(j+1,len(spans)):
 if len(cand)==1:break
 cand=cand[A[k,np.arange(period),cand].sum(1)==T[k]];print('line',k+1,'length',len(spans[k]),'sum',gp[p[spans[k]]].sum(),'survivors',len(cand))
print('recovered key indices',cand.tolist()); rec=c.copy();rec[phase>=0]=(c[phase>=0]-cand[0,phase[phase>=0]])%29;print('whole-section exact',np.array_equal(rec,p),'matches',int(np.sum(rec==p)),'of',len(p))
# Phase-bucket checksums for both Vigenere sections: each equation only involves one unknown shift.
for i in [1,5]:
 d,c,p,spans,phase=load(i); period=max(phase)+1; counts=[]; out=[]
 for k in range(period):
  s=np.flatnonzero(phase==k); target=gp[p[s]].sum(); sh=np.flatnonzero(gp[(c[s,None]-np.arange(29))%29].sum(0)==target);counts.append(len(sh));out.append(sh.tolist())
 print('PHASE',i,'period',period,'per-phase options',counts,'remaining keys',int(np.prod(counts)),'shifts',out)
# Revisit actual page 13 values, including arithmetic correction.
d,c,p,spans,phase=load(9); q=seq(d['pages'][5]['text']); print('BRANCHES',[(len(f),int(gp[f].sum())) for f in [q[17:38],q[38:45],q[45:68]]]); print('gap primes',gp[q[38:45]].tolist()); print('sum mod29', [int(gp[f].sum()%29) for f in [q[17:38],q[38:45],q[45:68]]])
# Resolve the second Koan's last ambiguity with independent contiguous line checksums.
d,c,p,spans,phase=load(5); period=13; opts=[]
for k in range(period):
 s=np.flatnonzero(phase==k);opts.append(np.flatnonzero(gp[(c[s,None]-np.arange(29))%29].sum(0)==gp[p[s]].sum()).tolist())
cand=np.array(list(itertools.product(*opts)));ids=np.flatnonzero(phase>=0); dec=np.tile(c,(len(cand),1));dec[:,ids]=(c[ids]-cand[:,phase[ids]])%29
for j,s in enumerate(spans):
 keep=gp[dec[:,s]].sum(1)==gp[p[s]].sum();cand=cand[keep];dec=dec[keep];print('KOAN extra line',j+1,'length',len(s),'sum',gp[p[s]].sum(),'survivors',len(cand))
 if len(cand)==1:break
print('KOAN recovered',cand.tolist(),'exact',np.array_equal(dec[0],p),'runes',len(p))
