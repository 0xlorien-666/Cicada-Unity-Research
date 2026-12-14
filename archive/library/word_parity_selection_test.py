import zipfile,json,re,numpy as np
from pathlib import Path
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:p['text'] for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages']}
W=[(p,np.array([a.index(c) for c in w if c in a],int)) for p in range(56) for w in re.split(r'[-.<>0-9]+',P[p])]
W=[(p,w) for p,w in W if len(w)>=6]
print(len(W),sum(len(w)-5 for p,w in W))

import scipy.optimize as so
from scipy.special import logsumexp
rng=np.random.default_rng(421)
M=256
E=[]; H=[]; B=[]; L=[]
for p,w in W:
 n=len(w); adj=(w[1:]==w[:-1]).sum()
 chunks=[]; count=0
 while count<M:
  x=w[np.argsort(rng.random((512,n)),axis=1)]
  ok=x[(x[:,1:]==x[:,:-1]).sum(1)==adj]
  e=(ok[:,5:]==ok[:,:-5]).sum(1)
  chunks.append(e); count+=len(e)
 E.append(np.r_[(w[5:]==w[:-5]).sum(),np.concatenate(chunks)[:M]])
 H.append(p>=27);B.append(w.sum()%2);L.append(n)
E=np.array(E);H=np.array(H);B=np.array(B);L=np.array(L)
print(E.shape, np.bincount(B), E[:,0].sum(),E[:,1:].mean(1).sum())
for h in [0,1]:
 for b in [0,1]:
  ix=(H==h)&(B==b)
  print(h,b,ix.sum(),E[ix,0].sum(),E[ix,1:].mean(1).sum(),(E[ix,0]>0).sum(),(E[ix,1:]>0).mean(1).sum())

# conditional likelihood choosing observed ordering among observed+256 exchangeable alternatives.
def fit(Etr,btr,kind):
 F=(Etr>0).astype(float) if kind.startswith('any') else Etr.astype(float)
 def obj(t):
  v=t[btr] if len(t)==2 else np.repeat(t[0],len(btr))
  s=v[:,None]*F
  return np.sum(logsumexp(s,axis=1)-s[:,0])
 return so.minimize(obj,np.zeros(2 if kind.endswith('par') else 1),bounds=[(-6,6)]*(2 if kind.endswith('par') else 1)).x
def logs(Et,bt,t,kind):
 F=(Et>0).astype(float) if kind.startswith('any') else Et.astype(float)
 v=t[bt] if len(t)==2 else np.repeat(t[0],len(bt))
 s=v[:,None]*F
 return s-logsumexp(s,axis=1)[:,None]+np.log(Et.shape[1])
for h in [0,1]:
 for k in ['count','countpar','any','anypar']:
  t=fit(E[H==h],B[H==h],k)
  s=logs(E[H!=h],B[H!=h],t,k)
  print(h,k,t,s[:,0].sum())

from scipy.special import softmax
for h in [0,1]:
 tr=H==h;te=~tr
 t0=fit(E[tr],B[tr],'count'); t1=fit(E[tr],B[tr],'countpar')
 ll0=logs(E[te],B[te],t0,'count');ll1=logs(E[te],B[te],t1,'countpar')
 diff=ll1-ll0; probs=softmax(ll0,axis=1); cdf=np.cumsum(probs,axis=1)
 null=np.zeros(20000)
 for row,c in zip(diff,cdf):
  null+=row[np.minimum(np.searchsorted(c,rng.random(20000)),M)]
 obs=diff[:,0].sum()
 print(h,obs,(1+(null>=obs).sum())/20001,np.exp(t1))
