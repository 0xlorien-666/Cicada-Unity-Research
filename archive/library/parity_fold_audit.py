import zipfile,json,re,numpy as np
from pathlib import Path
from scipy.stats import fisher_exact
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:p['text'] for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages']}
W={p:[np.array([a.index(c) for c in w if c in a]) for w in re.split(r'[-.<>0-9]+',t)] for p,t in P.items()}
W={p:[w for w in ws if len(w)] for p,ws in W.items()}
rng=np.random.default_rng(330129); B=20000
# Randomize starting position within each eligible word: exact parity, composition, circular order and length fixed.
obs=np.zeros((2,2),int); null=np.zeros((B,2,2),int); den=np.zeros((2,2),int)
perlen={}; bysec={}
for p in range(56):
 for w in W[p]:
  n=len(w)
  if n<6:continue
  b=int(w.sum()%2); h=int(p>=27); x=(w[5:]==w[:-5]).sum();obs[h,b]+=x;den[h,b]+=n-5
  e=np.array([sum(np.roll(w,j)[5:]==np.roll(w,j)[:-5]) for j in range(n)])
  null[:,h,b]+=e[rng.integers(n,size=B)]
  t=perlen.setdefault(n,np.zeros((2,2),int));t[b]+=[x,n-5]
  s=next(i for i,end in enumerate([2,7,14,22,26,32,39,53,55]) if p<=end);t=bysec.setdefault(s,np.zeros((2,2),int));t[b]+=[x,n-5]
print('Observed halves, columns even odd:',obs,'denominators',den,'total',obs.sum(0),den.sum(0)); print('Fisher descriptive',fisher_exact(np.stack([obs.sum(0),den.sum(0)-obs.sum(0)],axis=1)))
print('Rotation controls means',null.mean(0)); contrast=lambda o,n:o[...,0]/n[...,0]-o[...,1]/n[...,1]
v=contrast(obs.sum(0),den.sum(0));v0=contrast(null.sum(1),den.sum(0));print('contrast',v,'rotation null',v0.mean(),'p',(1+sum(v0>=v))/(B+1));print('per length [hits,opportunities] even/odd',[(n,t.tolist()) for n,t in sorted(perlen.items())]);print('per section',[(n,t.tolist()) for n,t in bysec.items()]);
# Same word parity, original GP parity, number of odd glyphs, and differential parity for tag.
print('page33 lower heading',re.findall(r'<([^>]*)>',P[33]));print('tag first red word',[(a[i],int(i)) for i in W[33][next(k for k,w in enumerate(W[33]) if sum(len(t) for t in W[33][:k])==91)]])
# Fixed prior U33B mirror geometry; use uniform Gematria model (not fitted on target).
from sympy import primerange
gp=np.array(list(primerange(2,110)));f=np.bincount(gp%29,minlength=29)/29;t=np.arange(29);L=np.log(29*np.array([sum(f*f[(t+s)%29]) for s in t]))
x=np.concatenate([w for p in range(33,40) for w in W[p]]);d=np.r_[-1,np.diff(x)%29]; bits=np.concatenate([np.repeat(w.sum()%2,len(w)) for p in range(33,40) for w in W[p]]); st=np.r_[0,np.cumsum([sum(map(len,W[p])) for p in range(33,40)])];print('Cuneiform length',len(x),st)
l=[];r=[]
for c in range(91+79,1559,80):
 for k in range(28):
  if c-1-k>=99 and c+k<1559:l.append(c-1-k);r.append(c+k)
l=np.array(l);r=np.array(r);pi=np.searchsorted(st[1:],l,side='right');pj=np.searchsorted(st[1:],r,side='right');cross=pi!=pj
# Base offset +15 within /0 across; evaluate parity as toggle, using only training half for selection; keep both endpoints inside same half.
train=(pj<=3);test=(pi>=4);delta=(d[r]-d[l])%29;base=np.where(cross,0,15)
# Baseline and six fixed binary interpretations: parity of L, R or XOR, in both polarities; alternate offset flips 15<->0.
def score(bit):
 b=bit[l];c=bit[r]; flags=np.stack([np.zeros(len(l),int),b,1-b,c,1-c,b^c,1-(b^c)])
 s=np.where(flags,15-base,base);return L[(delta[None,:]-s)%29]
s=score(bits);best=s[:,train].sum(1).argmax();print('mirror pairs train/test',sum(train),sum(test),'models baseline,L,!L,R,!R,XOR,!XOR');print('scores train',s[:,train].sum(1),'test',s[:,test].sum(1),'selected',best)
# Preserve parity run lengths by rotating bit stream within each page, fixed observed ciphertext and pair geometry.
ns=[]
for _ in range(B):
 b=bits.copy()
 for i in range(7):b[st[i]:st[i+1]]=np.roll(b[st[i]:st[i+1]],rng.integers(st[i+1]-st[i]))
 ss=score(b);k=ss[:,train].sum(1).argmax();ns.append(ss[k,test].sum()-ss[0,test].sum())
ob=s[best,test].sum()-s[0,test].sum();print('heldout improvement',ob,'null mean',np.mean(ns),'p',(1+sum(np.array(ns)>=ob))/(B+1))
# Compare fixed lag 5 with nearby lags under same exact-word rotation null.
lags=np.arange(1,11); O=np.zeros((10,2),int);N=np.zeros_like(O);U=np.zeros((B,10,2),int)
for p in range(56):
 for w in W[p]:
  if len(w)<2:continue
  n=len(w);b=int(w.sum()%2); sh=rng.integers(n,size=B);rot=np.array([np.roll(w,j) for j in range(n)])
  for k in lags[lags<n]:
   e=(rot[:,k:]==rot[:,:-k]).sum(1); O[k-1,b]+=e[0]; N[k-1,b]+=n-k; U[:,k-1,b]+=e[sh]
con=contrast(O,N);un=contrast(U,N); cen=un.mean(0); sd=un.std(0);good=sd>0;zs=np.divide(con-cen,sd,out=np.zeros_like(con),where=good);zu=np.divide(un-cen,sd,out=np.zeros_like(un),where=good);print('lag scan: lag even rate odd rate centered Z',[(int(k),round(O[k-1,0]/N[k-1,0],5),round(O[k-1,1]/N[k-1,1],5),round(zs[k-1],3)) for k in lags]);print('lag 5 family upper tail', (1+sum(zu.max(1)>=zs[4]))/(B+1))
