import zipfile,json,re,collections,math
from pathlib import Path
import numpy as np,sympy as sp
from PIL import Image
from io import BytesIO
z=zipfile.ZipFile(Path(__file__).parent/'cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; ps=np.array(list(sp.primerange(2,100000))); gp=ps[:29]; d={int(n.split('/')[-2][:3]):(n,json.loads(z.read(n))) for n in z.namelist() if n.endswith('section.json')}; rng=np.random.default_rng(1229)
def seq(t):return np.array([a.index(c) for c in t if c in a],dtype=int)
def raw(i):return np.concatenate([seq(p['text']) for p in d[i][1]['pages']])
def decode(i):
 s=raw(i).copy()
 for t in d[i][1]['transformers']:
  k=t['type']; skip=t.get('interrupt_indices',[]); ids=np.setdiff1d(np.arange(len(s)),skip)
  if k=='AtbashTransformer':s=28-s
  elif k=='ShiftTransformer':s=(s+t['shift'])%29
  elif k=='VigenereTransformer':s[ids]=(s[ids]-np.resize(seq(t['key']),len(ids)))%29
  elif k=='TotientPrimeTransformer':s[ids]=(s[ids]-(ps[:len(ids)]-1))%29
 return s
solved=[0,1,2,3,4,5,6,16,17]
# Preserve punctuation and line breaks when substituting plaintext.
def page_arrays(i,plain=False):
 s=decode(i) if plain else raw(i); off=0
 for p in d[i][1]['pages']:
  n=len(seq(p['text'])); r=s[off:off+n];off+=n; it=iter(r);t=''.join(a[next(it)] if c in a else c for c in p['text']);yield p,t,r
x=sp.Symbol('x');rng=np.random.default_rng(17291229)
page,t,r=list(page_arrays(9))[5]
Q={'1033':r[17:38],'1229':r[45:68],'gap':r[38:45]}
assert [int(gp[q].sum()) for q in Q.values()]==[1033,1229,279]
def poly(q,m):return sp.Poly.from_list([1,*map(int,q)],x,modulus=m)
for m in (29,41,23):
 print('FIELD',m)
 P={k:poly(q,m) for k,q in Q.items()}
 for k,p in P.items():
  f=p.factor_list()[1];print(k,'factor degrees',[(f.degree(),e) for f,e in f], 'linear roots',[(-int(f.TC()))%m for f,e in f if f.degree()==1])
 for ka,kb in [('1033','1229'),('1033','gap'),('1229','gap')]:
  print('GCD',ka,kb,sp.gcd(P[ka],P[kb]).degree())
  rev=sp.Poly.from_list(P[kb].all_coeffs()[::-1],x,modulus=m)
  print('RECIPROCAL GCD',ka,kb,sp.gcd(P[ka],rev).degree())
# Newton power sums from monic coefficient sequence and independent log-derivative recurrence.
for k,q in Q.items():
 S=[];L=[]
 for i,c in enumerate(q,1):
  S.append((-i*int(c)-sum(int(q[j-1])*S[i-j-1] for j in range(1,i)))%29)
  L.append((i*int(c)-sum(L[j-1]*int(q[i-j-1]) for j in range(1,i)))%29)
 assert np.array_equal((np.array(S)+L)%29,np.zeros(len(q),int))
 print('NEWTON',k,'first five power sums',S[:5],'exact negative of logarithmic derivative',True)
# Compare root counts and paired roots of the monic coefficient polynomial, for every line of length 2+.
# Nonzero roots only, since a trailing zero coefficient forces root zero.
B=999
for m in (29,41):
 for i in range(18):
  for plain in ([False,True] if i in solved else [False]):
   groups={}
   for p,t,r in page_arrays(i,plain):
    for l in t.splitlines():
     q=seq(l)
     if len(q)>1:groups.setdefault(len(q),[]).append(q)
   if not groups:continue
   O=np.zeros(4,int);N=np.zeros((B,4),int);nl=0
   for n,rows in groups.items():
    V=np.array(rows);nl+=len(V);zz=np.arange(1,m);M=np.array([[pow(int(v),j,m) for v in zz] for j in range(n-1,-1,-1)]);lead=np.array([pow(int(v),n,m) for v in zz]);D=np.array([[(j*pow(int(v),j-1,m))%m if j else 0 for v in zz] for j in range(n-1,-1,-1)]);dl=np.array([(n*pow(int(v),n-1,m))%m for v in zz]);
    def stats(v):
     root=(v@M+lead)%m==0;deriv=(v@D+dl)%m==0
     return np.stack([root.sum(-1),~root.any(-1),(root&deriv).sum(-1),(root[...,:((m-1)//2)]&root[...,::-1][...,:((m-1)//2)]).sum(-1)],-1).sum(-2)
    O+=stats(V);W=np.broadcast_to(V,(B,*V.shape));W=np.take_along_axis(W,rng.random(W.shape).argsort(-1),-1);N+=stats(W)
   if i==9 or (m==29 and plain):
    print('ROOT STATS',m,'section',i,'plain',plain,'lines',nl,'observed',O.tolist(),'null means',N.mean(0).round(3).tolist(),'upper tail',((N>=O).sum(0)).tolist(),'lower tail',((N<=O).sum(0)).tolist())
# Permute focus fragments, compare absence of nonzero roots in both, and shared irreducible factor degrees using direct factorization on 499 controls.
for m in [29]:
 obs=[sorted(f.degree() for f,e in poly(Q[k],m).factor_list()[1] for _ in range(e)) for k in ('1033','1229')];same=both=shared=0
 for _ in range(499):
  A,C=[poly(rng.permutation(Q[k]),m) for k in ('1033','1229')];F=[sorted(f.degree() for f,e in p.factor_list()[1] for _ in range(e)) for p in (A,C)]
  same+=F==obs;both+=all(2 in f and 3 in f for f in F);shared+=sp.gcd(A,C).degree()>0
 print('FOCUS NULL',m,'factor patterns',obs,'exact both',same,'both contain degrees 2 and 3',both,'nonconstant gcd',shared,'/499')
