import numpy as np, json, zipfile
from pathlib import Path
from scipy.special import ellipe,ellipeinc,ellipk
from itertools import combinations
from fractions import Fraction
from sympy import primerange
P=Path(__file__).parent
z=zipfile.ZipFile(P/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array(list(primerange(2,110)))
j=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/015_hollow/section.json')))); H=np.array([A.index(c) for p in j['pages'] for c in p['text'] if c in A]); G=np.arange(308).reshape(14,22);ids=G[3:-3,3:-3].ravel(); x=H[ids]; rr,cc=np.indices(G.shape);D=np.minimum.reduce([rr,13-rr,cc,21-cc]).ravel(); assert len(H)==308 and len(x)==128 and np.all(x!=0)
a,b=432.37464001395443,160.86454728702677;m=1-(b/a)**2

def arc(phi):
 t=np.arctan2(a*np.sin(phi),b*np.cos(phi))%(2*np.pi); return ((ellipeinc(t-np.pi/2,m)+ellipe(m))/(4*ellipe(m)))%1
edges=[]
for i,j in combinations(range(4),2):
 for k in range(4):
  phi=(i+j)*np.pi/8+k*np.pi/2; u=int(np.rint(28*arc(phi-i*np.pi/4)))%28;v=int(np.rint(28*arc(phi-j*np.pi/4)))%28;edges.append((u,v))
pairs={tuple(sorted(e)) for e in edges}; M=np.zeros((28,28),int)
for u,v in pairs:M[u,v]=M[v,u]=1
slots=sorted(set(sum([list(e) for e in pairs],[]))); print('unique local arc slots',slots,'unique unordered intersection-pairs',len(pairs), sorted(pairs))
logs=np.zeros(29,int)
for k in range(28):logs[pow(-2,k,29)]=k
print('slots -> rune indices',[pow(-2,k,29) for k in slots]);print('four special quarter-turn indices',[pow(-2,k,29) for k in [0,7,14,21]])
rng=np.random.default_rng(20261210); B=20000; Z=np.tile(x,(B+1,1))
for pg in [ids<232,ids>=232]:
 for r in range(3,7):
  jj=np.flatnonzero(pg & (D[ids]==r)); Z[1:,jj]=rng.permuted(Z[1:,jj],axis=1)
L=logs[Z]; U=L[:,:64]; V=L[:,64:]; counts=np.stack([M[(U+k)%28,(V+k)%28].sum(1) for k in range(28)],axis=1)
print('intersection pair fixed',counts[0,0],counts[1:,0].mean(),np.sum(counts[1:,0]>=counts[0,0]),'best origin',counts[0].max(),np.argmax(counts[0]),np.sum(counts[1:].max(1)>=counts[0].max()),'B',B)
d=(V-U)%28; allowed=np.unique((np.where(M)[1]-np.where(M)[0])%28); cnt=np.isin(d,allowed).sum(1);print('allowed diffs',allowed,'observed',cnt[0],'mean',cnt[1:].mean(),'tail',np.sum(cnt[1:]>=cnt[0]));print('log delta histogram',np.bincount(d[0],minlength=28))
# Same fixed selected phase, test its relation to exponent difference -1, independently of exact pairing: remove all -1 matches then measure phase locking in remaining pairs.
lg=np.log(gp[Z]); v=np.exp(1j*25.01085758014569*(lg[:,64:]-lg[:,:64])); mask=d!=27; out=np.abs((v*mask).sum(1)/mask.sum(1));print('phase after excluding exponent -1 matches',out[0],out[1:].mean(),np.sum(out[1:]>=out[0]),'remaining pairs',mask[0].sum());print('phase all',abs(v[0].mean()))
# Legendre curve reductions: full rational two-torsion always implies group order divisible by four. Enumerate representative rational parameters.
for q in [Fraction(6,7),Fraction(25,29),Fraction(31,36),Fraction(56,65)]:
 out=[]
 for p in [7,13,19,29,41,79,109]:
  if q.denominator%p==0:out.append((p,'bad denominator'));continue
  lam=q.numerator*pow(q.denominator,-1,p)%p
  if lam in (0,1):out.append((p,'singular'));continue
  n=1+sum(sum(y*y%p==xx*(xx-1)*(xx-lam)%p for y in range(p)) for xx in range(p));out.append((p,lam,n));assert n%4==0
 print('Legendre',q,out)
# Scan grid size family 4..128 and compare with reference ellipse shapes with log-uniform axis ratios [1,5]. Even n avoids antipodal half-step artifacts.
r=np.exp(np.linspace(0,np.log(5),10001)); mm=1-r**-2;t=np.arctan(r[:,None]*np.tan(np.radians([22.5,45,67.5])));ev=ellipe(mm); ph=(ellipeinc(t-np.pi/2,mm[:,None])+ev[:,None])/(4*ev[:,None]); obs=arc(np.radians([22.5,45,67.5]));N=np.arange(4,129,4);u=ph[:,:,None]*N; e=np.sqrt(np.mean((u-np.round(u))**2,axis=1));o=obs[:,None]*N;err=np.sqrt(np.mean((o-np.round(o))**2,axis=0));idx=np.where(N==28)[0][0];print('grid fixed 28 RMS',err[idx],'fraction shapes',np.mean(e[:,idx]<=err[idx]),'best n',N[np.argmin(err)],err.min(),'fraction shape best of family',np.mean(e.min(1)<=err.min()),'best 5',[(int(N[k]),float(err[k])) for k in np.argsort(err)[:5]])
# Pair graph is exactly three V4 orbits; translate by quarter circumference to generate complementary three.
S=set(slots);S2={(k+7)%28 for k in S}; ordinary=set(range(28))-{0,7,14,21};print('quarter-shift partition',sorted(S2),S&S2,(S|S2)==ordinary)
for ss in [S,S2]:
 rem=set(ss); orbits=[]
 while rem:
  k=min(rem);o={k,(-k)%28,(k+14)%28,(-k+14)%28};orbits.append(sorted(o));rem-=o
 print('orbit exponents',orbits,'rune orbits',[[pow(-2,k,29) for k in o] for o in orbits])
# Apply independently fixed geometric partition to lag-64 pairs, accounting for selected relation -1.
lab=np.full(28,2); lab[list(S)]=0;lab[list(S2)]=1
for label,mask2 in [('all',np.ones_like(d,bool)),('without known -1',d!=27)]:
 u,v=lab[U],lab[V]; keep=(u!=2)&(v!=2)&mask2; same=(keep&(u==v)).sum(1); tot=keep.sum(1); frac=same/tot
 print('geometric binary class',label,'same/total',same[0],tot[0],'null mean fraction',frac[1:].mean(),'two-sided abs dev tail',np.sum(abs(frac[1:]-frac[1:].mean())>=abs(frac[0]-frac[1:].mean())))
