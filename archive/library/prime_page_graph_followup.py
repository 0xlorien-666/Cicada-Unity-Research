import json,zipfile,re,collections,math,itertools
import numpy as np
from sympy import prime,isprime,n_order
from scipy.stats import hypergeom
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; G=np.array([int(prime(i+1)) for i in range(29)])
D=[json.loads(z.read(n)) for n in sorted(z.namelist()) if n.endswith('section.json')]; P={p['number']:p['text'] for sec in D[7:] for p in sec['pages']}; seq=lambda t:np.array([A.index(c) for c in t if c in A],int)
W=collections.defaultdict(lambda:collections.defaultdict(list))
for i,t in P.items():
 for w in re.findall('['+A+']+',t.replace('\n','')):
  W[int(G[seq(w)].sum())][i].append(w)
N=sum(bool(len(seq(t))) for t in P.values()); print('nonempty pages incl solved',N)
for v in [151,191,239,251,257,383,449,479,503,509]:
 d=W[v]; c=collections.Counter(w for ws in d.values() for w in ws); print('sum',v,'pages',sorted(d),'tokens',sum(c.values()),'distinct tokens',len(c),'repeated exact',[(w,n) for w,n in c.items() if n>1])
ps={v:set(d) for v,d in W.items() if isprime(v)}; pairs=[(v,2*v+1) for v in ps if 2*v+1 in ps];print('prime word sums with >=2 pages',sum(len(x)>=2 for x in ps.values()),'>=9',sum(len(x)>=9 for x in ps.values()),'safe pairs both observed',len(pairs))
for a,b in [(191,383),(239,479),(251,503)]:
 x,y=ps[a],ps[b]; ov=len(x&y);print('safe pair',a,b,'coverage',len(x),len(y),'overlap',sorted(x&y),'expected',len(x)*len(y)/N,'upper p',hypergeom.sf(ov-1,N,len(x),len(y)))
# Actual 239 orbit columns as candidate Hollow keystreams. No per-cycle phase fit; choose among each canonical orbit, two origins and direction, three representations. Select on p54 only. Preserve p55 sequence by circular rotation in null; independent page rotations used for selection.
b=np.concatenate([seq(P[i]) for i in range(56)]);s=b[848:9519];n=len(s); units=np.flatnonzero(np.gcd(np.arange(n),n)==1); unseen=set(units.tolist()); C=[]
while unseen:
 a=min(unseen);c=[a];j=a*239%n
 while j!=a:c.append(j);j=j*239%n
 unseen.difference_update(c);C.append(c)
M=np.array(C); H=np.r_[seq(P[54]),seq(P[55])]; print('orbit shape',M.shape,'239^178',pow(239,178,n),'order3301',n_order(3301,n)); print('CRT orders239',[(p,n_order(239,p)) for p in (13,23,29)])
Y=[]; labels=[]
for origin in (0,1):
 for j,row in enumerate(M):
  x=s[row-origin]
  for direction in (1,-1):
   x1=x[(direction*np.arange(308))%308]
   for name,k in [('index',x1),('GP',G[x1]%29),('totient',(G[x1]-1)%29)]:
    for sign in (1,-1):
     Y.append(sign*k%29);labels.append((origin,j,direction,name,sign))
Y=np.array(Y); d=(H-np.roll(H,1))%29; good=np.isin((d[None,:]-Y)%29,np.unique(G%29));tr=good[:,1:232].sum(1);te=good[:,233:].sum(1);j=tr.argmax();print('candidate count',len(Y),'selected',labels[j],'train valid',tr[j],'/231 test valid',te[j],'/75')
rng=np.random.default_rng(239383); R=2000;test=[]; train=[]
# rotate differential sequence within each page preserving order (skip first difference each page)
for _ in range(R):
 t=np.roll(d[1:232],rng.integers(231)); v=np.roll(d[233:],rng.integers(75)); scores=np.isin((t[None,:]-Y[:,1:232])%29,np.unique(G%29)).sum(1); jj=scores.argmax();test.append(np.isin((v-Y[jj,233:])%29,np.unique(G%29)).sum());train.append(scores[jj])
print('null train mean',np.mean(train),'heldout mean',np.mean(test),'heldout p',(1+sum(np.array(test)>=te[j]))/(R+1))
