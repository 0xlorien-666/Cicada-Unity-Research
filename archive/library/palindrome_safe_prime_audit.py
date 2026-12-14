import json,zipfile,numpy as np
from pathlib import Path
from sympy import n_order,totient,primepi
root=Path(__file__).parent
z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
D=[json.loads(z.read(n)) for n in sorted(z.namelist()) if n.endswith('section.json')];P={p['number']:np.array([A.index(c) for c in p['text'] if c in A]) for sec in D[7:] for p in sec['pages']}
b=np.concatenate([P[i] for i in range(56)]).astype(int); edges=np.cumsum([0]+[len(P[i]) for i in range(56)]); pg=lambda x:int(np.searchsorted(edges,x,side='right')-1)
# Fixed family: centered 29-rune windows; both origins; direct and reversed comparison. Controls translate both centers together with fixed distance and keep both windows on their original pages.
for a,c in [(191,383),(239,479),(251,503)]:
 def score(a,c):
  x=b[a-14:a+15];y=b[c-14:c+15];return np.array([(x==y).sum(),(x==y[::-1]).sum(),(x[:14]==x[-1:-15:-1]).sum()+(y[:14]==y[-1:-15:-1]).sum()])
 obs=np.array([score(a-o,c-o) for o in [0,1]])
 offsets=[k for k in range(-a+15,len(b)-c-15) if all(pg(a-o+k-14)==pg(a-o-14) and pg(a-o+k+14)==pg(a-o+14) and pg(c-o+k-14)==pg(c-o-14) and pg(c-o+k+14)==pg(c-o+14) for o in [0,1])]
 ctl=np.array([[score(a+k-o,c+k-o) for o in [0,1]] for k in offsets]);
 print('pair',a,c,'0-based pages',pg(a),pg(c),'page offsets',a-edges[pg(a)],c-edges[pg(c)],'observed rows 0/1 based, columns direct reverse self-palindrome',obs.tolist(),'eligible translations',len(ctl),'max pair match',obs[:,:2].max(),'p',np.mean(ctl[:,:,:2].max((1,2))>=obs[:,:2].max()),'self palindrome max',obs[:,2].max(),'p',np.mean(ctl[:,:,2].max(1)>=obs[:,2].max()))
# Exact orbit decomposition and quotient.
u=np.arange(1440);u=u[np.gcd(u,1440)==1]; unseen=set(u.tolist()); cycles=[]
while unseen:
 x=min(unseen); C=[x]; y=x*3301%1440
 while y!=x:C.append(y);y=y*3301%1440
 unseen.difference_update(C); cycles.append(C)
print('cycles',len(cycles),'lengths',sorted(set(map(len,cycles))),'residues',[(C[0]%60,len(set(np.array(C)%60))) for C in cycles]);print('1033^4',pow(1033,4,1440),'3301^16',pow(3301,16,1440))
# Test naturally specified multiplier permutation on marker interval, Compare index equality and ordinary differential equalities at shift zero only; circular shift controls over the whole marker stream preserving order and structure, restrict to pairs not fixed. This is exploratory, no fitting.
s=b[848:9519];n=len(s);ix=np.arange(n);ix=ix[np.gcd(ix,n)==1]; d=(s-np.roll(s,1))%29; rng=np.random.default_rng(191383); B=5000; shifts=rng.integers(1,n,B); obs=[]; sims=[]
for p in [191,383,239,479,251,503,1033,3301]:
 j=ix*p%n;mask=ix!=j;i=ix[mask];j=j[mask];v=np.array([(s[i]==s[j]).sum(),(d[i]==d[j]).sum()]);sim=np.array([[(s[(i+k)%n]==s[(j+k)%n]).sum(),(d[(i+k)%n]==d[(j+k)%n]).sum()] for k in shifts]);
 # standardize by per-multiplier null for family comparison
 mean=sim.mean(0);sd=sim.std(0);obs.extend((v-mean)/sd);sims.extend(((sim-mean)/sd).T);print('span multiplier',p,'order',n_order(p,n),'pairs',len(i),'observed',v.tolist(),'null mean',mean.round(2).tolist(),'upper p',((1+(sim>=v).sum(0))/(B+1)).round(4).tolist())
print('family one-sided standardized max',max(obs),'p',(1+sum(np.max(sims,axis=0)>=max(obs)))/(B+1))
from sympy import prime
G=np.array([int(prime(i+1)) for i in range(29)]); H=np.r_[P[54],P[55]]
# Fixed canonical orbit starts: least unused address, in ascending order. 239 traverses each 308-long cycle. 3301 is its even-step subaction. No fit of per-orbit phases.
unseen=set(ix.tolist()); C=[]
while unseen:
 a=min(unseen); c=[a];j=a*239%n
 while j!=a:c.append(j);j=j*239%n
 unseen.difference_update(c);C.append(c)
M=np.array(C).T
assert M.shape==(308,24) and len(np.unique(M))==7392
print('239 orbit layout',M.shape,'starts',M[0].tolist(),'239^178',pow(239,178,n))
Y=[];labels=[]
for origin in [0,1]:
 X=s[(M-origin)%n]
 for name,y in [('index',X.sum(1)%29),('GP',G[X].sum(1)%29),('totient',(G[X]-1).sum(1)%29)]:
  for direction in [1,-1]:
   Y.append(y[(direction*np.arange(308))%308]);labels.append((origin,name,direction))
Y=np.array(Y);tr=(Y[:,:232]==H[:232]).sum(1);te=(Y[:,232:]==H[232:]).sum(1);best=tr.argmax();print('orbit comparisons',list(zip(labels,tr.tolist(),te.tolist())),'selected',labels[best],tr[best],te[best])
# Preserve entire order of Hollow pages, circular rotations independently, same controls across all models.
R=10000;rng=np.random.default_rng(239308); HH=np.c_[P[54][(np.arange(232)+rng.integers(232,size=(R,1)))%232],P[55][(np.arange(76)+rng.integers(76,size=(R,1)))%76]]
ct=(HH[:,None,:]==Y[None,:,:]).sum(2);ct_train=(HH[:,None,:232]==Y[None,:,:232]).sum(2);ct_test=ct-ct_train;idx=ct_train.argmax(1)
print('orbit best whole',max(tr+te),'family p',(1+sum(ct.max(1)>=max(tr+te)))/(R+1),'heldout mean',ct_test[np.arange(R),idx].mean(),'heldout p',(1+sum(ct_test[np.arange(R),idx]>=te[best]))/(R+1))
