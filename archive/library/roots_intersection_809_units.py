# Focused extension of the CRT/intersection audit. No re-selection of origin or multiplier.
import numpy as np,zipfile,json,itertools
from pathlib import Path
from collections import Counter
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip');A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';d=json.loads(z.read(next(n for n in z.namelist() if n.endswith('section.json') and int(n.split('/')[-2][:3])==9)));pages=[np.array([A.index(c) for c in p['text'] if c in A]) for p in d['pages']];R=np.concatenate(pages);N=len(R);p=np.arange(N);u=(p-1)%N;unit=np.gcd(u,N)==1;dest=(1+809*u)%N
G=[i for i in range(N) if pow(i,3,N)==1];seen=set(); labels=np.full(N,-1);reps=[]
for a in np.flatnonzero(unit):
 if a in seen:continue
 orbit={int((1+g*u[a])%N) for g in G};labels[list(orbit)]=len(reps);reps.append(int(a));seen|=orbit
assert len(reps)==48 and all(np.bincount(labels[unit])==27)
# fixed 809 direction: each of 48 cubes has 9 directed three-cycles
# all other 13 directions of the C3^3 group (inverse duplicates removed).
ks=[k for k in G if k!=1 and k<pow(k,-1,N)];edges=np.array([(1+k*u)%N for k in ks]);k0=ks.index(809)
print('multipliers',ks,'cube count',len(reps))
page=np.repeat(np.arange(7),list(map(len,pages)));ids=[np.flatnonzero((page==i)&(R!=0)) for i in range(7)];rng=np.random.default_rng(80924)
def stats(x):
 eq=(x[None,:]==x[edges])&(x[None,:]!=0)&(p!=edges); a=eq[:,unit].sum(1);b=eq[k0,~unit].sum();counts=np.bincount(labels[unit],weights=eq[k0,unit],minlength=48);return a,b,counts
A0,b0,C0=stats(R);B=20000;M=[];non=[];C=[]
for _ in range(B):
 x=R.copy()
 for g in ids:x[g]=rng.permutation(x[g])
 a,b,c=stats(x);M.append(a);non.append(b);C.append(c)
M=np.array(M);non=np.array(non);C=np.array(C);m=M.mean(0);sd=M.std(0);score=(A0-m)/sd;Z=(M-m)/sd
print('unit 13 direction counts',A0.tolist(),'means',m.round(3).tolist(),'max standardized tails',sum(Z.max(1)>=score.max()),'B',B)
print('809 unit/nonunit',A0[k0],b0,'means',m[k0],non.mean(),'tails',sum(M[:,k0]>=A0[k0]),sum(non>=b0))
# Contrast conditional on match total via regression on null total, explicitly not exact conditioning.
T=M[:,k0]+non;beta=np.cov(M[:,k0],T,ddof=0)[0,1]/np.var(T);res=M[:,k0]-beta*T;obs=A0[k0]-beta*(A0[k0]+b0);print('unit concentration contrast adjusted for total',beta,obs,'mean',res.mean(),'tail',sum(res>=obs))
print('809 cube match histogram',sorted(Counter(C0).items()),'nonempty',sum(C0>0),'max',max(C0),'sum',sum(C0),'expected nonempty',np.mean((C>0).sum(1)))
# conditional distribution across 48 cubes given total, multinomial approximation based on empirical means
D=rng.multinomial(int(C0.sum()),C.mean(0)/C.mean(0).sum(),size=B); print('conditional multinomial approx nonempty',sum((D>0).sum(1)>=sum(C0>0)),'max',sum(D.max(1)>=C0.max()),'B',B)
# Three-state affine address action: determine actual zero-coordinate positions and orbit counts for 809 on units/nonunits
print('unit cycle count',unit.sum()//3,'nonunit nonfixed cycles',((~unit).sum()-1)//3)
