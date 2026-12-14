from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from scipy.stats import chi2_contingency
# Plaintext bigram model trained on all solved sections, excluding tested positive control.
def logs(exclude=-1):
 c=np.full((29,29),.5)
 for i in solved:
  if i!=exclude:
   x=decode(i);np.add.at(c,(x[:-1],x[1:]),1)
 return np.log(c/c.sum(axis=1,keepdims=True))
# fixed search: per-art or page reset; F preserved with key advance or skip; all runes mod29; 28 nonzero runes.
starts=np.array([0,1,6,12,16,19,20,28,40,70,78,108,173,199,200,307,463])
rg=np.random.default_rng(273)
fib=np.zeros(10000,dtype=int);fib[1]=1
# preserve both moduli via lcm
for j in range(2,len(fib)):fib[j]=(fib[j-1]+fib[j-2])%812
streams={'prime':ps,'totient':ps-1,'linear':np.arange(len(ps)),'square':np.arange(len(ps))**2,'fib':fib}
def candidates(r,lens):
 out=[]; lab=[]
 for mode in ['29-all','29-F-advance','29-F-skip','28-F-advance','28-F-skip']:
  mod=int(mode[:2]); fixed=mode!='29-all'; mask=(r!=0) if fixed else np.ones(len(r),bool)
  for reset in ['section','page']:
   t=np.arange(len(r)); spans=lens if reset=='page' else [len(r)];off=0
   for n in spans:
    t[off:off+n]=(np.cumsum(mask[off:off+n])-1 if mode.endswith('skip') else np.arange(n));off+=n
   tt=t[mask]; rr=r[mask]-(mod==28)
   # independent stream candidates and signs
   for name,k in streams.items():
    ks=k[starts[:,None]+tt[None,:]]%mod
    for sign in [-1,1]:
     v=np.broadcast_to(r,(len(starts),len(r))).copy();v[:,mask]=(rr+sign*ks)%mod+(mod==28);out.append(v);lab.extend([(mode,reset,name,sign,int(st)+1) for st in starts])
  for sign in [-1,1]:
   v=np.broadcast_to(r,(mod,len(r))).copy();v[:,mask]=(sign*(r[mask]-(mod==28))+np.arange(mod)[:,None])%mod+(mod==28);out.append(v);lab.extend([(mode,'constant',sign,j) for j in range(mod)])
 return np.concatenate(out),lab

def run(i,B=39):
 r=raw(i);lens=[len(q) for _,_,q in page_arrays(i)];log=logs(i);score=lambda x:log[x[...,:-1],x[...,1:]].mean(-1)
 v,l=candidates(r,lens);s=score(v);best=s.argmax();a28=np.array([x[0].startswith('28') for x in l]);b28=np.argmax(np.where(a28,s,-np.inf));b29=np.argmax(np.where(~a28,s,-np.inf));hits=0
 for j in range(B):
  x=r.copy();off=0
  for n in lens:
   ix=np.arange(off,off+n);ix=ix[x[ix]!=0];x[ix]=rg.permutation(x[ix]);off+=n
  hits+=score(candidates(x,lens)[0]).max()>=s[best]
 print(i,'n',len(r),'models',len(l),'raw',round(score(r),4),'28',round(s[b28],4),l[b28],'29',round(s[b29],4),l[b29],'null',hits,B,'solved_score',round(score(decode(i)),4) if i in solved else None,'exact',np.any(np.all(v==decode(i),axis=1)) if i in solved else None,flush=True)
for i in [0,3,16,7,8,13,14,15,9,10,11,12]:run(i,19 if i not in solved else 0)
