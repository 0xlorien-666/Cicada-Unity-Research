import numpy as np,zipfile,json
from pathlib import Path
from sympy import primerange, primepi, isprime, factorint
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';gp=np.array(list(primerange(2,110))); seq=lambda t:np.array([a.index(c) for c in t if c in a],int)
n=next(n for n in z.namelist() if '/013_' in n and n.endswith('section.json')); P=json.loads(z.read(n))['pages']; X=np.concatenate([seq(p['text']) for p in P]); D=np.r_[-1,np.diff(X)%29]; starts=np.r_[0,np.cumsum([len(seq(p['text'])) for p in P])]
print('421 prime/index/factors of predecessor',isprime(421),primepi(421),factorint(420),'29 squared mod421',29**2%421,'20 cubed mod421',20**3%421)
def pair(phase):
 l=[];r=[]
 for c in range(91+phase,1559,80):
  for k in range(28):
   if c-1-k>=99 and c+k<1559:l.append(c-1-k);r.append(c+k)
 l=np.array(l);r=np.array(r); pi=np.searchsorted(starts[1:],l,side='right');pj=np.searchsorted(starts[1:],r,side='right');return l,r,pi,pj
l,r,pi,pj=pair(79);cross=pi!=pj
print('counts',len(l),sum(~cross),sum(cross))
print('phase sensitivity (phase,total,within,cross)',[(p,len(v[0]),int(sum(v[2]==v[3])),int(sum(v[2]!=v[3]))) for p in [77,78,79,0,1] for v in [pair(p)]])
print('all phases within=421', [p for p in range(80) if sum(pair(p)[2]==pair(p)[3])==421])
# GP residual distribution for difference and sum, respectively. Compare orientation-aware sign reversal (using appropriate plaintext distribution).
f=np.bincount(gp%29,minlength=29)/29; t=np.arange(29); Ldiff=np.log(29*np.array([sum(f*f[(t+s)%29]) for s in t])); Lsum=np.log(29*np.array([sum(f*f[(s-t)%29]) for s in t]));
shifts=[15,14,0,24,5]; mods=[(sg,s) for sg in [1,-1] for s in shifts]; full=[(sg,s) for sg in [1,-1] for s in t]; seams=np.unique(pi[cross]); masks=np.array([cross&(pi==p) for p in seams]);
def score(ds, models):
 z=[]
 for sg,s in models:z.append((Ldiff if sg==1 else Lsum)[(ds[:,r]-sg*ds[:,l]-s)%29]);
 return np.stack(z,axis=-1)
def evaluate(V):
 # seam totals; train on other seams and select best candidate, evaluate on heldout seam
 S=np.stack([V[:,m,:].sum(1) for m in masks],axis=1); train=S.sum(1)[:,None,:]-S; best=train.argmax(-1); pred=np.take_along_axis(S,best[...,None],axis=-1)[...,0];return S,best,pred.sum(1)
obs=score(D[None,:],mods); S,best,pred=evaluate(obs);print('seams',[(int(p+33),int(p+34),int(m.sum())) for p,m in zip(seams,masks)]);print('fixed models',[(m,round(float(obs[0,cross,i].sum()),5)) for i,m in enumerate(mods)]);print('LOSO models', [mods[i] for i in best[0]],'heldout total',pred[0], 'baseline', S[0,:,0].sum());
obsfull=score(D[None,:],full); Sf,bf,pf=evaluate(obsfull);print('full shift scan best',full[int(Sf.sum(1)[0].argmax())],Sf.sum(1).max(),'LOSO',pf[0]);
rng=np.random.default_rng(421); null=[];nullf=[]
for _ in range(100):
 ds=np.tile(D,(100,1));
 for p in range(7):
  lo=starts[p]+int(p==0);hi=starts[p+1];rr=rng.integers(hi-lo,size=100);ds[:,lo:hi]=D[lo+(np.arange(hi-lo)[None,:]+rr[:,None])%(hi-lo)]
 sn,bn,pn=evaluate(score(ds,mods));sf,bf,pp=evaluate(score(ds,full));null.append(np.c_[sn.sum(1).max(1),pn]);nullf.append(np.c_[sf.sum(1).max(1),pp]);
for name,N,s,p in [('restricted',np.concatenate(null),S,pred),('all shifts',np.concatenate(nullf),Sf,pf)]:
 ob=[s.sum(1).max(),p[0]];print(name,'p max, heldout',[(1+sum(N[:,i]>=ob[i]))/(len(N)+1) for i in range(2)])
print('per seam log likelihood fixed +15 vs zero',[(int(p+33),round(float(S[0,i,0]),5),round(float(S[0,i,2]),5)) for i,p in enumerate(seams)])
print('within page +15 vs zero',[(s,float(obs[0,~cross,i].sum())) for i,(sg,s) in enumerate(mods) if sg==1 and s in [0,15]])
# Paired contrast for zero vs +15, fixed comparison, not a fresh hypothesis test.
rng=np.random.default_rng(422); contrast=[]; zero=[]
for _ in range(100):
 ds=np.tile(D,(100,1))
 for p in range(7):
  lo=starts[p]+int(p==0);hi=starts[p+1];rr=rng.integers(hi-lo,size=100);ds[:,lo:hi]=D[lo+(np.arange(hi-lo)[None,:]+rr[:,None])%(hi-lo)]
 v=score(ds,[(1,15),(1,0)])[:,cross,:].sum(1); contrast.extend(v[:,1]-v[:,0]);zero.extend(v[:,1])
print('zero fixed p',(1+sum(np.array(zero)>=S[0,:,2].sum()))/10001,'zero vs +15 contrast p',(1+sum(np.array(contrast)>=S[0,:,2].sum()-S[0,:,0].sum()))/10001)
