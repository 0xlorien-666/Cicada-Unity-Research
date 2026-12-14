import numpy as np,zipfile,json,re
from pathlib import Path
from sympy import primerange
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';gp=np.array(list(primerange(2,110))); seq=lambda t:np.array([a.index(c) for c in t if c in a],int)
n=next(n for n in z.namelist() if '/013_' in n and n.endswith('section.json')); P=json.loads(z.read(n))['pages']; X=np.concatenate([seq(p['text']) for p in P]); D=np.r_[-1,np.diff(X)%29]; starts=np.r_[0,np.cumsum([len(seq(p['text'])) for p in P])]; print('page starts',starts.tolist(),'lengths',np.diff(starts).tolist())
marks=[]
for i,p in enumerate(P):
 for m in re.finditer(r'<[1-5]>',p['text']):marks.append((m.group(),int(starts[i]+len(seq(p['text'][:m.start()])))))
print('numbered marker positions',marks,'mod80',[v%80 for _,v in marks]);print('list lengths including end paragraph before p38 final section',np.diff([v for _,v in marks]+[int(starts[5]+186)]).tolist())
print('hinges p33, p39 global',91,int(starts[6]+119),'delta',int(starts[6]+119-91))
# Compare differential edge sequences in written order, no padding. Align their starts, or reverse one edge. Fixed published mirror offset +15 and equality; treat reverse direction of +15 symmetrically.
E=[]; names=[]
for i,p in enumerate(P):
 lines=[seq(l) for l in p['text'].splitlines() if len(seq(l))]; idx=np.split(np.arange(starts[i],starts[i+1]),np.cumsum([len(l) for l in lines])[:-1]); edges=[idx[0],idx[-1],np.array([l[0] for l in idx]),np.array([l[-1] for l in idx])]
 E.append(edges)
for i in range(1,7):
 print('edge lengths',i+33,[len(e) for e in E[i]])
# max statistic standardized using each pair's length, 3 offsets (0,+15,-15), both directions, 15 face pairs. Avoid tag during model selection.
pairs=[]; meta=[]
for i in range(1,7):
 for j in range(i+1,7):
  for e,u in enumerate(E[i]):
   for f,v in enumerate(E[j]):
    for rev in [False,True]:
     k=min(len(u),len(v)); pairs.append((u[:k],(v[::-1] if rev else v)[:k]));meta.append((i+33,j+33,e,f,rev,k))
# also test tag-to-face edges independently, same family
for j in range(1,7):
 for e,u in enumerate(E[0]):
  for f,v in enumerate(E[j]):
   for rev in [False,True]:
    k=min(len(u),len(v));uu=u[:k]; vv=(v[::-1] if rev else v)[:k]; keep=uu!=0; pairs.append((uu[keep],vv[keep]));meta.append((33,j+33,e,f,rev,int(sum(keep))))
K=np.array([len(u) for u,v in pairs]); M=int(K.max()); U=np.zeros((len(K),M),int); V=U.copy(); valid=np.arange(M)[None,:]<K[:,None]
for i,(u,v) in enumerate(pairs): U[i,:len(u)]=u;V[i,:len(v)]=v
# actual first differences, controls independently rotate each page's differential sequence, keeping autocorrelation and page histogram
rng=np.random.default_rng(330139); B=4999; offsets=np.array([0,15,14]); stats=[]
for b in range(0,B+1,100):
 N=min(100,B+1-b); ds=np.tile(D,(N,1));
 for p in range(7):
  lo=int(starts[p])+int(p==0);hi=int(starts[p+1]); rr=rng.integers(hi-lo,size=N); ds[:,lo:hi]=D[lo+(np.arange(hi-lo)[None,:]+rr[:,None])%(hi-lo)]
 if b==0:ds[0]=D
 diff=(ds[:,V]-ds[:,U])%29; c=np.stack([np.sum((diff==s)&valid,axis=2) for s in offsets],axis=-1); sc=(c-K[None,:,None]/29)/np.sqrt(K[None,:,None]/29*(28/29)); stats.append(sc)
 if b==0: observed=c[0]
S=np.concatenate(stats);split=480
for name,sl in [('faces',slice(0,split)),('tag',slice(split,None))]:
 s=S[:,sl]; ii,jj=np.unravel_index(s[0].argmax(),s[0].shape); ii+=sl.start; mx=s.max((1,2)); print(name,'models',s.shape[1]*3,'best',meta[ii],'shift',offsets[jj],'matches',observed[ii,jj],'z',mx[0],'adjusted p',np.mean(mx>=mx[0]))
# Test fixed p33 bottom edge to p34 top; report exact difference counts and control; no optimization beyond reflection/sign.
idx=[i for i,m in enumerate(meta) if m[:4]==(33,34,1,0)];s=S[:,idx];print('fixed 33 bottom to34 top','matches',observed[idx].tolist(),'max p',np.mean(s.max((1,2))>=s[0].max()))
# Published U33B mirror: assess within-page vs cross-page locations, using fixed anchor relative to U33B.
# dR-dL-15 mapped to GP difference distribution (uniform rune prior); control rotate pages.
G=gp%29; freq=np.bincount((G[:,None]-G[None,:]).ravel()%29,minlength=29)/29**2; L=np.log(freq*29)
l=[];r=[]
for c in range(91+79,1559,80):
 for k in range(28):
  if c-1-k>=99 and c+k<1559:l.append(c-1-k);r.append(c+k)
l=np.array(l);r=np.array(r);pi=np.searchsorted(starts[1:],l,side='right');pj=np.searchsorted(starts[1:],r,side='right');cross=pi!=pj
print('mirror pairs',len(l),'cross page',sum(cross),'same page',sum(~cross))
for mask in [cross,~cross]:print('mirror score',sum(mask),float(L[(D[r[mask]]-D[l[mask]]-15)%29].mean()))
# use 10k independent page rotations for both groups
null=[]
for _ in range(100):
 ds=np.tile(D,(100,1))
 for p in range(7):
  lo=int(starts[p])+int(p==0);hi=int(starts[p+1]); rr=rng.integers(hi-lo,size=100);ds[:,lo:hi]=D[lo+(np.arange(hi-lo)[None,:]+rr[:,None])%(hi-lo)]
 v=L[(ds[:,r]-ds[:,l]-15)%29];null.append(np.stack([v[:,cross].mean(1),v[:,~cross].mean(1)],axis=1))
null=np.concatenate(null); obs=L[(D[r]-D[l]-15)%29];print('cross,within control p',[(1+sum(null[:,i]>=obs[m].mean()))/(len(null)+1) for i,m in enumerate([cross,~cross])]);print('cross page pairs by seam',[(p+33,p+34,int(sum((pi==p)&(pj==p+1)))) for p in range(6)])
# Compare per-page phase using the same uniform-GP likelihood. Fixed local reset candidate learned on even pages, validated on odd pages; use weighted mean by pair count.
phases=np.arange(80);scores=np.zeros((7,80));ns=np.zeros((7,80),int)
for p in range(7):
 lo=max(int(starts[p]),99);hi=min(int(starts[p+1]),1559)
 for ph in phases:
  centers=np.arange(int(starts[p])+ph,hi,80);ll=[];rr=[]
  for c in centers:
   for k in range(28):
    if c-1-k>=lo and c+k<hi:ll.append(c-1-k);rr.append(c+k)
  ns[p,ph]=len(ll)
  if ll:scores[p,ph]=L[(D[np.array(rr)]-D[np.array(ll)]-15)%29].sum()
print('per-page local phase best; continuous expected phase and score per pair')
for p in range(7):
 b=int(np.argmax(scores[p]));ex=int((170-starts[p])%80);print(p+33,b,ex,ns[p,ex],round(scores[p,ex]/max(1,ns[p,ex]),5))
for train,test in [([1,3,5],[2,4,6]),([2,4,6],[1,3,5])]:
 b=int(np.argmax(scores[train].sum(0)));ex=(170-starts[test])%80;print('local reset training pages',[p+33 for p in train],'phase',b,'test pages',[p+33 for p in test],'local score',float(scores[test,b].sum()),'continuous score',float(scores[test,ex].sum()))
# Conditional contrast: both groups evaluated on same page-rotation controls. A high difference is not proof of reset.
contrast=obs[~cross].mean()-obs[cross].mean();print('within minus cross',contrast,'p',(1+sum(null[:,1]-null[:,0]>=contrast))/(len(null)+1))
print('red caps prior result 1440; first six page total',starts[6], 'p39 final body',1680-1559)
