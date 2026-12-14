import zipfile,json,re,numpy as np
from sympy import prime
from pathlib import Path
Z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; ns=sorted(n for n in Z.namelist() if n.endswith('section.json')); P={p['number']:p['text'] for n in ns[7:] for p in json.loads(Z.read(n))['pages']}; seq=lambda t:np.array([A.index(c) for c in t if c in A],int); gp=np.array([int(prime(i+1)) for i in range(29)]); pages=[seq(P[i]) for i in range(58)]; st=np.cumsum([0]+[len(p) for p in pages]); H=[]
for p in range(58):
 for m in re.finditer(r'<([^>]*)>',P[p]):
  x=seq(m[1]); off=len(seq(P[p][:m.start()]))
  if len(x):H.append((p,off,x))
for p,o,x in H: print('red',p,'offset',o,'n',len(x),'GP',gp[x].sum(),'F',sum(x==0),'sum index',x.sum(),'global',st[p]+o,'mod29',(st[p]+o)%29)
R=H[:16]; red=np.concatenate([x for p,o,x in R]); print('red total',len(red),'GP',gp[red].sum(),'index',red.sum(),'F',sum(red==0),'unique',len(set(red)))
print('all red blocks lengths', [len(x) for p,o,x in R]); print('red starts clock residues',[(m,[int((st[p]+o)%m) for p,o,x in R]) for m in [8,13,29,50,80]])
# Compare red rune frequency and adjacent equality to random contiguous windows on same page; preserves sample length and line-locality approximately.
rng=np.random.default_rng(3301); B=20000
samples=[]
for p,o,x in R:
 i=rng.integers(0,len(pages[p])-len(x)+1,B); samples.append(pages[p][i[:,None]+np.arange(len(x))])
S=np.concatenate(samples,axis=1); obs=np.bincount(red,minlength=29); N=np.stack([(S==i).sum(1) for i in range(29)],axis=1); mu=N.mean(0); stat=lambda v:np.sum((v-mu)**2/(mu+1e-9),axis=-1); s=stat(obs); print('red distribution chi-like',s,'null mean',stat(N).mean(),'p',(1+sum(stat(N)>=s))/(B+1)); print('red F',obs[0], 'null F',mu[0]); print('within-block doublets',sum(np.sum(x[1:]==x[:-1]) for p,o,x in R),'null',sum((v[:,1:]==v[:,:-1]).sum(1) for v in samples).mean());
# The p53 red block as literal 51-position boundary-cross data. Test two address origins, axis order and axis sign conventions, centre first or last. All 13 slices, test raw equality, additive inverse, Atbash, differences, and GP sum congruence (one-to-one not assumed). Use shuffle of p53 red values, preserves its inventory. 
X=next(x for p,o,x in R if p==53); book=np.concatenate(pages[:56]); span=book[848:9519]; n=8671; a=np.arange(n); M=np.empty((13,23,29),int); M[a%13,a%23,a%29]=a
rows=[];names=[]
for origin in [0,1]:
 for u in range(13):
  for sy in [1,-1]:
   for sz in [1,-1]:
    y=M[u,(sy*np.arange(1,23))%23,0]; z=M[u,0,(sz*np.arange(1,29))%29]; c=np.array([M[u,0,0]])
    for order in [0,1]:
     v=np.r_[y,z] if order==0 else np.r_[z,y]
     for center in [0,1]:
      ix=np.r_[c,v] if center==0 else np.r_[v,c]; rows.append(span[(ix-origin)%n]); names.append((origin,u,sy,sz,order,center))
Y=np.array(rows); # 416 orderings
# rank all orderings by exact match and fixed inverse relations
pred=np.concatenate([Y,(-Y)%29,(28-Y)%29]); labels=[(kind,)+t for kind in ['identity','negation','atbash'] for t in names]
obs=(pred==X).sum(1); best=int(obs.argmax()); print('51 red cross best',labels[best],obs[best],'nmodels',len(pred)); ge=0; maxs=[]
for k in range(0,B,100):
 q=X[np.argsort(rng.random((100,len(X))),axis=1)]; z=(q[:,None,:]==pred[None,:,:]).sum(2).max(1);maxs.extend(z.tolist())
print('red-cross family p',(1+sum(v>=obs[best] for v in maxs))/(B+1),'null max mean',np.mean(maxs))
# Held-out: choose using first 25 red positions, predict remaining 26; random controls reselect.
tr=(pred[:,:25]==X[:25]).sum(1); i=tr.argmax(); held=(pred[i,25:]==X[25:]).sum(); print('heldout',labels[i],tr[i],held,'of 26'); ge=0; ctl=[]
for k in range(0,B,100):
 q=X[np.argsort(rng.random((100,len(X))),axis=1)]; t=(q[:,None,:25]==pred[None,:,:25]).sum(2); j=t.argmax(1); v=(q[:,25:]==pred[j,25:]).sum(1); ctl.extend(v.tolist())
print('heldout p',(1+sum(v>=held for v in ctl))/(B+1),'expected',np.mean(ctl))
# p53 black section 128 and red 51; independent match to 7 x 44 hollow row sums. Compare all 51-rune windows on p53 to 7 sums (not a global search adjustment).
h=np.r_[pages[54],pages[55]]; hs=gp[h].reshape(7,44).sum(1); ws=np.convolve(gp[pages[53]],np.ones(51,dtype=int),'valid'); print('hollow sums',hs.tolist(),'red GP',gp[X].sum(),'p53 windows exact any row',np.flatnonzero(np.isin(ws,hs)).tolist(),'nwindows',len(ws))
# Size identity: red stream + complete Parable = Hollow; remove Hollow heading from both sides = Hollow body.
p=pages[57]; r=np.concatenate([x for j,o,x in R if j!=54]); hbody=h[9:]; print('red excluding Hollow heading',len(r),'Parable',len(p),'Hollow body',len(hbody)); print('red plus Parable length',len(red)+len(p)); print('remaining span rows',299-95)
# fixed possible assembly directions; test identity, negation, Atbash and GP congruence.
# Exclude Hollow heading from input and output to avoid self-match. Permute each component independently, preserving inventories.
models=[]; keys=[]
for order in [0,1]:
 for rr in [0,1]:
  for rp in [0,1]:
   a=r[::(-1 if rr else 1)]; b=p[::(-1 if rp else 1)]; v=np.r_[a,b] if order==0 else np.r_[b,a]
   for f in ['id','neg','atbash','GP']:
    models.append((order,rr,rp,f)); keys.append(v)
K=np.array(keys)
def scores(V):
 out=[]
 for i,(o,rr,rp,f) in enumerate(models):
  v=V[...,i,:]; t=hbody
  if f=='neg': v=(-v)%29
  elif f=='atbash':v=(28-v)%29
  elif f=='GP':v=gp[v]%29;t=gp[t]%29
  out.append((v==t).sum(-1))
 return np.stack(out,-1)
sco=scores(K);i=sco.argmax();print('red+parable vs Hollow body models',len(models),'best',models[i],sco[i]);
B2=10000;null=[]
for k in range(0,B2,100):
 a=r[np.argsort(rng.random((100,len(r))),axis=1)]; b=p[np.argsort(rng.random((100,len(p))),axis=1)]; v=[]
 for o,rr,rp,f in models:
  aa=a[:,::(-1 if rr else 1)];bb=b[:,::(-1 if rp else 1)];v.append(np.concatenate([aa,bb] if o==0 else [bb,aa],axis=1))
 null.extend(scores(np.stack(v,1)).max(1).tolist())
print('red+parable family p',(1+sum(v>=sco[i] for v in null))/(B2+1),'null max mean',np.mean(null)); print('fixed forward red then Parable',sco[0]);print('fixed forward Parable then red',sco[16]);
