import zipfile,json,re,numpy as np
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:p['text'] for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages'] if p['number']<56}
W={p:[np.array([a.index(c) for c in w if c in a],int) for w in re.split(r'[-.<>0-9]+',t)] for p,t in P.items()}
W={p:[w for w in ws if len(w)>=6] for p,ws in W.items()}
rng=np.random.default_rng(3301); B=4000; K=256
# Fixed feature family: nonzero 5-step displacement bins; first/last step difference and sum; mirror symmetry, opposite mirror, equal successive steps, arithmetic progression. Every feature restricted to non-echo windows.
names=[f'net={i}' for i in range(1,29)]+[f'last-first={i}' for i in range(29)]+[f'last+first={i}' for i in range(29)]+['inner equal','inner opposite','both mirrored equal','both mirrored opposite','arithmetic 5 steps','endpoint negation','endpoint times2','endpoint times14','endpoint times-2']
def feat(x):
 d=np.diff(x,axis=1)%29
 net=(x[:,5:]-x[:,:-5])%29; ok=net!=0
 f=d[:,:-4];l=d[:,4:];m=d[:,1:-3];n=d[:,3:-1];mid=d[:,2:-2]
 vals=[]
 for v,rs in [(net,range(1,29)),((l-f)%29,range(29)),((l+f)%29,range(29))]:
  vals.extend(((v==r)&ok).sum(1) for r in rs)
 vals.extend((q&ok).sum(1) for q in [m==n,(m+n)%29==0,(f==l)&(m==n),((f+l)%29==0)&((m+n)%29==0),((m-f)%29==(mid-m)%29)&((m-f)%29==(n-mid)%29)&((m-f)%29==(l-n)%29),(x[:,5:]+x[:,:-5])%29==0,x[:,5:]==2*x[:,:-5]%29,x[:,5:]==14*x[:,:-5]%29,x[:,5:]==-2*x[:,:-5]%29])
 return np.array(vals).T
obs=np.zeros((2,2,len(names)),int);null=np.zeros((2,2,B,len(names)),np.int32); nword=0; low=[]; windows=np.zeros((2,2),int)
for p,ws in sorted(W.items()):
 for w in ws:
  h=int(p>=27); b=int(w.sum()%2);e=int((w[5:]==w[:-5]).sum());dbl=int((w[1:]==w[:-1]).sum());o=feat(w[None,:])[0];obs[h,b]+=o;windows[h,b]+=len(w)-5-e;nword+=1
  out=[]; count=0
  for _ in range(12):
   ww=w[np.argsort(rng.random((2048,len(w))),axis=1)]
   good=((ww[:,5:]==ww[:,:-5]).sum(1)==e)&((ww[:,1:]==ww[:,:-1]).sum(1)==dbl)
   out.append(ww[good]); count+=good.sum()
   if count>=K:break
  pool=np.concatenate(out)
  if len(pool)<K:low.append((p,len(w),e,dbl,len(pool)))
  if not len(pool): raise RuntimeError('no controls')
  ff=feat(pool);null[h,b]+=ff[rng.integers(len(ff),size=B)]
print('words',nword,'nonzero windows',windows.tolist(),'low-pool words',len(low),'min',min([v[-1] for v in low],default=K))
# combined family all features + both parity strata and contrast; standardized conditional deviations.
O=np.concatenate([obs.sum(0),obs.sum((0,1))[None,:],(obs.sum(0)[0]-obs.sum(0)[1])[None,:]],axis=0)
N0=null.sum(0);N=np.concatenate([N0,N0.sum(0)[None,:,:],(N0[0]-N0[1])[None,:,:]],axis=0)
mu=N.mean(1); sd=N.std(1);valid=sd>0;zs=np.divide(O-mu,sd,out=np.zeros_like(mu),where=valid);nz=np.divide(N-mu[:,None,:],sd[:,None,:],out=np.zeros_like(N,dtype=float),where=valid[:,None,:]);mx=np.abs(nz).max((0,2)); labs=['even','odd','pooled','even-minus-odd']
for idx in np.argsort(abs(zs).ravel())[-8:][::-1]:
 i,j=np.unravel_index(idx,zs.shape);print(labs[i],names[j], 'obs',O[i,j],'null',round(mu[i,j],3),'z',round(zs[i,j],3),'family p',round((1+sum(mx>=abs(zs[i,j])))/(B+1),5))
# train on half then carry one best feature and direction to heldout half; no retuning
for h in [0,1]:
 def extend(o,n):return np.concatenate([o,o.sum(0)[None,:],(o[0]-o[1])[None,:]],axis=0),np.concatenate([n,n.sum(0)[None,:,:],(n[0]-n[1])[None,:,:]],axis=0)
 o,n=extend(obs[h],null[h]);m=n.mean(1);s=n.std(1);zz=np.divide(o-m,s,out=np.zeros_like(m),where=s>0);i,j=np.unravel_index(np.argmax(abs(zz)),zz.shape);sg=np.sign(zz[i,j]);o2,n2=extend(obs[1-h],null[1-h]);q=n2[i,:,j];v=o2[i,j];p=(1+sum(sg*(q-v)>=0))/(B+1);print('train',h,labs[i],names[j],'train z',round(zz[i,j],3),'heldout observed',v,'expected',round(q.mean(),3),'directional p',round(p,5))
