import numpy as np, json, zipfile
from pathlib import Path
from sympy import primerange
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; D={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(s):return np.array([A.index(c) for c in s if c in A],int)
h=np.concatenate([seq(p['text']) for p in D[15]['pages']]);d=np.r_[0,np.diff(h)%29]; a=np.arange(308).reshape(14,22)[3:7,3:-3].ravel();b=a+88;hit=h[b]==14*h[a]%29
print('raw',int(hit.sum()),'forward pairs one-based',list(zip((a[hit]+1).tolist(),(b[hit]+1).tolist())))
# mirror constraint follows from difference equation; uniform rune prior for transparent score.
G=np.array(list(primerange(2,110)))%29; p=np.bincount((G[:,None]-G[None,:]).ravel()%29,minlength=29)/29**2; ll=np.log(29*p); print('GP residue diff multiplicities',np.rint(p*841).astype(int).tolist())
centers=np.arange(11,308,50); edges=np.array([(c-k,c+k,c) for c in centers for k in range(1,26) if c-k>=9 and c+k<308]);l,r,c=edges.T; print('body mirror links',len(l),'direct geometry overlap',len(set(zip(a,b))&set(zip(l,r))))
print('mirror score all',ll[(d[r]-d[l]-12)%29].sum())
for x in centers:
 m=c==x; print('frame',x,'pairs',m.sum(),'score',round(ll[(d[r[m]]-d[l[m]]-12)%29].sum(),4))
# Compare whether geometric anchors preferentially occupy mirror endpoints or high likelihood mirror edges; exclude edge boundary (page start) in sensitivity.
for name,mask in [('all',np.ones(len(l),bool)),('exclude page break',(l!=232)&(r!=232))]:
 L,R=l[mask],r[mask]; w=ll[(d[R]-d[L]-12)%29]; scores=np.zeros(308);n=np.zeros(308);np.add.at(scores,L,w);np.add.at(scores,R,w);np.add.at(n,L,1);np.add.at(n,R,1);s=(scores[a]+scores[b]);cov=(n[a]+n[b]);obs=s[hit].mean()-s[~hit].mean();rng=np.random.default_rng(501);B=50000;sim=np.argsort(rng.random((B,64)),axis=1)[:,:13];z0=s[sim].sum(1);delta=z0/13-(s.sum()-z0)/51; print(name,'coverage matched',cov[hit].sum(),'unmatched',cov[~hit].sum(),'score contrast',obs,'two sided p',np.mean(abs(delta)>=abs(obs)-1e-12))
# Fixed raw relationship transferred to d. Also fit affine on even rows, test odd and reverse.
x,y=d[a],d[b]; print('d matches x14',sum(y==14*x%29),'raw anchors d matches',sum((y==14*x%29)&hit),'unused',sum((y==14*x%29)&~hit))
# Crossvalidation on unused 51; affine including constant shift, trained only other rows. Fixed deterministic tie-break.
M=np.array([(m,k) for m in range(1,29) for k in range(29)]); pred=(M[:,0,None]*x+M[:,1,None])%29; masks=[(~hit)&((np.arange(64)//16)%2==j) for j in [0,1]]
def cv(Y):
 eq=Y[:,None,:]==pred[None,:,:]; ans=np.zeros(len(Y),int); chosen=[]
 for j in (0,1):
  k=eq[:,:,masks[j]].sum(2).argmax(1);ans+=eq[np.arange(len(Y)),k][:,masks[1-j]].sum(1);chosen.append(k)
 return ans,chosen
obs,ks=cv(y[None]);print('d affine holdout',obs[0], 'out of',sum(~hit),'chosen',[M[k[0]].tolist() for k in ks]);rng=np.random.default_rng(502);B=10000;tail=0;mean=0
for _ in range(B//100):
 Y=np.tile(y,(100,1));Y[:,~hit]=rng.permuted(Y[:,~hit],axis=1);v,_=cv(Y);tail+=sum(v>=obs[0]);mean+=v.sum()
print('holdout shuffle tail',tail,'of',B,'mean',mean/B)
# Mirror likelihood null permutes differential within each page, excludes the unknown d0; keeps d histogram and doublet deficit.
rng=np.random.default_rng(503);B=20000;V=np.tile(d,(B,1));V[:,1:232]=rng.permuted(V[:,1:232],axis=1);V[:,232:]=rng.permuted(V[:,232:],axis=1);obs=ll[(d[r]-d[l]-12)%29].sum();null=ll[(V[:,r]-V[:,l]-12)%29].sum(1);print('mirror fixed likelihood null',sum(null>=obs),B,'mean',null.mean())
# Test exact mirror model using necessary letter residue support for known key anchor or any pair. All differences possible?
print('possible difference residues',sum(p>0),'min/max multiplicities',int(p.min()*841+.5),int(p.max()*841+.5));print('candidate letter pairs min max',int((p*841+.5).astype(int)[(d[r]-d[l]-12)%29].min()),int((p*841+.5).astype(int)[(d[r]-d[l]-12)%29].max()))
# Fixed centers; choose shift using two disjoint sets of full mirror frames, omit boundary k25 to keep sets disjoint.
q=(c!=11)&((r-l)<50);L=l[q];R=r[q];C=c[q]; shifts=np.arange(29); dif=(d[R]-d[L])%29; score=ll[(dif[None,:]-shifts[:,None])%29]
for first in [np.isin(C,[61,111]),np.isin(C,[161,211,261])]:
 second=~first;k=int(score[:,first].sum(1).argmax());print('frame split',np.unique(C[first]).tolist(),'selected',k,'test score',score[k,second].sum(),'fixed12',score[12,second].sum(),'fixed12 rank',1+sum(score[:,second].sum(1)>score[12,second].sum()))
# test likelihood via frame-wise shift randomization, which preserves entire within-frame patterns but randomizes offset.
# Choose early frames, test late, repeat with rotated shifts for each frame independently. Does +12 match between sets?
cs=np.unique(C); W=np.stack([score[:,C==j].sum(1) for j in cs]);print('full frames shift winners and rank12',[(int(j),int(w.argmax()),int(1+sum(w>w[12]))) for j,w in zip(cs,W)]);print('combined rank12',1+sum(W.sum(0)>W.sum(0)[12]))
rng=np.random.default_rng(504);B=100000;perm=rng.integers(0,29,(B,len(cs))); WW=W[np.arange(len(cs))[None,:,None],(np.arange(29)[None,None,:]+perm[:,:,None])%29];train=WW[:,:2].sum(1);test=WW[:,2:].sum(1);chosen=train.argmax(1);obsK=int(W[:2].sum(0).argmax());obsScore=W[2:].sum(0)[obsK];print('heldout frame rotation null selected',obsK,'score',obsScore,'tail',sum(test[np.arange(B),chosen]>=obsScore-1e-12),B)
