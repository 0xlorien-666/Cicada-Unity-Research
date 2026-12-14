from pathlib import Path
import numpy as np,re
root=Path(__file__).parent
exec((root/'counter_family_zoom.py').read_text().split("print('RADIX")[0])
rng=np.random.default_rng(20261212);B=10000
x=seq(text(13))[91:1559];d=np.r_[-1,np.diff(x)%29]
tag=seq(re.findall(r'<([^>]+)>',D[13]['pages'][0]['text'])[1].split('-')[1]); print('tag',tag)
# centres of complete 56-position mirrors with both adjacent 24-position gaps intact; exclude heading (8 runes).
c=np.array([i for i in range(79,len(x),80) if i-52>=8 and i+52<=len(x)])
k=np.arange(28); left=c[:,None]-1-k;right=c[:,None]+k;delta=(d[right]-d[left])%29
idx=[c[:,None]-52+np.arange(24),c[:,None]+28+np.arange(24)]
print('complete frames with both adjacent gaps',len(c),'centres',c,'pairs',delta.size)
# Fixed transforms; one gap is 24 physical movements or 24 printed values. Each yields 5 addressed values and full gap.
# Each frame independently supplies shifts, either absolute or relative to standard +15.
labels=[];models=[]
for name,ix in zip(['preceding','following'],idx):
 for rep,z in [('runes',x[ix]),('movement',d[ix])]:
  for m,v in [('sum24',z.sum(1)[:,None]),('sum5',z[:,tag].sum(1)[:,None]),('tag5 cycle',z[:,tag[k%5]]),('gap24 cycle',z[:,k%24]),('gap24 reflected',z[:,23-k%24])]:
   for s in [0,15]:
    for sign in [1,-1]:
     labels.append((name,rep,m,s,sign));models.append(np.broadcast_to((s+sign*v)%29,delta.shape))
M=np.array(models);print('candidate count',len(M)); L=LL[1]/np.log(2);baseline=L[(delta-15)%29].sum(1)
# randomize whole gap-derived frame assignments within each chronological half. Same permutation across models to preserve family dependencies.
# Following and preceding gaps overlap between successive frames. This is a conditional reassignment null, not an iid significance test.
mid=len(c)//2; split=[np.arange(mid),np.arange(mid,len(c))]
S=L[(delta[None,:,:]-M)%29].sum(2)-baseline
best=S.sum(1).argmax(); print('baseline bits',baseline.sum(),'best full',labels[best],S[best].sum())
for j in range(2):
 a,b=split[j],split[1-j];best=S[:,a].sum(1).argmax(); print('train half',j,'selected',labels[best],'training gain',S[best,a].sum(),'heldout gain',S[best,b].sum())
# Choose models on first half and score on second (and reverse for sensitivity); compare to equally searched reassignments.
null=[]
for q in range(B):
 p=np.concatenate([rng.permutation(a) for a in split]); V=L[(delta[None,:,:]-M[:,p,:])%29].sum(2)-baseline
 null.append([V.sum(1).max(),*[V[V[:,a].sum(1).argmax(),b].sum() for a,b in [split,split[::-1]]]])
null=np.array(null);obs=[S.sum(1).max(),*[S[S[:,a].sum(1).argmax(),b].sum() for a,b in [split,split[::-1]]]]
print('observed full and heldout',obs,'conditional p',((1+(null>=obs).sum(0))/(B+1)).tolist())
# Test whether the 5 selected gap addresses carry any information about frame-wide mirror score without assuming the shifts.
# Correlate tag-selected parity and zero counts with ordinary baseline evidence. Fixed eight features per gap representation.
F=[]; names=[]
for label,ix in zip(['preceding','following'],idx):
 for rep,z in [('rune',x[ix]),('movement',d[ix])]:
  for sel,w in [('all',z),('tag',z[:,tag])]:
   for feat,v in [('sum mod29',w.sum(1)%29),('parity',w.sum(1)%2),('zeros',(w==0).sum(1)),('distinct',np.array([len(set(i)) for i in w]))]:
    F.append(v);names.append((label,rep,sel,feat))
F=np.array(F,float);ok=F.std(1)>0;F=F[ok];names=[n for n,o in zip(names,ok) if o];F=(F-F.mean(1,keepdims=True))/F.std(1,keepdims=True);y=(baseline-baseline.mean())/baseline.std();r=F@y/len(y);q=np.array([max(abs(F@rng.permutation(y)/len(y))) for i in range(B)]);best=np.argmax(abs(r));print('frame strength best feature',names[best],'r',r[best],'family p',(1+sum(q>=abs(r[best])))/(B+1),'features',len(r))
print('Caveats: phase/offset previously selected, small frame count, overlapping gap registers, conditional permutation null, iid uniform GP prior; no independent plaintext test.')
# Alternative fixed prediction: unpaired gap uses zero key. Compare valid GP support and GP-frequency LLR, conditioning on nonzero moves.
# 80 consecutive positions from left mirror edge to end of following gap. Circular shifts preserve within-frame movement ordering.
f=np.bincount(G,minlength=29)/29; f=f.copy();f[0]=0;f/=f.sum();frame=d[c[:,None]-28+np.arange(80)]; valid=frame!=0; impossible=(f[frame]==0)&valid
print('zero-key gap violations',impossible[:,56:].sum(),'/',valid[:,56:].sum(),'paired',impossible[:,:56].sum(),'/',valid[:,:56].sum())
def contrast(im,v):return im[...,:56].sum(axis=(-2,-1))/v[...,:56].sum(axis=(-2,-1))-im[...,56:].sum(axis=(-2,-1))/v[...,56:].sum(axis=(-2,-1))
ob=contrast(impossible,valid); rot=(np.arange(80)[None,None,:]+rng.integers(80,size=(B,len(c),1)))%80; im=impossible[np.arange(len(c))[None,:,None],rot];v=valid[np.arange(len(c))[None,:,None],rot];q=contrast(im,v);print('zero-key relative enrichment contrast',ob,'one-sided p',(1+sum(q>=ob))/(B+1))
