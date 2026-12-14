from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from scipy.stats import chi2_contingency
from itertools import product
rng=np.random.default_rng(201)
H=np.arange(29)>=20; E=(np.arange(29)>=20)&(np.arange(29)<26); T=np.arange(29)>=26; D=np.isin(np.arange(29),[2,12,21,22,25,27,28]); masks={'nine':H,'six':E,'three':T,'five':(np.arange(29)>=20)&(np.arange(29)<25),'digraph':D,'missing digraph':H&D,'retained digraph':D&~H}
# Derive boundaries from the actual transcription, not fixed widths.
def boundaries(i):
 out={k:[] for k in ['section','page','line','word']};off=0
 for p,t,r in page_arrays(i):
  out['page'].append(off); n=off
  for line in t.splitlines():
   if len(seq(line)):out['line'].append(n)
   n+=len(seq(line))
  n=off
  for w in re.split('[^'+a+']+',t):
   if len(w):out['word'].append(n);n+=len(w)
  off+=len(r)
 out['section']=[0];return {k:set(v) for k,v in out.items()}
labels=[]; preds={}; truth={}
for i in [1,5,16]:
 r=raw(i);F=np.flatnonzero(r==0); truth[i]=np.isin(F,d[i][1]['transformers'][0]['interrupt_indices']);b=boundaries(i);arr=[];lab=[]
 for name,m in masks.items():
  for reset,bd in b.items():
   for init,resetF,mode in product([0,1],[False,True],['toggle','set','clear']):
    state=init;pr=[]
    for j,c in enumerate(r):
     if j in bd:state=init
     if c==0:
      pr.append(state)
      if resetF:state=init
     elif m[c]:state=state^1 if mode=='toggle' else int(mode=='set')
    arr.append(pr);lab.append((name,reset,init,resetF,mode))
 preds[i]=np.array(arr,bool);labels=lab
 print('CONTROL',i,'F',len(F),'skip',truth[i].sum(),'exact models',sum(np.all(preds[i]==truth[i],1)),flush=True)
# balanced accuracy per section, avoiding domination by Welcome.
def ba(p,y):return (p[:,y].mean(1)+(~p[:,~y]).mean(1))/2
scores={i:ba(preds[i],truth[i]) for i in preds}; stack=np.array(list(scores.values()));
print('models',len(labels),'universal exact',sum(np.all(stack==1,axis=0)))
for i in preds:
 train=np.mean([scores[j] for j in preds if j!=i],axis=0);best=np.flatnonzero(np.isclose(train,train.max()));j=best[0]; print('holdout',i,'train',train[j],'tied',len(best),'chosen',labels[j],'test BA',scores[i][j],'correct',sum(preds[i][j]==truth[i]),'range BA',scores[i][best].min(),scores[i][best].max())
j=stack.mean(0).argmax();print('best pooled descriptive',labels[j],stack[:,j]);
# Fixed historical mask and selected structural tests: page-resolved transition and F adjacency.
# Test high-mask runs and counts of F with an adjacent missing rune. Conditional null keeps F positions and all frequencies per page.
def stat(r):
 h=H[r];f=r==0; return np.array([np.sum(h[1:]&h[:-1]),np.sum(h[:-1]&f[1:]),np.sum(f[:-1]&h[1:]),np.sum((np.cumsum(h)%2==1)&f)])
print('section high-mask count / adjacent missing pairs / previous missing before F / following missing after F / parity-selected F; null standardized deviations and two-sided empirical probabilities')
for i in range(7,16):
 P=[r for _,_,r in page_arrays(i)];obs=sum(map(stat,P));N=999;null=[]
 for _ in range(N):
  tot=np.zeros(4,int)
  for r in P:
   x=r.copy();ix=np.flatnonzero(x!=0);x[ix]=rng.permutation(x[ix]);tot+=stat(x)
  null.append(tot)
 null=np.array(null);mu=null.mean(0);sd=null.std(0);p=(1+np.sum(abs(null-mu)>=abs(obs-mu),axis=0))/(N+1)
 print(i,len(raw(i)),int(H[raw(i)].sum()),obs.tolist(),'mean',mu.round(2).tolist(),'z',((obs-mu)/sd).round(2).tolist(),'p',p.tolist(),flush=True)
# Fixed Roots key selected in previous work; per-page descriptive scores and a leave-last-three-out search on 72 prespecified variants.
c=np.full((29,29),.5)
for i in solved:
 x=decode(i);np.add.at(c,(x[:-1],x[1:]),1)
L=np.log(c/c.sum(1,keepdims=True));Q=L-np.log(c.sum(0)/c.sum());P=[r for _,_,r in page_arrays(9)];r=np.concatenate(P);n=len(r);t=np.arange(n);b=np.concatenate([np.arange(len(x)) for x in P]); starts=np.cumsum([0]+[len(x) for x in P]);M=(t%464>=20)&(t%464<200);K=[];labs=[]
for nm,m in [('historical',M),('historical_page',(b%464>=20)&(b%464<200)),('transposed',((np.arange(464)>=20)&(np.arange(464)<200)).reshape(16,29).T.ravel()[t%464])]:
 for inv in [False,True]:
  clock=np.maximum(np.cumsum(m^inv)-1,0)
  for s in [0,20,173,200]:
   for sign in [-1,1]:
    K.append(sign*(ps[s+clock]-1)%29);labs.append((nm,inv,s+1,sign))
K=np.array(K);train=np.arange(n-1)<starts[4]-1;test=np.arange(n-1)>=starts[4];
def scores2(x):
 y=(K+x)%29; v=Q[y[:,:-1],y[:,1:]];return v[:,train].mean(1),v[:,test].mean(1)
a1,a2=scores2(r);j=a1.argmax();print('Roots chronological split 4 pages training 3 heldout, candidate count',len(K),'winner',labs[j],'train',a1[j],'test',a2[j]);N=999;hit=0;nh=0
for _ in range(N):
 x=r.copy()
 for lo,hi in zip(starts,starts[1:]):
  ix=np.arange(lo,hi);ix=ix[x[ix]!=0];x[ix]=rng.permutation(x[ix])
 v,w=scores2(x);hit+=w[v.argmax()]>=a2[j];nh+=v.max()>=a1[j]
print('Roots split null train',nh,'test',hit,'/',N)
old=labs.index(('historical',False,201,-1));y=(K[old]+r)%29; print('prior Roots fixed model per page adjusted',[round(float(Q[y[lo:hi-1],y[lo+1:hi]].mean()),4) for lo,hi in zip(starts,starts[1:])]);print('prior Roots fixed model train/test',a1[old],a2[old]);
