import zipfile,json,re,numpy as np
from pathlib import Path
from scipy.special import expit
from scipy.stats import fisher_exact
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import log_loss
root=Path(__file__).parent
z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:p['text'] for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages'] if p['number']<56}
W={p:[np.array([a.index(c) for c in w if c in a],int) for w in re.split(r'[-.<>0-9]+',t)] for p,t in P.items()};W={p:[w for w in ws if len(w)] for p,ws in W.items()}
rows=[];cross=np.zeros((2,2),int);gf=0;g=0;last=-1; fs=np.zeros((2,2),int); fmatched=np.zeros((2,2),int); intervals=[]
for p,ws in sorted(W.items()):
 if not ws:continue
 x=np.concatenate(ws); wid=np.repeat(np.arange(len(ws)),list(map(len,ws))); n=len(x); fidx=np.cumsum(x==0); prev=np.maximum.accumulate(np.where(x==0,np.arange(n)+g,last)); st=0
 for w in ws:
  l=len(w); b=w.sum()%2
  for j in range(5,l):
   i=st+j; y=int(x[i]==x[i-5]); recent=int(np.any(x[i-5:i+1]==0));
   # current end index of echo. F reset: F itself at zero; pre-F clock starts at book origin.
   rows.append([p,b,l,j,y,(g+i)%5,i%5,j%5,(g+i-prev[i])%5,(g+i-gf-fidx[i])%5,recent])
  # Compare two alignments at same end non-F position, both starts within same word, both non-F.
  for j in range(5,l):
   if w[j]==0 or w[j-5]==0:continue
   prior=np.flatnonzero(w[:j]!=0)
   if len(prior)<5:continue
   k=prior[-5]
   if k==j-5:continue
   r=int(w[j]==w[j-5]);s=int(w[j]==w[k]);fmatched[r,s]+=1
  st+=l
 for i in range(5,n):
  same=int(wid[i]==wid[i-5]);cross[same,0]+=1;cross[same,1]+=int(x[i]==x[i-5]);recent=int(np.any(x[i-4:i]==0));fs[recent,0]+=1;fs[recent,1]+=int(x[i]==x[i-5]);
 last=prev[-1];gf+=fidx[-1];g+=n
r=np.array(rows);p,b,l,j,y=r[:,:5].T
print('runes',g,'words',sum(map(len,W.values())),'within opportunities',len(r),'hits',y.sum()); print('crossing vs within [N,hits]',cross.tolist());print('F inside five-lag window [N,hits]',fs.tolist());print('paired nonF skip vs physical table rows physical 0/1, cols skip 0/1',fmatched.tolist());print('exact paired p',__import__('scipy').stats.binomtest(fmatched[0,1],fmatched[0,1]+fmatched[1,0],.5).pvalue if fmatched[0,1]+fmatched[1,0] else 1)
names=['book','page','word','F_reset','F_skip'];base=np.column_stack([b,(l-8)/3,(l-8)**2/9,(j==5),(j==l-1),r[:,-1]])
# phase feature: category, parity interaction. Fixed regularization C=.5; no tuning on test data.
X={name:np.column_stack([base,np.eye(5)[r[:,5+k]],np.eye(5)[r[:,5+k]]*b[:,None]]) for k,name in enumerate(names)}
X['baseline']=base; allgain={n:[] for n in names}; pagegain={n:np.zeros(56) for n in names}
for h in [0,1]:
 tr=(p>=27)==h;te=~tr
 m=LogisticRegression(C=.5,max_iter=1000).fit(base[tr],y[tr]);pred=m.predict_proba(base[te])[:,1];bl=y[te]*np.log(pred)+(1-y[te])*np.log1p(-pred)
 print('train half',h,'baseline test loss',-bl.sum(),'n',te.sum())
 for k,name in enumerate(names):
  q=X[name];m=LogisticRegression(C=.5,max_iter=1000).fit(q[tr],y[tr]);pr=m.predict_proba(q[te])[:,1];ll=y[te]*np.log(pr)+(1-y[te])*np.log1p(-pr);gain=(ll-bl)/np.log(2);allgain[name].append(gain.sum());pagegain[name]+=np.bincount(p[te],weights=gain,minlength=56)
  print(name,'test bits',round(gain.sum(),4),'even phase rates',[(int(y[te&(b==0)&(r[:,5+k]==i)].sum()),int(sum(te&(b==0)&(r[:,5+k]==i)))) for i in range(5)])
rng=np.random.default_rng(3301);boot=rng.integers(56,size=(20000,56));print('combined bits, page bootstrap interval (descriptive)')
for name in names:print(name,allgain[name],sum(allgain[name]),np.quantile(pagegain[name][boot].sum(1),[.025,.975]))
# Does a return increase the probability of a second return? Within-word adjacent five-step return pairs.
for parity in [0,1]:
 tab=np.zeros((2,2),int); control=np.zeros((2,2),int)
 for p,ws in W.items():
  for w in ws:
   if len(w)<7 or w.sum()%2!=parity:continue
   e=(w[5:]==w[:-5]).astype(int);np.add.at(tab,(e[:-1],e[1:]),1)
 print('echo continuation parity',parity,tab.tolist(),'fisher descriptive',fisher_exact(tab))
# Test whether echoes cluster more than expected even when the number of echoes is fixed.
# Random permutations condition on exact rune inventory, adjacent doublet count and echo count.
rng=np.random.default_rng(1033); B=10000; totalnull=np.zeros(B,int); ob=0; nwords=0; samples=[]; runs=[]
for p,ws in W.items():
 for w in ws:
  if len(w)<7:continue
  e=(w[5:]==w[:-5]);k=e.sum()
  if k<2:continue
  dbl=(w[1:]==w[:-1]).sum(); v=int(np.sum(e[1:]&e[:-1]));ob+=v;nwords+=1
  # Random ordering via iid continuous ranks; uniform over distinct orderings given multiset.
  null=[]
  for batch in range(10):
   ww=w[np.argsort(rng.random((10000,len(w))),axis=1)];ee=ww[:,5:]==ww[:,:-5];good=(ee.sum(1)==k)&((ww[:,1:]==ww[:,:-1]).sum(1)==dbl)
   ee=ee[good];null.extend((ee[:,1:]&ee[:,:-1]).sum(1).tolist())
   if len(null)>=1000:break
  if not null:print('no conditional controls',p,w.tolist());continue
  null=np.array(null);totalnull+=rng.choice(null,B);samples.append(len(null));runs.append((p,len(w),int(w.sum()%2),int(k),v,round(null.mean(),3)))
print('conditional continuation words',nwords,'observed',ob,'null mean',totalnull.mean(),'p',(1+np.sum(totalnull>=ob))/(B+1),'min accepted',min(samples),'word details',runs)
