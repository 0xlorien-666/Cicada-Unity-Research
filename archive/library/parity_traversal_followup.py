import zipfile,json,re,numpy as np
from pathlib import Path
from scipy.stats import binomtest
root=Path(__file__).parent
z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᚚ' if False else 'ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:p['text'] for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages']}
W={p:[np.array([a.index(c) for c in w if c in a],int) for w in re.split(r'[-.<>0-9]+',t)] for p,t in P.items() if p<56}
W={p:[w for w in ws if len(w)] for p,ws in W.items()}
rng=np.random.default_rng(33010529);B=20000
# A fixed comparison: nonzero lag-five displacement distribution. Does reversing odd words align their directed displacement distribution with even words?
# Exclude zeros so the existing parity effect cannot give a false improvement.
H=np.zeros((2,2,29),int);hist=[];half=[];par=[]
# Also adjacent echoes, conditional on number of echoes per word; conditional null uniform positions, not a full cipher null.
O=np.zeros((2,2),int);N=np.zeros((2,2),int);J=np.zeros((B,2,2),int);expected=np.zeros((2,2));A=np.zeros((2,2),int);Z=np.zeros((B,2,2),int)
for p,ws in W.items():
 for w in ws:
  if len(w)<6:continue
  b=int(w.sum()%2);h=int(p>=27);v=(w[5:]-w[:-5])%29;v=v[v!=0];c=np.bincount(v,minlength=29);H[h,b]+=c;hist.append(c);half.append(h);par.append(b)
  e=w[5:]==w[:-5];m=len(e);k=sum(e);O[h,b]+=sum(e[1:]&e[:-1]);N[h,b]+=max(0,m-1);expected[h,b]+=k*(k-1)/m
  # Reversal leaves all echoes and their adjacency invariant, but flips early vs late placement.
  weights=np.arange(m)*2-(m-1);s=int(np.sum(weights*e));A[h,b]+=s;Z[:,h,b]+=s*rng.choice([-1,1],B)
  if k>=2 and k<m:
   masks=np.zeros((B,m),bool);ix=np.argpartition(rng.random((B,m)),k-1,axis=1)[:,:k];np.put_along_axis(masks,ix,True,axis=1);J[:,h,b]+=(masks[:,1:]&masks[:,:-1]).sum(1)
  elif k==m:J[:,h,b]+=m-1
hist=np.array(hist);half=np.array(half);par=np.array(par);neg=(-np.arange(29))%29
# Conditional nonzero signed probability, train shared base distribution vs odd-reversed model.
def score(H):
 vals=[]
 for k in [0,1]:
  train=H[k];test=H[1-k];base=train.sum(0)[1:]+.5;base/=base.sum();alt=(train[0]+train[1,neg])[1:]+.5;alt/=alt.sum()
  vals.append(float(np.dot(test.sum(0)[1:],np.log(base))-np.dot((test[0]+test[1,neg])[1:],np.log(alt))))
 return -np.array(vals)
print('nonzero displacement counts',H.sum(2));print('odd reversal held-out log-likelihood gain (train first, train second)',score(H))
# Whole-word random reversals, preserve parity, echo count, magnitudes and within-word correlations. Batch for memory.
D=[]
for start in range(0,B,250):
 n=min(250,B-start);R=rng.integers(0,2,size=(n,len(hist)));Hs=np.zeros((n,2,2,29),int)
 for h in [0,1]:
  for b in [0,1]:
   idx=(half==h)&(par==b);X=hist[idx];Hs[:,h,b]=X.sum(0)+R[:,idx]@(X[:,neg]-X)
 for h in Hs:D.append(score(h))
D=np.array(D);s=score(H);print('direction null mean',D.mean(0),'upper p',(1+(D>=s).sum(0))/(B+1),'combined p',(1+sum(D.sum(1)>=s.sum()))/(B+1))
print('adjacent lag5 echoes observed',O,'opportunities',N,'conditional expected',expected)
print('adjacent conditional p per parity', (1+(J.sum(1)>=O.sum(0)).sum(0))/(B+1))
# difference of excess adjacency counts (normalized by opportunities)
obs=((O-expected)/N).sum(0);null=((J-expected)/N).sum(1);contrast=obs[0]-obs[1];print('adjacency parity contrast',contrast,'p',(1+sum(null[:,0]-null[:,1]>=contrast))/(B+1))
print('echo location moment, positive=end, halves x parity',A,'two-sided p',(1+(abs(Z)>=abs(A)).sum(0))/(B+1));print('heldout sign agreement',np.sign(A[0])==np.sign(A[1]));print('direction by parity combined p',(1+sum(abs(Z.sum(1)[:,0]-Z.sum(1)[:,1])>=abs(A.sum(0)[0]-A.sum(0)[1])))/(B+1))
# Parity of neighbouring word as predictor of current lag-five hit, independent of current parity. Within-page shuffle of neighbor word parities (not all sequences independent).
# Fixed statistic stratified by current parity; count echo events per eligible pair.
rows=[]
for p,ws in W.items():
 for i,w in enumerate(ws):
  if len(w)<6 or i==0 or i==len(ws)-1:continue
  rows.append((p,int(w.sum()%2),int(ws[i-1].sum()%2),int(ws[i+1].sum()%2),int(sum(w[5:]==w[:-5])),len(w)-5))
r=np.array(rows);print('neighbor parity table (current, previous/next, neighbor, hits, opportunities)')
for b in [0,1]:
 for k in [2,3]:
  for v in [0,1]:
   q=r[(r[:,1]==b)&(r[:,k]==v)];print(b,k,v,q[:,4:].sum(0))
# Local six-rune window vs whole-word parity, exclude length6 where they coincide mechanically.
T=np.zeros((2,2,2,2),int); perword=[]
for p,ws in W.items():
 for w in ws:
  if len(w)<7:continue
  h=int(p>=27);b=int(w.sum()%2);loc=np.convolve(w,np.ones(6,int),'valid')%2;eq=(w[5:]==w[:-5]).astype(int)
  t=np.zeros((2,2,2),int);np.add.at(t,(np.full(len(eq),b),loc,eq),1);T[h]+=t;perword.append((h,w))
print('local x whole table, sum halves: whole parity, window parity, [miss,hit]',T.sum(0))
# Heldout Bernoulli probability (whole vs local vs both), Laplace smoothed, evaluate per pair. No fit on heldout.
def ll(A):
 vals=[]
 for h in [0,1]:
  tr=A[h];te=A[1-h];
  probs=[np.broadcast_to((tr.sum((0,1))+1)/(tr.sum()+2),(2,2,2)),np.broadcast_to((tr.sum(1)+1)[:,None,:]/(tr.sum((1,2))+2)[:,None,None],(2,2,2)),np.broadcast_to((tr.sum(0)+1)[None,:,:]/(tr.sum((0,2))+2)[None,:,None],(2,2,2)),(tr+1)/(tr.sum(2)+2)[:,:,None]]
  vals.append([float((te*np.log(p)).sum()) for p in probs])
 return np.array(vals)
print('heldout LL models constant, whole, local, both',ll(T));print('gain vs constant',ll(T)-ll(T)[:,:1])
# Exact word reversals cannot change the counts of local or whole parity. Instead rotate each word; preserve composition and circular closure counts.
U=np.zeros((B,2,2,2,2),int)
for h,w in perword:
 n=len(w);b=int(w.sum()%2);ar=[]
 for j in range(n):
  v=np.roll(w,j);l=np.convolve(v,np.ones(6,int),'valid')%2;e=(v[5:]==v[:-5]).astype(int);t=np.zeros((2,2,2),int);np.add.at(t,(np.full(len(e),b),l,e),1);ar.append(t)
 U[:,h]+=np.array(ar)[rng.integers(n,size=B)]
s=ll(T).sum(0);vals=np.array([ll(u).sum(0) for u in U]); print('whole vs local heldout advantage',s[1]-s[2],'rotation p',(1+sum(vals[:,1]-vals[:,2]>=s[1]-s[2]))/(B+1));print('both vs whole heldout advantage',s[3]-s[1],'rotation p',(1+sum(vals[:,3]-vals[:,1]>=s[3]-s[1]))/(B+1))
