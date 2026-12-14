from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from itertools import combinations
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
N=[11,17,21,25,41,44]; X=np.array([P[p] for p in N]); W=np.array([[1 if j in k else -1 for j in range(6)] for k in combinations(range(6),3)])
counts=np.ones((29,29))
for i in solved:
 s=decode(i); np.add.at(counts,(s[:-1],s[1:]),1)
log=np.log(counts/counts.sum(1,keepdims=True))
def candidates(x):
 y=np.concatenate([(W@x)%29,(W@gp[x])%29]);return np.concatenate([y,y[:,::-1]])
def scores(x):
 y=candidates(x);return log[y[:,:-1],y[:,1:]].mean(1)
sc=scores(X);best=int(sc.argmax());print('observed',best,sc[best], 'fixed weights',W[best%20].tolist(),'raw scores',[float(log[s[:-1],s[1:]].mean()) for s in X]);print('candidate frequencies',np.bincount(candidates(X)[best],minlength=29).tolist())
rng=np.random.default_rng(9813);B=4999
for mode in ['page_shuffle_F_fixed','39_chunk_shuffle_F_fixed','circular_shift','seven_row_permutation']:
 gt=gtfixed=0;vmean=0
 for _ in range(B):
  Y=X.copy()
  for i in range(6):
   if mode=='circular_shift':Y[i]=np.roll(X[i],int(rng.integers(273)))
   elif mode=='seven_row_permutation':Y[i]=X[i].reshape(7,39)[rng.permutation(7)].ravel()
   else:
    for start in range(0,273,39 if mode.startswith('39') else 273):
     ids=np.arange(start,min(start+(39 if mode.startswith('39') else 273),273));ids=ids[X[i,ids]!=0];Y[i,ids]=rng.permutation(X[i,ids])
  s=scores(Y);gt+=s.max()>=sc[best];gtfixed+=s[best]>=sc[best];vmean+=s.max()
 print(mode,'full search exceed',gt,'fixed posthoc',gtfixed,'/',B,'mean max',vmean/B)
