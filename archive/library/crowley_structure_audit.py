from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
import itertools
from scipy.stats import chi2
x=raw(7); assert len(x)==729
c=np.ones((29,29))
for i in solved:
 v=decode(i);np.add.at(c,(v[:-1],v[1:]),1)
l=np.log(c/c.sum(axis=1,keepdims=True))
# fixed six ternary coordinate axes, only permutations, no fit to rune values
P=list(itertools.permutations(range(6)))
I=np.array([np.arange(729).reshape((3,)*6).transpose(p).ravel() for p in P])
def score(v):return l[v[...,:-1],v[...,1:]].mean(-1)
s=score(x[I]); j=s.argmax();print('CROSS 720 axis perms', 'raw',score(x),'best',s[j], 'axes',P[j], 'known solved',[(i,round(float(score(decode(i))),4)) for i in solved]);
# shuffle within each page, fixing F positions, rerun full search
rng=np.random.default_rng(27); b=np.cumsum([0]+[len(r) for p,t,r in page_arrays(7)]); hits=0
for k in range(199):
 y=x.copy()
 for lo,hi in zip(b[:-1],b[1:]):
  ids=np.flatnonzero(x[lo:hi]!=0)+lo;y[ids]=rng.permutation(x[ids])
 hits+=score(y[I]).max()>=s[j]
print('CROSS controls',hits,199)
# examine 22 single-letter / 7 digraph partition in each section and original page40
D=np.array([2,12,21,22,25,27,28]);print('digraph sums',gp[D].tolist(),gp[D].sum(),gp.sum()-gp[D].sum());print('SECTION counts',[(i,len(raw(i)),int(np.isin(raw(i),D).sum())) for i in range(7,16)])
print('page40',[(len(r),int(gp[r].sum()),int(np.isin(r,D).sum())) for p,t,r in page_arrays(14) if p['number']==40])
# byte offset tests based on Crowley book identifiers and derived dimensions
z2=zipfile.ZipFile(Path(__file__).with_name('iddqd-master.zip')); names=[n for n in z2.namelist() if n.lower().endswith('/wisdom')]; print('wisdom candidates',names)
if names:
 w=np.frombuffer(z2.read(names[0]),dtype=np.uint8); print('bytes',len(w));
 for k in [27,31,58,111,220,231,273,418,421,500,777,913,1680]:
  if k>=len(w):continue
  v=w[k:]^w[:-k]; print('XOR',k,'n',len(v),'same',int((v==0).sum()),'printable',round(float(((v>=32)&(v<=126)).mean()),4))
