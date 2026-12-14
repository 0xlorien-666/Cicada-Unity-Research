from pathlib import Path
import numpy as np
from collections import defaultdict
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}; N=[11,17,21,25,41,44]; X=np.array([P[p] for p in N]).reshape(6,7,39)
# Each mask represents an actual grid extraction, with signs for equality constraints.
def mask(p,cols,rows=range(7)):
 m=np.zeros_like(X);m[N.index(p)][np.ix_(list(rows),[c-1 for c in cols])]=1;return m
s=[mask(p,[c]) for p,c in [(17,6),(25,22),(41,10),(11,35),(25,20)]]
a41=mask(41,[4,17,30]);a44=mask(44,[4,17,30]); rr=[mask(44,[4,17,30],[r]) for r in [1,2,3]]
e=[s[0]-s[1],s[0]-s[2],s[3]-s[4],a41-a44,rr[0]-rr[1],rr[0]-rr[2]]
extra=[mask(11,[20,21,22]),mask(25,[4,17,30])]; E=np.array(e+extra).reshape(8,6,7,3,13); R=X.reshape(6,7,3,13)
A=np.array([(k*np.arange(29)+b)%29 for k in range(1,29) for b in range(29)]); V=gp[A]; M=np.array([[np.bincount(R[:,:,j,:].ravel(),weights=E[i,:,:,j,:].ravel(),minlength=29).astype(int) for i in range(8)] for j in range(3)]); W=V@M.transpose(0,2,1);print('branch matrices shape',W.shape,'total combinations',len(A)**3)
D=defaultdict(list)
for i,v in enumerate(W[2]):D[tuple(v[:6])].append(i)
sol=[]
for i,v in enumerate(W[0]):
 for j,q in enumerate(-W[1,:,:6]-v[:6]):
  for k in D.get(tuple(q),[]): sol.append((i,j,k))
print('equality survivors',len(sol)); exact=[(i,j,k) for i,j,k in sol if np.array_equal(W[0,i,6:]+W[1,j,6:]+W[2,k,6:],[1031,1033])]; print('plus twin sums',len(exact)); print('first equality mappings (a,b) for each branch',[[[int(t//29+1),int(t%29)] for t in s] for s in sol[:20]]);print('twin mappings',[[[int(t//29+1),int(t%29)] for t in s] for s in exact[:20]])
