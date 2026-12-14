exec(open('/mnt/data/geometry_recursive_checks.py').read().split('for i in [13,15]:')[0])
import re
from collections import Counter
T={1031,1033,1229,1259,3301,3299,809,421,2113}
for i in range(7,18):
 for p in d[i][1]['pages']:
  s=np.array([a.index(c) for c in p['text'] if c in a],dtype=int)
  if i==9: print('branch page',p['number'],len(s),int(gp[s].sum()),sp.factorint(int(gp[s].sum())),(np.where(s==0)[0]+1).tolist())
  for j,frag in enumerate(re.split(r'[.\n]+',p['text'])):
   r=[a.index(c) for c in frag if c in a];v=sum(gp[r]);
   if v in T: print('fragment hit',i,p['number'],j,len(r),v)
s=seq(9);print('branches total',len(s),sp.factorint(len(s)),sum(s),sp.factorint(int(sum(s))),int(gp[s].sum()),sp.factorint(int(gp[s].sum())))
for lag in [4,7,13,17,29,41,79]:print('lag',lag,int(sum(s[:-lag]==s[lag:])),(len(s)-lag)*sum((np.bincount(s,minlength=29)/len(s))**2))
# fixed recursive cycle and Fourier key, all phases and signs, all pages separately
keys=[];labels=[]
for base in [[1,2,4,10],[17,17,22,6],[13]]:
 for j in range(len(base)):
  for sign in [-1,1]:
   keys.append(sign*np.resize(np.roll(base,j),len(s))%29);labels.append((base,j,sign))
K=np.array(keys);sc=score((K+s)%29);b=sc.argmax();print('recursion best',labels[b],sc[b],score(s));hits=0
for _ in range(999):
 x=s.copy();ids=np.where(s!=0)[0];x[ids]=rng.permutation(s[ids]);hits+=score((K+x)%29).max()>=sc[b]
print('recursion controls',hits)
