import numpy as np, json, zipfile, itertools, hashlib
from pathlib import Path
from sympy import primerange
path=Path(__file__).with_name('cicada_tools-main.zip')
z=zipfile.ZipFile(path)
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
gp=np.array(list(primerange(2,110)))
pr=np.array(list(primerange(2,30000)))
def load(i):return json.loads(z.read(next(n for n in z.namelist() if n.endswith('section.json') and f'/{i:03d}_' in n)))
def seq(t):return np.array([a.index(x) for x in t if x in a],dtype=int)
d=load(16); lines=[seq(l) for l in d['pages'][0]['text'].splitlines() if len(seq(l))]; c=np.concatenate(lines); fs=np.flatnonzero(c==0); spans=np.split(np.arange(len(c)),np.cumsum(list(map(len,lines)))[:-1]);
# Generate oracle from archive, not supplied to candidate enumeration except exact line sums.
known=np.array(d['transformers'][0]['interrupt_indices']); ids=np.setdiff1d(np.arange(len(c)),known); p=c.copy(); p[ids]=(c[ids]-(pr[:len(ids)]-1))%29
T=np.array([gp[p[s]].sum() for s in spans]); print('archive sha256',hashlib.sha256(path.read_bytes()).hexdigest());print('PAGE56 length',len(c),'F positions (1-based)',fs+1,'line lengths',list(map(len,lines)),'oracle checksums',T)
# offset from 1 through 1000, plus/minus, all possible skip subsets; compare every line.
N=1000; K=pr[np.arange(N)[:,None]+np.arange(len(c))[None,:]]-1
meta=[]; scores=[]; exact=[]
for bits in itertools.product([0,1],repeat=len(fs)):
 skip=fs[np.array(bits,dtype=bool)]; ix=np.setdiff1d(np.arange(len(c)),skip)
 for sign in [-1,1]:
  dec=np.tile(c,(N,1));dec[:,ix]=(c[ix]+sign*K[:,:len(ix)])%29
  scores.append(np.stack([gp[dec[:,s]].sum(1) for s in spans],axis=1)); exact.extend(np.all(dec==p,axis=1));meta.extend((j+1,sign,tuple(skip+1)) for j in range(N))
scores=np.concatenate(scores); exact=np.array(exact); alive=np.ones(len(meta),bool);print('candidates',len(meta))
for j in range(len(spans)):
 alive &= scores[:,j]==T[j]; print('line',j+1,'remaining',alive.sum())
 if alive.sum()<=5:print('survivors',[(meta[i],bool(exact[i])) for i in np.flatnonzero(alive)])
# leave-one-line-out: number of candidates satisfying each single line (order matters)
print('single checksum counts',np.sum(scores==T,axis=0).tolist())
# disambiguation under independently generated oracle for arbitrary line order
for j in range(len(spans)):
 for k in range(j+1,len(spans)):
  n=np.sum((scores[:,j]==T[j])&(scores[:,k]==T[k])); print('pair',j+1,k+1,'survivors',n)
# A/B/C use independent parable values as hypothetical targets; exhaustive affine mappings
q=seq(load(9)['pages'][5]['text']); fr=[q[17:38],q[38:45],q[45:68]]; print('ROOTS fragments',[(len(f),int(gp[f].sum())) for f in fr]); maps=np.array(list(itertools.product(range(1,29),range(29)))); vals=np.stack([gp[(maps[:,0,None]*f+maps[:,1,None])%29].sum(1) for f in fr],axis=1)
print('self-derived targets matches',maps[np.all(vals==[1033,279,1229],axis=1)].tolist())
# authentic checksum factors as possible targets only for longer spans; seven-rune sum cannot exceed 763
for u,v in itertools.permutations([1031,1229,1259],2):
 m=(vals[:,0]==u)&(vals[:,2]==v); print('Parable A,C targets',u,v,'survivors',m.sum(),'mappings',maps[m].tolist(),'B sums',vals[m,1].tolist())
# rank and indistinguishable ciphertext variables
F=np.stack([np.bincount(f,minlength=29) for f in fr]); print('frequency matrix rank',np.linalg.matrix_rank(F),'observed symbols',np.sum(F.sum(0)>0)); groups={}
for i,col in enumerate(F.T):
 if col.sum():groups.setdefault(tuple(col),[]).append(i)
print('equal nonzero columns',[(k,v) for k,v in groups.items() if len(v)>1]);
for k in range(1,len(T)+1):
 wins=[]
 for subset in itertools.combinations(range(len(T)),k):
  match=np.all(scores[:,subset]==T[list(subset)],axis=1)
  if match.sum()==1 and exact[np.flatnonzero(match)[0]]:wins.append(tuple(i+1 for i in subset))
 if wins: print('minimum unique checksum subset size',k,'subsets',wins);break
