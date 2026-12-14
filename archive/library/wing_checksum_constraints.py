from pathlib import Path
from itertools import product
import re,numpy as np
from sympy import primerange,primepi
R=Path(__file__).parent
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; GP=np.array(list(primerange(2,110)))
raw={int(p):t for p,t in re.findall(r'#(\d+)\n([^#]+)',(R/'wing_transcription.txt').read_text())}
seq=[];cuts=[]; pages=[]
for p,t in raw.items():
 for ch in t:
  if ch in A:seq.append(A.index(ch));pages.append(p)
  elif ch=='.' and len(seq) and (not cuts or cuts[-1]!=len(seq)):cuts.append(len(seq))
if cuts[-1]!=len(seq):cuts.append(len(seq))
x=np.array(seq);pg=np.array(pages);starts=np.r_[0,cuts[:-1]]; ends=np.array(cuts); n=ends-starts
assert len(x)==1433 and len(n)==23 and GP[x].sum()==74431
prime=np.zeros(109*len(x)+1,bool);prime[list(primerange(2,len(prime)))]=1
h=np.array([np.bincount(x[i:j],minlength=29) for i,j in zip(starts,ends)])
S=h@GP; obs=prime[S]
print('unit start/end inclusive page span length F GP prime ordinal shifts with prime sum / 29, shifts with original exact sum /29')
shift=np.array([GP[(np.arange(29)+b)%29] for b in range(29)])
sums=h@shift.T; ps=prime[sums]; exact=sums==S[:,None]
for i in range(len(h)):
 print(i+1,starts[i],ends[i]-1,str(pg[starts[i]])+'-'+str(pg[ends[i]-1]),n[i],h[i,0],S[i],int(primepi(int(S[i]))) if obs[i] else '-',ps[i].sum(),exact[i].sum())
print('prime units',np.where(obs)[0]+1,'candidate shifts prime-only counts',ps[obs].sum(1),'exact original checksum counts',exact[obs].sum(1))
print('Independent shifts seven selected units total possibilities',29**int(obs.sum()),'after prime constraints',np.prod(ps[obs].sum(1)), 'bits removed',np.sum(np.log2(29/ps[obs].sum(1))))
# uniform global affine transformation (not a candidate strong cipher); prime scores split by wholly disjoint pages
keys=np.array(list(product(range(1,29),range(29)))); vals=GP[(keys[:,0,None]*np.arange(29)+keys[:,1,None])%29]; ss=h@vals.T; z=prime[ss].T; ex=(ss==S[:,None]).T
tr=pg[ends-1]<=29;te=pg[starts]>=30;print('train unit indices',np.where(tr)[0]+1,'test',np.where(te)[0]+1,'straddle',np.where(~(tr|te))[0]+1)
print('affine all',len(keys),'identity counts total train test',obs.sum(),obs[tr].sum(),obs[te].sum())
print('affine prime count histogram',np.bincount(z.sum(1)).tolist())
print('global transformations satisfying all seven observed prime statuses',keys[z[:,obs].all(1)].tolist())
print('global transformations satisfying exact original seven sums',keys[ex[:,obs].all(1)].tolist())
rank=z[:,tr].sum(1); best=rank.max(); pick=rank==best
print('highest train',best,'number tied',pick.sum(),'test scores',z[pick][:,te].sum(1).tolist(),'keys',keys[pick].tolist(),'best total',z.sum(1).max(),'number tied',sum(z.sum(1)==z.sum(1).max()))
# F-preserving affine-style permutations: permute non-F by cyclic shift within 28 others, and reflected shift.
perm=[]; pkeys=[]
for sign,b in product([1,-1],range(28)):
 perm.append(np.r_[0,1+(sign*np.arange(28)+b)%28]);pkeys.append((sign,b))
zz=prime[h@GP[np.array(perm)].T].T; print('F fixed 56 permutations: histogram',np.bincount(zz.sum(1)).tolist(),'all seven',np.array(pkeys)[zz[:,obs].all(1)].tolist())
# Section-local null: prime distribution with known composition & F locations; test number of exact selected prime positions, and split controls. independent permutations per sample.
rng=np.random.default_rng(271433); groups=[np.flatnonzero((pg==p)&(x!=0)) for p in raw]; v=GP[x]; N=30000; totals=[]; selected=[]; train=[];test=[]; unit_hits=np.zeros(len(h),int)
for _ in range(N//250):
 q=np.tile(v,(250,1))
 for g in groups:q[:,g]=rng.permuted(q[:,g],axis=1)
 ss=np.add.reduceat(q,starts,axis=1); pr=prime[ss];totals.extend(pr.sum(1));selected.extend(pr[:,obs].sum(1));train.extend(pr[:,tr].sum(1));test.extend(pr[:,te].sum(1));unit_hits+=pr.sum(0)
print('null p total >= observed', (1+sum(np.array(totals)>=obs.sum()))/(N+1),'train p',(1+sum(np.array(train)>=obs[tr].sum()))/(N+1),'test p',(1+sum(np.array(test)>=obs[te].sum()))/(N+1))
print('individual prime null probabilities',np.round(unit_hits/N,4).tolist())
# Exact toy one-erasure example for known checksum (use checksum rather than merely prime).
i=np.where(obs)[0][0]; ii=starts[i]; actual=int(GP[x[ii]]); known=int(S[i]-actual); print('exact-checksum erasure example unit',i+1,'length',n[i],'total',S[i],'sum known remainder',known,'missing GP',actual,'missing rune index',x[ii])
# Count possible ordered rune pairs completing same target after two erasures, using first two runes of each prime unit.
for i in np.where(obs)[0]:
 t=int(GP[x[starts[i]:starts[i]+2]].sum()); pairs=np.argwhere(GP[:,None]+GP[None,:]==t); print('two erasures unit',i+1,'target',t,'ordered pairs',len(pairs))
