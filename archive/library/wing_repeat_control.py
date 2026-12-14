from pathlib import Path
import re,numpy as np,sympy as sp
R=Path(__file__).parent;A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';gp=np.array(list(sp.primerange(2,110)))
raw={int(p):t for p,t in re.findall(r'#(\d+)\n([^#]+)',(R/'wing_transcription.txt').read_text())};x=[];pg=[];ends=[]
for p,t in raw.items():
 for c in t:
  if c in A:x.append(A.index(c));pg.append(p)
  elif c=='.' and x and (not ends or ends[-1]!=len(x)):ends.append(len(x))
if ends[-1]!=len(x):ends.append(len(x))
x=np.array(x);pg=np.array(pg);starts=np.r_[0,ends[:-1]];prime=np.zeros(160000,bool);prime[list(sp.primerange(2,len(prime)))]=1
repeats=np.flatnonzero(x[:-1]==x[1:]);print('Observed adjacent identical runes',len(repeats),'at',repeats.tolist());print('Page adjacent repeat counts',[sum((x[:-1]==x[1:])&(pg[:-1]==p)) for p in raw]);print('Observed prime units',sum(prime[np.add.reduceat(gp[x],starts)]))
# MCMC uniform target conditional on page inventories, F positions and exact repeat count.
# Symmetric proposal: two uniformly chosen non-F locations on one page, separated by >=2.
# Keep per-page repeat count by never changing page-edge positions, and constrain total changes to zero.
# This additionally preserves actual first and last runes of each page. Chains start from observed data.
B=512;row=np.arange(B);g=[]
for p in raw:
 ix=np.flatnonzero(pg==p);g.append(ix[1:-1][x[ix[1:-1]]!=0])
rng=np.random.default_rng(3301121);q=np.tile(x,(B,1));acc=0;trials=0;records=[];batch=[]
for step in range(48000):
 ix=g[step%len(g)];i=rng.choice(ix,B);j=rng.choice(ix,B);a=q[row,i];b=q[row,j]
 old=(q[row,i-1]==a).astype(int)+(q[row,i+1]==a)+(q[row,j-1]==b)+(q[row,j+1]==b)
 new=(q[row,i-1]==b).astype(int)+(q[row,i+1]==b)+(q[row,j-1]==a)+(q[row,j+1]==a)
 ok=(abs(i-j)>1)&(old==new);acc+=sum(ok);trials+=B;q[row[ok],i[ok]]=b[ok];q[row[ok],j[ok]]=a[ok]
 if step>=8000 and (step+1)%1000==0:
  vals=prime[np.add.reduceat(gp[q],starts,axis=1)].sum(1);records.extend(vals.tolist());batch.append((step+1,int(sum(vals>=7)),round(float(vals.mean()),3)))
assert np.all((q[:,:-1]==q[:,1:]).sum(1)==len(repeats));assert np.all(q[:,x==0]==0)
print('MCMC chains',B,'steps per chain',48000,'burn-in',8000,'sample interval',1000,'acceptance',acc/trials,'samples',len(records),'tail',sum(np.array(records)>=7),'empirical rate',sum(np.array(records)>=7)/len(records),'mean',np.mean(records));print('Batch summaries',batch);print('final average changed positions',np.mean((q!=x).sum(1)))
