"""R42b: 32 row-to-line boundary tests with family max controls."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
d=json.loads((root/'sections.json').read_text())[0]
assert hashlib.sha256(json.dumps(d,sort_keys=True).encode()).hexdigest()=='73482bc8e6c673bfabd8a0b4ca571dff602a20eeb08dbd1dca9df209a252cd73'
raw=bytes.fromhex((root/'canon.hex').read_text())
assert hashlib.sha256(raw).hexdigest()=='3b9b07d9a26e6d55c432d94d2661fdff3c2b348daed06821f2bdb23184a4b290'
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
GP=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109])
L=[[np.array([A.index(c)for c in s if c in A],int)for s in p['text'].splitlines()]for p in d['pages']]
print('opening lines per page',[len(p)for p in L],'numeric rows per page',[10,13,9])
lines=sum(L,[]); assert len(lines)==33 and all(len(l)for l in lines)
lens=np.array(list(map(len,lines)));ids=np.array([x.sum()for x in lines]);gp=np.array([GP[x].sum()for x in lines])
f=np.array([x[0]for x in lines]);e=np.array([x[-1]for x in lines])
targetnames=['length sum','length diff','index sum','index diff','GP sum','GP diff','next first','prev last','boundary diff']
X=np.array([lens[1:]+lens[:-1],np.diff(lens),ids[1:]+ids[:-1],np.diff(ids),gp[1:]+gp[:-1],np.diff(gp),f[1:],e[:-1],f[1:]-e[:-1]])%29
B=np.array(list(raw)).reshape(32,8)
rownames=['first','last','sum','weighted sum','alternating sum','last-first']
def get(b):
    m=np.array([b[:,0],b[:,-1],b.sum(1),b@np.arange(1,9),b@np.array([1,-1]*4),b[:,-1]-b[:,0]])%29
    return np.concatenate([m,m[:,::-1]])
def check(b):
    z=(get(b)[:,None,:]-X[None,:,:])%29
    z=z.reshape(-1,32)
    h=np.bincount((z+29*np.arange(len(z))[:,None]).ravel(),minlength=29*len(z)).reshape(12,9,29)
    idx=np.unravel_index(h.argmax(),h.shape)
    return int(h[idx]),idx
obs,i=check(B);print('candidate count',12*9*29,'best',obs,'row summary',rownames[i[0]%6],'reverse',i[0]>=6,'target',targetnames[i[1]],'offset',i[2])
n=np.array([check(np.roll(B,j,axis=0))[0]for j in range(1,32)])
print('rotation >=',sum(n>=obs),'/',len(n),'median/95/max',np.quantile(n,[.5,.95,1]).tolist())
rng=np.random.default_rng(4202)
n=np.array([check(B[rng.permutation(32)])[0]for j in range(5000)])
print('permutation >=',sum(n>=obs),'/',len(n),'median/95/max',np.quantile(n,[.5,.95,1]).tolist())
p=B.copy();p[:,0]=X[0];print('plant',check(p)[0])
