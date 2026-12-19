'''Post-hoc observation from the centered modes: test odd moment cancellation and calibrated null; no held-out discovery claim.'''
import hashlib,sys
import numpy as np
from pathlib import Path
from numpy.lib.stride_tricks import sliding_window_view
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';b=Path(sys.argv[1]).read_bytes(); assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()=='4ba23d8d01a8fefbc2c66fb8330404789214d8c2';pages=[[A.index(x) for x in s if x in A] for s in b.decode().split('%')[15:]]
X=np.concatenate([sliding_window_view(p,7) for p in pages[:56] if len(p)>=7]);loc=np.array([(i,j+1) for i,p in enumerate(pages[:56]) for j in range(max(0,len(p)-6))]);
# T2 plus=[6,3,1,0,0,1,3], negative is reversed. T2+T3 = 4*(x6-x0)+(x5-x1); orientation independent exact zero.
W=np.array([6,3,1,0,0,1,3]);V=W[::-1]
def metric(y):
    z=4*(y[:,6]-y[:,0])+y[:,5]-y[:,1];zero=z==0;f=(y@W%91==0);r=(y@V%91==0);return np.array([zero.sum(),(zero&f).sum(),(zero&r).sum(),(zero&(f|r)).sum()]),zero,f,r
obs,zero,f,r=metric(X);print('obs cancellation, +, -, either',obs,'locations',loc[zero&(f|r)].tolist());print('exact weighted sums',[(loc[k].tolist(),int(X[k]@W),int(X[k]@V)) for k in np.flatnonzero(zero&(f|r))]);
rng=np.random.default_rng(91);null=np.array([metric(np.r_[0,rng.permutation(np.arange(1,29))][X])[0] for _ in range(4000)]);print('null avg',null.mean(axis=0),'upper tail',(1+(null>=obs).sum(axis=0))/4001,'lower tail',(1+(null<=obs).sum(axis=0))/4001)
