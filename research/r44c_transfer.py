"""R44c: p33 affine magic-code residual transfer on two predetermined channel maps."""
import sys,hashlib,re,json
from pathlib import Path
import numpy as np
raw=Path(sys.argv[1]).read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='4577ffffa5783bd3671b15237afc0e7efa2e71c3'
D=json.loads(raw);p=[a for a in D['pages']if a['number']==33][0]
assert len(re.findall('<[^>]+>',p['text']))==2
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
P=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109])
pieces=re.split('<[^>]+>',p['text']);U,L=[[A.index(c)for c in v if c in A]for v in pieces[1:]];assert [len(U),len(L)]==[81,115];assert not any(c in A for c in pieces[0]);U,L=np.array(U),np.array(L)
# independent constraints over GF29 selected greedily in canonical order
def independent(rows,rhs):
    piv={};sel=[]
    for k,r in enumerate(rows):
        v=r.copy()%29
        for j,b in sorted(piv.items()):v=(v-v[j]*b)%29
        nz=np.flatnonzero(v)
        if len(nz):
            j=nz[0];piv[j]=v*pow(int(v[j]),-1,29)%29;sel.append(k)
    return np.array(rows)[sel],np.array(rhs)[sel]
I=np.eye(49,dtype=int);sym=[I[i]-I[48-i]for i in range(24)]
Q=I.reshape(7,7,49);sums=list(Q.sum(1))+list(Q.sum(0))+[sum(Q[i,i]for i in range(7)),sum(Q[i,6-i]for i in range(7))]
H,b=independent(sym+sums,[0]*24+[1033%29]*16)
K,c=independent(sym+[v-sums[0]for v in sums[1:]],[0]*39)
assert len(H)==33 and len(K)==32
def channels(x):
    a=x[:7,:7];b=x[:7,7:][:,::-1];c=x[7:,:7][::-1];d=x[7:,7:][::-1,::-1]
    direct=np.array([a,b,c,d])
    butterfly=np.array([(a+s*b+t*c+s*t*d)*22%29 for s,t in [(1,1),(-1,1),(1,-1),(-1,-1)]])
    return np.array([direct,butterfly]).reshape(2,4,49)
def stats(u,l):
    a=np.concatenate([u,l]);X=np.array([channels(a.reshape(14,14)),channels(P[a].reshape(14,14))])
    sc=np.stack([np.sum((X@H.T-b)%29==0,axis=-1),np.sum((X@K.T-c)%29==0,axis=-1)],axis=-1)
    return sc
obs=stats(U,L);print('code ranks',len(H),len(K),'metrics order rep, channel type, number, fixed/unknown')
print('observed',obs.tolist())
rng=np.random.default_rng(4403);null=np.array([stats(rng.permutation(U),rng.permutation(L))for _ in range(5000)])
mu=null.mean(0);sd=null.std(0);z=(obs-mu)/sd;m=np.max(z);maxnull=np.max((null-mu)/sd,axis=(1,2,3,4))
print('max z',m,'at',np.unravel_index(z.argmax(),z.shape),'family >=',sum(maxnull>=m),'/5000','fixed best',obs[:,:,:,0].max(),'unknown best',obs[:,:,:,1].max())
S=Path(sys.argv[2]).read_bytes();assert hashlib.sha1(b'blob '+str(len(S)).encode()+b'\0'+S).hexdigest()=='0cff0a94f16a8603443619b6338def411c9f7bd5'
a=np.array([[int(t)for t in l.split()]for l in S.decode().strip().replace('\r','').split('\n\n')[1].splitlines()]).ravel()
assert np.all((H@a-b)%29==0) and np.all((K@(a+7)-c)%29==0)
print('source plant fixed',sum((H@a-b)%29==0),'unknown with offset',sum((K@(a+7)-c)%29==0))
