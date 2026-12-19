"""R43d: independently sourced checksum alignment and oracle fragility."""
import json,re,sys,hashlib,itertools
from pathlib import Path
import numpy as np
D=json.loads(Path(sys.argv[1]).read_text())
T=json.loads(Path(sys.argv[2]).read_text())[1]
raw=bytes.fromhex(Path(sys.argv[3]).read_text())
assert hashlib.sha256(raw).hexdigest()=='3b9b07d9a26e6d55c432d94d2661fdff3c2b348daed06821f2bdb23184a4b290'
assert hashlib.sha256(json.dumps(T,sort_keys=True).encode()).hexdigest()=='fcf622f82d7a8bf3f8732349c465b03e87e2ec31d9edd06c19332f3f56c32a34'
assert hashlib.sha256(json.dumps(D['007_sign_post_cross']['data'],sort_keys=True).encode()).hexdigest()=='73482bc8e6c673bfabd8a0b4ca571dff602a20eeb08dbd1dca9df209a252cd73'
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
P=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109],dtype=np.int64)
def seq(s):return np.array([A.index(c)for c in s if c in A],dtype=np.int64)
def groups(pages):
    return [q for s in re.split('[-.]',''.join(p['text']for p in pages))if len(q:=seq(s))]
G=groups(D['007_sign_post_cross']['data']['pages'])
t=seq(''.join(p['text']for p in T['pages']if p['number']in (49,50,51)))
def profile(q):
    w=np.arange(1,len(q)+1);return np.array([q@w,P[q]@w,q@(w*w),q@P[q]])
X=np.array([profile(q)for q in G]).T%29;assert len(t)==len(G)==158
def check(t):
    best=None
    for d in [1,-1]:
        for j,x in enumerate(X):
            h=np.bincount((t[::d]-x)%29,minlength=29)
            z=(int(h.max()),d,j,int(h.argmax()),int(h[0]))
            if best is None or z[0]>best[0]:best=z
    return best
m=check(t);null=np.array([check(np.roll(t,j))[0]for j in range(1,158)])
print('single best (matches,direction,profile,shift,zero)',m,'null>=',sum(null>=m[0]),'/',len(null),'plant',check(X[1])[0])
n=int.from_bytes(raw,'big');ds=[]
while n:
    n,r=divmod(n,29);ds.append(r)
assert len(ds)>=316
channels=np.array([t,ds[:158],ds[158:316]])
print('base29 digits',len(ds),'unused',len(ds)-316)
def joint(c):
    best=None
    for d in [1,-1]:
        for perm in itertools.permutations(range(3)):
            z=(c[list(perm),::d]-X[:3])%29
            h=np.array([np.bincount(y,minlength=29)for y in z]);shift=h.argmax(1);m=h.max(1)
            v=(int(sum(m)),d,perm,m.tolist(),shift.tolist(),int(sum(np.all(z==shift[:,None],axis=0))))
            if best is None or v[0]>best[0]:best=v
    return best
j=joint(channels);null=np.array([joint(np.roll(channels,i,axis=1))[0]for i in range(1,158)])
print('joint best (matches,direction,assignment,channel counts,offsets,all-three)',j,'null>=',sum(null>=j[0]),'/',len(null),'median/95/max',np.quantile(null,[.5,.95,1]).tolist(),'plant',joint(X[:3])[0])
def decode(k):
    d=D[k]['data'];g=groups(d['pages']);b=np.concatenate(g)
    for t in d['transformers']:
        ty=t['type']
        if ty=='ShiftTransformer':b=(b+t['shift'])%29;continue
        if ty=='AtbashTransformer':b=28-b;continue
        if ty=='UnsolvedTransformer':return g
        if ty=='VigenereTransformer':stream=seq(t['key']);sgn=-1
        elif ty=='TotientPrimeTransformer':
            p=[];z=2
            while len(p)<len(b):
                if all(z%i for i in p if i*i<=z):p.append(z)
                z+=1
            stream=np.array(p)-1;sgn=1 if t['add']else -1
        else:raise ValueError(ty)
        skip=set(t.get('interrupt_indices',[]));j=0
        for i in range(len(b)):
            if i not in skip:b[i]=(b[i]+sgn*stream[j%len(stream)])%29;j+=1
    return np.split(b,np.cumsum([len(q)for q in g])[:-1])
def frag(q):
    w=np.arange(1,8);a=np.array(sorted(set(itertools.permutations(map(int,q)))))
    V=np.stack([a@w,P[a]@w,a@(w*w)],axis=1);v=profile(q)[:3];cnt=np.zeros(3,int)
    for i in range(3):
        for sign in [-1,1]:
            u=v.copy();u[i]+=sign;n=int(sum(np.all(V==u,axis=1)));cnt[min(2,n)]+=1
    return cnt
for k in D:
    g=[q for q in decode(k)if len(q)==7]
    if g:print('wrong check',k,'n',len(g),'none/unique wrong/multiple',np.sum([frag(q)for q in g],axis=0).tolist())
