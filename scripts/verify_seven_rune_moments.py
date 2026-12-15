"""Exhaustive collision check for the fixed R24 seven-symbol lookup.
Requires numpy. Counts distinct signed difference patterns, not word pairs.
"""
import numpy as np
C=[18,9,22,6,7,6,11,24,9,5,2,28,2,27,19,26,19,6,11,9,17,26,9,11,18,5,21,11,6]
P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]
D={(a-b,P[a]-P[b]):(a,b) for a in range(29) for b in range(29) if C[a]==C[b]}
D[(0,0)]=(0,0)
keys=list(D); n=len(keys); A=np.array(keys,dtype=np.int64); zero=keys.index((0,0))
def sums(ids,js):
    a=A[ids]; d=a[...,0]; e=a[...,1]; j=np.array(js,dtype=np.int64)
    return np.column_stack([d.sum(1),e.sum(1)]+[(d*j**m).sum(1)%29 for m in range(1,7)])
def pack(s,sign=1):
    s=s*sign
    return (((s[:,0]+200)*1601+s[:,1]+800)*29+s[:,2]%29)*29+s[:,3]%29
l=np.indices((n,n,n),dtype=np.int16).reshape(3,-1).T
ls=sums(l,[1,2,3]); lk=pack(ls); order=np.argsort(lk); lk=lk[order]
r0=l.copy(); counts=np.zeros(7,dtype=np.int64); examples={}; tested=0
for last in range(n):
    r=np.column_stack([r0,np.full(len(r0),last,dtype=np.int16)])
    rs=sums(r,[4,5,6,7]); rk=pack(rs,-1); lo=np.searchsorted(lk,rk,'left'); hi=np.searchsorted(lk,rk,'right'); tested+=len(r)
    for ri in np.flatnonzero(hi>lo):
        for li in order[lo[ri]:hi[ri]]:
            ids=np.r_[l[li],r[ri]]
            if np.all(ids==zero): continue
            assert np.all((ls[li]+rs[ri])[:2]==0) and np.all((ls[li]+rs[ri])[2:4]%29==0)
            counts[2]+=1
            for m in range(3,7):
                if (ls[li,m+1]+rs[ri,m+1])%29: break
                counts[m]+=1
            else: m=7
            maxm=m-1
            if maxm not in examples:
                w,z=map(list,zip(*(D[keys[i]] for i in ids)))
                examples[maxm]=(w,z)
print('distinct differences',n,'left',len(l),'right',tested,'full',n**7)
print('nonzero difference vectors by moments 2..6',counts[2:].tolist())
for m,(w,z) in sorted(examples.items()):
    def checks(x): return [sum(x),sum(P[i] for i in x),*[sum((j+1)**k*v for j,v in enumerate(x))%29 for k in range(1,7)]]
    print('witness max moments',m,'w',w,'z',z,'C',[C[i] for i in w],'checks',checks(w),checks(z))
