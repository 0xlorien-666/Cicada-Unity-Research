"""Track A2: hide the key length. Welcome (Vigenere) with only 5 plaintext LINE sums as the oracle
(known interrupt positions, as in the handoff control). For every period 1..10, meet-in-the-middle over 29^period
keys: how many keys of that period satisfy all 5 line sums? Truth: period 8 -> 1 key. Also run periods 16 (=2x8)?
too big; periods that are multiples of 8 trivially contain the true key, so only 1..10 are tested."""
from lp import *; import numpy as np, itertools, time
d=[s for s in sections() if s["_name"]=="001_welcome"][0]
lines=[idx(l) for p in d["pages"] for l in p["text"].splitlines() if len(idx(l))]
c=np.concatenate(lines); bounds=np.cumsum([0]+[len(l) for l in lines])
t=d["transformers"][0]; intr=set(t["interrupt_indices"]); key=idx(t["key"])
keep=np.array([i for i in range(len(c)) if i not in intr]); pos=np.full(len(c),-1); pos[keep]=np.arange(len(keep))
p=c.copy(); p[keep]=(c[keep]-key[pos[keep]%8])%29
NL=5; spans=[np.arange(bounds[j],bounds[j+1]) for j in range(NL)]
T=[int(GP[p[s]].sum()) for s in spans]
for per in range(1,11):
    t0=time.time()
    A=np.zeros((NL,per,29),np.int64); fixed=np.zeros(NL,np.int64)
    for j,s in enumerate(spans):
        for i in s:
            if pos[i]<0: fixed[j]+=GP[c[i]]
            else: A[j,pos[i]%per]+=GP[(c[i]-np.arange(29))%29]
    h=per//2; L_=list(range(h)); R_=list(range(h,per))
    def enc(ph):
        if not ph: return np.zeros(1,np.int64),np.zeros((1,0),np.int8)
        K=np.array(list(itertools.product(range(29),repeat=len(ph))),np.int8)
        v=np.zeros(len(K),np.int64); b=1
        for j in range(NL): v+=b*A[j][ph][np.arange(len(ph)),K].sum(1); b*=1<<13
        return v,K
    lv,LK=enc(L_); rv,RK=enc(R_)
    want=sum((T[j]-fixed[j])*(1<<(13*j)) for j in range(NL))
    o=np.argsort(lv); ls=lv[o]; lo=np.searchsorted(ls,want-rv,'left'); hi=np.searchsorted(ls,want-rv,'right')
    n=int((hi-lo).sum()); sols=[]
    for ri in np.where(hi>lo)[0][:5]:
        for li in o[lo[ri]:hi[ri]][:3]: sols.append(lat(np.r_[LK[li],RK[ri]]))
    print(f"period {per:2d}: keys satisfying all 5 line sums = {n}  {sols[:3]}  ({time.time()-t0:.1f}s)")
