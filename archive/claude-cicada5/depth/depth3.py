"""Key-reuse test v3: FORWARD algorithm (likelihood ratio), not Viterbi. Bigram models are too weak to DECODE
two texts in depth (2 x H_bigram > log 29), but they still give a likelihood ratio:
  LLR = log P(d_1..d_m | shared key, unknown drift) - m*log(1/29)
summed over all hidden plaintext pairs and offset paths. HMM state = (offset o, p_A). Shift prob eps per step."""
import sys, numpy as np, time
for p in ['explore','']: sys.path.insert(0,'/home/claude/cicada5/'+p)
from viterbi import bigram
from common import all_sections
from depth import strip, encrypt
from scipy.special import logsumexp
LB=bigram(); A=np.arange(29)
# stationary start distribution
P=np.exp(LB); w,v=np.linalg.eig(P.T); st=np.real(v[:,np.argmax(np.real(w))]); st=st/st.sum(); LS=np.log(st)
def llr(a,b,S=30,eps=0.03,s=1,n=260):
    a=a[:n]; m=len(a); off=np.arange(-S,S+1); O=len(off)
    def D(i):
        j=i+off; ok=(j>=0)&(j<len(b)); d=np.zeros(O,int); d[ok]=(s*(a[i]-b[j[ok]]))%29; return d,ok
    d,ok=D(0); V=LS[None,:]+LS[(A[None,:]-d[:,None])%29]+np.log(29); V[~ok]=-np.inf
    V=V-np.log(O)                                     # uniform prior on start offset
    tot=0.0; dprev=d
    for i in range(1,m):
        d,ok=D(i); terms=[]
        for sh,lp in ((0,np.log(1-2*eps)),(1,np.log(eps)),(-1,np.log(eps))):
            src=np.arange(O)-sh; v=(src>=0)&(src<O); src=np.clip(src,0,O-1)
            Vp=V[src]; xb=(A[None,:]-dprev[src][:,None])%29; yb=(A[None,:]-d[:,None])%29
            sc=Vp[:,:,None]+LB[None,:,:]+LB[xb[:,:,None],yb[:,None,:]]+lp+np.log(29)
            sc[~v]=-np.inf; terms.append(logsumexp(sc,axis=1))
        V=logsumexp(np.stack(terms),axis=0); V[~ok]=-np.inf
        # renormalise for out-of-range mass: treat leaving the overlap as neutral
        c=logsumexp(V); tot+=c; V=V-c; dprev=d
    return tot
def both(a,b,**kw): return max(llr(a,b,s=1,**kw),llr(a,b,s=-1,**kw))
if __name__=="__main__":
    rng=np.random.default_rng(2); S={s['name']:s for s in all_sections()}; t0=time.time()
    pa=np.asarray(S['003_a_koan']['p']); pb=np.asarray(S['004_the_loss_of_divinity']['p']); k=rng.integers(0,29,4000)
    for L in (150,260):
        ca=strip(encrypt(pa[:L],k,rng)); cb=strip(encrypt(pb[:L],k,rng))
        cb2=strip(encrypt(pb[:L],rng.integers(0,29,4000),rng)); cb3=strip(encrypt(pb[:L],np.r_[rng.integers(0,29,7),k],rng))
        nl=[both(ca,rng.permutation(cb)) for _ in range(10)]
        print(f'L={L}: same key {both(ca,cb):.1f} | B offset 7 {both(ca,cb3):.1f} | different key {both(ca,cb2):.1f} | shuffled mean {np.mean(nl):.1f} sd {np.std(nl):.1f} max {max(nl):.1f}  [{time.time()-t0:.0f}s]',flush=True)
