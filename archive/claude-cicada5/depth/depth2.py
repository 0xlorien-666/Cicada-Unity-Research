"""Key-reuse test v2: JOINT decoding. If A and B share a key stream (up to drift), then at aligned positions
p_B = p_A - s*(c_A[i]-c_B[i+o]). Viterbi over states (offset o, p_A) scores BOTH implied plaintexts with an
English rune bigram model; offset may change by +-1 (re-roll in either text) at a penalty. Cipher F runes are
deleted first (plaintext F is unencrypted and does not advance the key). A true shared key lets both texts be
English at once; a wrong pairing cannot. Null: B shuffled. s = +1 (plain) or -1 (atbash on both)."""
import sys, numpy as np, itertools, time, json
for p in ['explore','']: sys.path.insert(0,'/home/claude/cicada5/'+p)
from viterbi import bigram
from common import all_sections
from depth import strip, encrypt
B=bigram().copy(); B[0,:]=B[0,:]; Bnf=B.copy()
def joint(a,b,S=30,pen=3.0,s=1,n=220):
    a=a[:n]; m=len(a); off=np.arange(-S,S+1); O=len(off); A=np.arange(29)
    def D(i):
        j=i+off; ok=(j>=0)&(j<len(b)); d=np.zeros(O,int); d[ok]=(s*(a[i]-b[j[ok]]))%29; return d,ok
    d0,ok0=D(0); V=np.where(ok0[:,None],0.0,-1e9)*np.ones((O,29)); dprev=d0
    for i in range(1,m):
        d,ok=D(i)
        # prev state (o,x): pA=x, pB=x-dprev[o]; next (o',y): pA=y, pB=y-d[o']
        best=np.full((O,29),-1e9)
        for sh,pp in ((0,0.0),(1,-pen),(-1,-pen)):
            src=np.arange(O)-sh; v=(src>=0)&(src<O); src=np.clip(src,0,O-1)
            Vp=V[src]                          # (O,29) previous scores at source offset
            xb=(A[None,:]-dprev[src][:,None])%29   # prev pB per (o',x)
            yb=(A[None,:]-d[:,None])%29            # next pB per (o',y)
            # score[o',x,y] = Vp[o',x] + B[x,y] + B[xb[o',x], yb[o',y]]
            sc=Vp[:,:,None]+B[None,:,:]+B[xb[:,:,None],yb[:,None,:]]+pp
            sc[~v]=-1e9; best=np.maximum(best,sc.max(1))
        best[~ok]=-1e9; V=best; dprev=d
    return V.max()/m
def test(a,b,rng,k=12,**kw):
    r=max(joint(a,b,s=1,**kw),joint(a,b,s=-1,**kw)); nl=[max(joint(a,x,s=1,**kw),joint(a,x,s=-1,**kw)) for x in (rng.permutation(b) for _ in range(k))]
    return r,(r-np.mean(nl))/np.std(nl)
if __name__=="__main__":
    rng=np.random.default_rng(2); S={s['name']:s for s in all_sections()}; t0=time.time()
    pa=np.asarray(S['003_a_koan']['p']); pb=np.asarray(S['004_the_loss_of_divinity']['p']); k=rng.integers(0,29,4000)
    ca=strip(encrypt(pa[:260],k,rng)); cb=strip(encrypt(pb[:260],k,rng))
    print('CONTROL same key   : score %.3f z=%.1f'%test(ca,cb,rng),f'{time.time()-t0:.0f}s',flush=True)
    cb2=strip(encrypt(pb[:260],rng.integers(0,29,4000),rng))
    print('CONTROL diff keys  : score %.3f z=%.1f'%test(ca,cb2,rng),flush=True)
    cb3=strip(encrypt(pb[:260],np.r_[rng.integers(0,29,7),k],rng))   # same key, B starts 7 later
    print('CONTROL same key, B offset 7: score %.3f z=%.1f'%test(ca,cb3,rng),f'{time.time()-t0:.0f}s',flush=True)
