"""Interrupt- AND reroll-aware decoder. Model of encryption (hypothesis H-reroll):
  key pointer j; for each plaintext rune p_i:
    if p_i is an interrupt F: output F, j unchanged
    v = p_i + s*k_j (s=+1) ; j += 1
    if v == c_{i-1} (would double) and the rule fires: v = p_i + s*k_j ; j += 1   (reroll with the next key)
Decoding: Viterbi over key offset o = j - i in [-S_int, +S_rr]. Reroll transitions are only allowed where the
ciphertext proves it is possible: (c_i - s*k_{j+1}) + s*k_j == c_{i-1}. Scored by English rune bigrams."""
import numpy as np, sys
sys.path.insert(0,'/home/claude/cicada5/explore')
from viterbi import bigram
def decode2(c,K,sign,inv,Sneg=40,Spos=40,pen=-1.0,rr_pen=-0.5):
    B=bigram(); c=np.asarray(c); n=len(c); R,KL=K.shape; cc=(28-c) if inv else c
    S=Sneg+Spos+1; off=np.arange(S)-Sneg            # key offset o
    NEG=-1e9; score=np.full((R,S),NEG); last=np.zeros((R,S),int)
    def kat(i,o):                                   # key value at pointer i+o, (R,S)
        j=np.clip(i+o,0,KL-1); return K[:,j], (i+o>=0)&(i+o<KL)
    k0,v0=kat(0,off); ch=(cc[0]+sign*k0)%29
    score[:,Sneg]=0; last[:,Sneg]=ch[:,Sneg]
    for i in range(1,n):
        k,valid=kat(i,off); ch=(cc[i]+sign*k)%29
        a=score+B[last,ch]; a[:,~valid]=NEG; best=a; bl=ch
        # reroll: from offset o-1 -> o ; plaintext = cc_i + s*k[i+o]; condition p + s*k[i+o-1] == cc_{i-1}
        if True:
            km1,vm1=kat(i,off-1)
            p_rr=ch; cond=((p_rr - sign*km1 + sign*km1*0) is not None)
            # encryption works on the (possibly inverted) cipher alphabet consistently: cc = p - s*k  -> p = cc + s*k
            cond=((p_rr - sign*km1)%29)==cc[i-1]
            b=np.full_like(score,NEG); b[:,1:]=score[:,:-1]+B[last[:,:-1],p_rr[:,1:]]+rr_pen
            b[~cond]=NEG; b[:,~valid]=NEG
            take=b>best; best=np.where(take,b,best); bl=np.where(take,p_rr,bl)
        if c[i]==0:   # interrupt: offset o+1 -> o  (key not advanced => j - i decreases by 1)
            d=np.full_like(score,NEG); d[:,:-1]=score[:,1:]+B[last[:,1:],0]+pen
            take=d>best; best=np.where(take,d,best); bl=np.where(take,0,bl)
        score,last=best,bl
    return score.max(1)/n
if __name__=="__main__":
    sys.path.insert(0,'/home/claude/cicada5'); from common import all_sections; import hashlib
    p=[s for s in all_sections() if s["name"].startswith("004")][0]["p"][:500]
    rng=np.random.default_rng(3); k=rng.integers(0,29,1200)
    c=[];j=0;prev=-1;nrr=0
    for x in p:
        if x==0: c.append(0); prev=0; continue
        v=(x-k[j])%29; j+=1               # cipher = p - k (so p = c + k, sign=+1)
        if v==prev and rng.random()<0.81: v=(x-k[j])%29; j+=1; nrr+=1
        c.append(v); prev=v
    c=np.array(c); print("synthetic: rerolls",nrr,"doubles %.4f"%(c[1:]==c[:-1]).mean())
    K=np.vstack([k[None,:1200],rng.integers(0,29,(100,1200))])
    s2=decode2(c,K,1,False); print("reroll-aware: true %.3f | random max %.3f"%(s2[0],s2[1:].max()))
    from viterbi import decode
    s1=decode(c,K,1,False); print("old decoder : true %.3f | random max %.3f"%(s1[0],s1[1:].max()))
