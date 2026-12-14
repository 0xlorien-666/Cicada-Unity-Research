"""Mod-28 decoder (thread from ART: low-F art groups). Hypothesis H28: F is outside the cipher alphabet.
Plaintext F -> cipher F (fixed); the other 28 runes are enciphered among themselves: c' = p' - s*k (mod 28),
with ' meaning index-1 (U=0 ... EA=27). At a cipher F the key may or may not advance (Viterbi chooses).
Re-roll rule kept: if the output would equal the previous cipher rune, re-encrypt with the next key value."""
import numpy as np, sys
sys.path.insert(0,'/home/claude/cicada5/explore')
from viterbi import bigram
def decode28(c,K,sign,Sneg=40,Spos=40,rr_pen=-0.5,fadv_pen=-0.3):
    B=bigram(); c=np.asarray(c); n=len(c); R,KL=K.shape
    S=Sneg+Spos+1; off=np.arange(S)-Sneg; NEG=-1e9
    score=np.full((R,S),NEG); last=np.zeros((R,S),int)
    def kat(i,o):
        j=np.clip(i+o,0,KL-1); return K[:,j],(i+o>=0)&(i+o<KL)
    def dec(ci,k):   # cipher rune ci (non-F) -> plaintext rune (non-F)
        return ((ci-1)+sign*k)%28+1
    k0,_=kat(0,off)
    if c[0]==0: score[:,Sneg]=0; last[:,Sneg]=0
    else: score[:,Sneg]=0; last[:,Sneg]=dec(c[0],k0)[:,Sneg]
    for i in range(1,n):
        if c[i]==0:
            # plaintext F; key either not advanced (offset o -> o-1 relative to position) or advanced (o stays)
            a=score+B[last,0]+fadv_pen
            b=np.full_like(score,NEG); b[:,:-1]=score[:,1:]+B[last[:,1:],0]
            best=np.maximum(a,b); bl=np.zeros_like(last)
        else:
            k,valid=kat(i,off); ch=dec(c[i],k); a=score+B[last,ch]; a[:,~valid]=NEG; best=a; bl=ch
            if c[i-1]!=0:
                km1,_=kat(i,off-1); cond=(((ch-1)-sign*km1)%28+1)==c[i-1]
                b=np.full_like(score,NEG); b[:,1:]=score[:,:-1]+B[last[:,:-1],ch[:,1:]]+rr_pen
                b[~cond]=NEG; b[:,~valid]=NEG
                take=b>best; best=np.where(take,b,best); bl=np.where(take,ch,bl)
        score,last=best,bl
    return score.max(1)/n
if __name__=="__main__":
    sys.path.insert(0,'/home/claude/cicada5'); from common import all_sections
    p=[s for s in all_sections() if s["name"].startswith("004")][0]["p"][:500]
    rng=np.random.default_rng(8); k=rng.integers(0,28,1000); c=[];j=0;prev=-1
    for x in p:
        if x==0: c.append(0); prev=0; continue
        v=((x-1)-k[j])%28+1; j+=1
        if v==prev and rng.random()<0.81: v=((x-1)-k[j])%28+1; j+=1
        c.append(v); prev=v
    c=np.array(c); K=np.vstack([k[None,:1000],rng.integers(0,28,(200,1000))])
    s=decode28(c,K,1); print("CONTROL mod-28: true %.3f | random max %.3f | cipher F-rate %.3f"%(s[0],s[1:].max(),(c==0).mean()))
