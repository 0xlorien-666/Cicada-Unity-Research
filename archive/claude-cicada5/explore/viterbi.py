"""Interrupt-aware decoder (new tool). For a key stream k and ciphertext c, an 'interrupt' is a cipher F (rune 0)
left as plaintext F with the key NOT advanced (the LP1/p56 rule). Which F's are interrupts is unknown, so a
Viterbi search over the number of skips s chooses them to maximise an English bigram score.
Vectorised over many key streams at once. Returns per-stream mean bigram log-prob of the best path."""
import numpy as np, math, collections, sys
sys.path.insert(0,'/home/claude/cicada5')
from gp import _eng_to_idx
_B=None
def bigram():
    global _B
    if _B is not None: return _B
    from wordfreq import top_n_list, word_frequency
    C=np.ones((29,29))
    for w in top_n_list("en",30000):
        if not w.isalpha(): continue
        f=word_frequency(w,"en"); r=_eng_to_idx(w)
        for a,b in zip(r,r[1:]): C[a,b]+=f*1e6
        if r: C[r[-1],r[0]]+=f*2e5   # word boundary (runes run together across '-')
    _B=np.log(C/C.sum(1,keepdims=True)); return _B
def decode(c,K,sign,inv,S=40,pen=-1.0,return_path=False):
    """c: ciphertext (n,), K: (R, >=n) key streams, plaintext = (cc + sign*k) mod 29 where cc = 28-c if inv else c."""
    B=bigram(); c=np.asarray(c); n=len(c); R=len(K); cc=(28-c) if inv else c
    NEG=-1e9; score=np.full((R,S+1),NEG); last=np.zeros((R,S+1),int)
    # position 0
    score[:,0]=0; last[:,0]=(cc[0]+sign*K[:,0])%29
    if c[0]==0: score[:,1]=pen; last[:,1]=0
    bp=[] if return_path else None
    for i in range(1,n):
        s_idx=np.arange(S+1); kidx=i-s_idx; valid=kidx>=0
        ch=(cc[i]+sign*K[:,np.clip(kidx,0,None)])%29                     # (R,S+1)
        a=score+B[last,ch]; a[:,~valid]=NEG
        if c[i]==0:
            b=np.full_like(score,NEG); b[:,1:]=score[:,:-1]+B[last[:,:-1],0]+pen
            take=b>a; new=np.where(take,b,a); newlast=np.where(take,0,ch)
        else: new=a; newlast=ch
        score,last=new,newlast
    return score.max(1)/n
if __name__=="__main__":
    # positive control: Loss of Divinity plaintext encrypted with phi(prime) stream, interrupts at every plaintext F
    sys.path.insert(0,'.'); from common import all_sections; import sympy
    S_=all_sections(); p=[s for s in S_ if s["name"].startswith("004")][0]["p"][:500]
    pr=[q-1 for q in sympy.primerange(2,100000)][:600]; k=np.array(pr)%29
    c=p.copy(); j=0
    for i,x in enumerate(p):
        if x==0: continue
        c[i]=(x+k[j])%29; j+=1
    rnd=np.random.default_rng(1).integers(0,29,(200,600))
    Kall=np.vstack([k[None,:],rnd])
    sc=decode(c,Kall,-1,False)
    print("true stream score %.3f | 200 random streams: max %.3f median %.3f"%(sc[0],sc[1:].max(),np.median(sc[1:])))
    print("plain English bigram baseline %.3f"%decode(p,np.zeros((1,600),int),1,False)[0])
