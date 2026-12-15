"""Key recovery from small-word cribs, independent of English n-gram scoring of long text.
Word breaks are real, so 1-rune and 2-rune cipher words hide 1-2 letter English words (A, I / THE, OF, TO, IN...).
For a candidate key stream S and any offset o (key for rune i = S[i+o]), each small word gets a log-likelihood
score log P(plaintext word) - log P(random). Scores are summed over windows of W consecutive small words (local
alignment survives interrupts/re-rolls between windows). Search: many stream families x all offsets 0..OMAX x 4
conventions. Positive control: LP1 English encrypted with a family member + interrupts + 81% re-roll.
Null: the same search on shuffled LP2 ciphertext (word lengths kept)."""
import sys,re,io,contextlib,numpy as np,sympy,mpmath,collections
sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/ledger')
with contextlib.redirect_stdout(io.StringIO()): from common import *
from transposition_test import decrypt
W=10; OMAX=20000
# English small-word model from LP1 plaintext + wordfreq (in runes)
from gp import _eng_to_idx
from wordfreq import top_n_list, word_frequency
P1=collections.Counter(); P2=collections.Counter()
for w in top_n_list("en",3000):
    r=tuple(_eng_to_idx(w)); f=word_frequency(w,"en")
    if len(r)==1: P1[r]+=f
    if len(r)==2: P2[r]+=f
def table(C,n):
    t=np.full((29,)*n,1e-4); tot=sum(C.values())
    for k,v in C.items(): t[k]+=v/tot
    t/=t.sum(); return np.log(t*29**n)
T1=table(P1,1); T2=table(P2,2)
print("1-rune words model:",sorted(((round(v/sum(P1.values()),2),LAT[k[0]]) for k,v in P1.items()),reverse=True)[:4]," | top 2-rune:",[LAT[k[0]]+LAT[k[1]] for k,_ in P2.most_common(8)])
def small_words(sections_runes):
    """returns arrays: start positions, lengths, for words of length 1-2, over a concatenated rune stream"""
    pos=[];ln=[];off=0;allc=[]
    for words in sections_runes:
        for w in words:
            if len(w) in (1,2): pos.append(off); ln.append(len(w))
            allc+=list(w); off+=len(w)
    return np.array(pos),np.array(ln),np.array(allc)
def sec_words(d,useplain=False):
    txt="".join(p["text"] for p in d["pages"]); return [idx(w) for w in re.split("[^"+A+"]+",txt) if len(idx(w))]
def scan(c,pos,ln,S,conv):
    o=np.arange(OMAX); best=(-1e9,None)
    sc=np.zeros((len(pos),OMAX),np.float32)
    cc=(28-c) if conv[1] else c; sg=conv[0]
    for i,(p,l) in enumerate(zip(pos,ln)):
        a=(cc[p]+sg*S[p+o])%29
        if l==1: sc[i]=T1[a]
        else: b=(cc[p+1]+sg*S[p+1+o])%29; sc[i]=T2[a,b]
    cs=np.cumsum(np.vstack([np.zeros((1,OMAX),np.float32),sc]),0); win=cs[W:]-cs[:-W]
    j=np.unravel_index(win.argmax(),win.shape); return float(win[j]),(int(j[0]),int(j[1]))
# families (long streams)
N=12956+OMAX+50; pr=np.array(list(sympy.primerange(2,700000)))[:N]
n=np.arange(1,N+1)
fam={"phi(prime)":(pr-1)%29,"prime":pr%29,"n":n%29,"n^2":n*n%29,"triangular":(n*(n+1)//2)%29,"fib":None,"phi(n)":None}
f=np.zeros(N,np.int64); a,b=0,1
for i in range(N): f[i]=a; a,b=b,(a+b)%29
fam["fib"]=f
ph=np.arange(N+1); 
for p in sympy.primerange(2,N+1): ph[p::p]-=ph[p::p]//p
fam["phi(n)"]=ph[1:N+1]%29
for nm,x in (("pi",mpmath.pi),("e",mpmath.e),("sqrt5",mpmath.sqrt(5))):
    mpmath.mp.dps=int(N*1.5)+50
    for base in (10,29):
        v=x-mpmath.floor(x); d=[]
        s=mpmath.nstr(v*mpmath.mpf(10)**0,int(N*1.5)) if False else None
        if base==10:
            digits=mpmath.nstr(x,N+5,strip_zeros=False).replace('.','')[1:N+1]; fam[f"{nm} base10"]=np.array([int(ch) for ch in digits])
        else:
            for _ in range(min(N,8000)): v*=29; q=int(mpmath.floor(v)); d.append(q); v-=q
            fam[f"{nm} base29"]=np.resize(np.array(d),N)
CONV=[(1,False),(-1,False),(1,True),(-1,True)]
# ---- positive control ----
L1=[sec_words(d) for d in sections() if d["pages"] and decrypt(d,np.concatenate([idx(p["text"]) for p in d["pages"]])) is not None]
plain=[]
for d in sections():
    if not d["pages"]: continue
    c=np.concatenate([idx(p["text"]) for p in d["pages"]]); p=decrypt(d,c)
    if p is None: continue
    W_=sec_words(d); k=0; ww=[]
    for w in W_: ww.append(p[k:k+len(w)]); k+=len(w)
    plain.append(ww)
pos,ln,P=small_words(plain)
rng=np.random.default_rng(5); key=fam["phi(prime)"][777:]; c=[];j=0;prev=-1
for x in P:
    if x==0 and rng.random()<0.5: c.append(0); prev=0; continue
    v=(x-key[j])%29; j+=1
    if v==prev and rng.random()<0.81: v=(x-key[j])%29; j+=1
    c.append(v); prev=v
c=np.array(c)
print("CONTROL (LP1 English, phi(prime) from #777, interrupts + re-roll): true family best window",scan(c,pos,ln,fam["phi(prime)"],(1,False)),"| wrong family (n^2):",scan(c,pos,ln,fam["n^2"],(1,False)),flush=True)
# ---- real LP2 ----
LP2=[sec_words(d) for d in sections() if any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[]))]
pos,ln,U=small_words(LP2); print("LP2 small words:",len(pos),"(1-rune:",int((ln==1).sum()),")",flush=True)
res=[]
for nm,S in fam.items():
    for cv in CONV: res.append((scan(U,pos,ln,S,cv),nm,cv))
res.sort(key=lambda t:-t[0][0]); print("LP2 top:",res[:5],flush=True)
Us=U.copy(); nf=np.where(U!=0)[0]; Us[nf]=U[rng.permutation(nf)]
null=sorted([(scan(Us,pos,ln,S,cv)[0],nm) for nm,S in fam.items() for cv in CONV],reverse=True)[:3]
print("NULL (shuffled LP2) top:",null)
