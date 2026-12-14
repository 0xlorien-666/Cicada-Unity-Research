"""Independent recount of ChatGPT's 'word parity' claim (handoff 12 Dec): in LP2 unsolved words of >=6 runes,
lag-5 equalities (w[i]==w[i+5]) are enriched when the word's rune-index sum is EVEN (75/1056) and depleted when ODD
(27/1017). Our loader (ledger/lp.py), our own word split. Null: within-word shuffles preserving composition
(so parity is fixed) and the doublet count; also the same statistic at lags 1..10 and for prime-value sums."""
import sys, re, numpy as np
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import lp2_pages, GP
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P=lp2_pages(); W=[]
for k in sorted(P):
    for w in re.split(r'[^'+A+']+',P[k]['text'].replace('\n','').replace('\r','')):
        if len(w)>=6: W.append(np.array([A.index(ch) for ch in w]))
rng=np.random.default_rng(5)
def shuf(w,n=400):
    adj=(w[1:]==w[:-1]).sum(); out=[]
    while len(out)<n:
        x=w[np.argsort(rng.random((800,len(w))),axis=1)]; out.extend(x[(x[:,1:]==x[:,:-1]).sum(1)==adj])
    return np.array(out[:n])
S=[shuf(w) for w in W]
print(len(W),'words >=6 runes')
for lag in range(1,11):
    row=[]
    for lab,key in [('idx',lambda w:w.sum()%2),('GP',lambda w:GP[w].sum()%2)]:
        res={}
        for par in (0,1):
            ii=[i for i,w in enumerate(W) if key(w)==par]
            obs=sum((W[i][lag:]==W[i][:-lag]).sum() for i in ii); slots=sum(len(W[i])-lag for i in ii)
            nul=np.sum([(S[i][:,lag:]==S[i][:,:-lag]).sum(1) for i in ii],axis=0)
            res[par]=(obs,slots,nul.mean(),(nul>=obs).mean(),(nul<=obs).mean())
        row.append(f"{lab}: even {res[0][0]}/{res[0][1]} (null {res[0][2]:.1f}, P>= {res[0][3]:.3f}) odd {res[1][0]}/{res[1][1]} (null {res[1][2]:.1f}, P<= {res[1][4]:.3f})")
    print(f'lag {lag:2d} | '+' | '.join(row))
