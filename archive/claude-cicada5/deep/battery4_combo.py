"""Two-layer keys (LP1 used word keys and the totient stream separately; LP2 might stack them):
key_j = word[j mod len] + T_j, with T = phi(prime_j) or prime_j (from index 0), and also word - T.
Words: Cicada-themed list + 2,500 common English words (length 4-13). Decoder: reroll+interrupt aware.
Units: 9 unsolved sections (first 400 runes). Controls: p56 and Welcome are single-layer special cases
(word = all-zero / T = 0) and are re-scored."""
import sys,io,contextlib,time; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
import sympy
from gp import _eng_to_idx
from wordfreq import top_n_list
from viterbi2 import decode2
L=500
THEME="DIVINITY CIRCUMFERENCE INSTAR EMERGENCE PARABLE PILGRIM PRIMUS LIBERPRIMUS CICADA KOAN WISDOM SACRED TOTIENT PRIMES MOBIUS HERMES POIMANDRES NOUS THOTH TRISMEGISTUS EMERALD BUTTERFLY ADEPT ENLIGHTENMENT SHADOWS CONSUMPTION PRESERVATION ADHERENCE DEEPWEB SELFRELIANCE AGRIPPA MABINOGION THELEMA ABRAHADABRA TUNNELING SURFACE WITHIN SHED BEING TRUTH".split()
words=list(dict.fromkeys(THEME+[w.upper() for w in top_n_list("en",6000) if w.isalpha() and 4<=len(w)<=13][:2500]))
pr=np.array(list(sympy.primerange(2,100000)))[:L]; T={"phi":(pr-1)%29,"prime":pr%29}
rows=[];names=[]
for w in words:
    k=np.resize(np.array(_eng_to_idx(w)),L)
    for tn,t in T.items():
        for sg in (1,-1):
            rows.append((k+sg*t)%29); names.append(f"{w}{'+' if sg>0 else '-'}{tn}")
K=np.array(rows); print("combined keys:",len(K))
SECS=all_sections(); t0=time.time()
def best(c):
    c=c[:400]; out=[]
    for sign in (1,-1):
        for inv in (False,True):
            sc=decode2(c,K,sign,inv); i=int(sc.argmax()); out.append((float(sc[i]),names[i],sign,inv))
    return max(out)
for s in SECS:
    if s["solved"]: continue
    b=best(s["c"]); print(f"{s['name'][:22]:22s} best {b[0]:.3f} {b[1:]}  [{time.time()-t0:.0f}s]",flush=True)
