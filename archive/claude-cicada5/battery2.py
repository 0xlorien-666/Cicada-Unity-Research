"""Battery 2: (a) Vigenere with dictionary words + Hermes/5 themed keys, (b) autokey (cipher & plaintext feedback)
with offsets incl. 5 and prime-value variants, (c) running key from solved LP plaintext, (d) every-5th-rune decimation
followed by all battery-1 streams. Positive control (0.1 'divinity') is inserted to prove detection."""
import numpy as np, json, itertools
from gp import *; from fast import qs; from units import units; from streams import all_streams
from wordfreq import top_n_list
THRESH=-6.0; U=units(); hits=[]; best=[-99,None]
def log(label,keyname,mode,P):
    f,w=qs(P)
    for j in np.where(w>THRESH)[0]: hits.append((label,keyname[j],mode,float(f[j]),float(w[j])))
    i=int(w.argmax())
    if w[i]>best[0]: best[:]=[float(w[i]),(label,keyname[i],mode)]
# (a) word keys
HERMES="HERMES TRISMEGISTUS HERMESTRISMEGISTUS THOTH POIMANDRES NOUS EMERALD EMERALDTABLET TABULASMARAGDINA ASABOVESOBELOW ASABOVE SOBELOW CORPUSHERMETICUM HERMETICUM KYBALION MERCURY CADUCEUS PENTAGRAM PENTACLE QUINTESSENCE FIVE FIFTH AETHER ETHER CIRCUMFERENCE DIVINITY INSTAR CICADA EMERGENCE BUTTERFLY LIBERPRIMUS PRIMUS WISDOM KOAN PILGRIM SACRED ADEPT TOTIENT PRIMES MOBIUS PARABLE HERMIT ALCHEMY HEXAGRAM MAGNUMOPUS PHILOSOPHERSSTONE ONETHING THELEMA NUIT HADIT ABRAHADABRA HERMESAI THEFIVE FIVEFOLD".split()
words=[w.upper() for w in top_n_list("en",20000) if w.isalpha() and 3<=len(w)<=12]
keys=list(dict.fromkeys(HERMES+words))
kidx=[_k for _k in ([__import__('gp')._eng_to_idx(w) for w in keys])]
W=160
def keymat(n): return np.array([[k[i%len(k)] for i in range(n)] for k in kidx])
KM=keymat(W)
seg=segments(); ctrl=("CONTROL-0.1",seg[1])
for lab,c in [ctrl]+U:
    c=np.array(c[:W]); km=KM[:,:len(c)]
    for m,P in [("c-k",c-km),("c+k",c+km),("inv(c)-k",28-c-km),("inv(c)+k",28-c+km)]:
        log(lab,keys,m,P%29)
print("(a) words",len(keys),"best",best)
# (b) autokey: p_i = c_i - x_{i-1} - s  (x = cipher or plain; value = index or prime value)
for lab,c in [ctrl]+U:
    c=np.array(c)
    for fb in ("cipher","plain"):
        for val in ("idx","prime"):
            rows=[];names=[]
            for s in range(29):
                for prim in range(29):
                    p=np.empty_like(c); prev=prim
                    for i,x in enumerate(c):
                        p[i]=(x-(prev if val=="idx" else PRIMES[prev])-s)%29
                        prev = x if fb=="cipher" else p[i]
                    rows.append(p); names.append(f"autokey {fb}/{val} s={s} primer={prim}")
            log(lab,names,"autokey",np.array(rows))
print("(b) autokey best",best)
# (c) running key: solved-section plaintext from LP itself (all offsets)
solved=[]
inv=lambda s:[28-x for x in s]
solved+=inv(seg[0]); solved+=sub_key(seg[1],cycle([23,10,1,10,9,10,16,26]))[:150]
solved+=[(28-x+3)%29 for x in seg[3]]
RK=np.array(solved); offs=len(RK)-W
for lab,c in U:
    c=np.array(c[:W]); n=len(c)
    M=np.array([RK[o:o+n] for o in range(offs)])
    for m,P in [("c-rk",c-M),("c+rk",c+M),("inv-rk",28-c-M)]:
        log(lab,[f"LP-plain@{o}" for o in range(offs)],m,P%29)
print("(c) running-key best",best)
# (d) decimation by 5 (read every 5th rune, all 5 residues, and the cyclic n*5 mod len permutation) then streams
S=all_streams(); nm=list(S); K=np.array([S[n] for n in nm])
for lab,c in U:
    c=np.array(c); n=len(c)
    perms={"stride5 cyclic":[(5*i)%n for i in range(n)] if n%5 else None,
           "cols of 5":[r*5+col for col in range(5) for r in range(n//5)]}
    for pn,pp in perms.items():
        if pp is None: continue
        cc=c[pp]; k=K[:,:len(cc)]
        for m,P in [("c-k",cc-k),("c+k",cc+k),("inv(c)-k",28-cc-k),("inv(c)+k",28-cc+k)]:
            log(lab+"/"+pn,nm,m,P%29)
print("(d) decimation best",best)
print("HITS:",len(hits))
for h in sorted(hits,key=lambda h:-h[4])[:20]: print(h)
json.dump({"best":best,"hits":hits},open("out_battery2.json","w"))
