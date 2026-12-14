"""Hypothesis H-F: in some art groups every cipher F is a plaintext F left unencrypted (F is a fixed point).
English puts F in very specific word slots ('OF', 'IF', 'OFF', 'SELF', 'FOR'...). If the F's are real plaintext F's,
their positions inside words (word length, position) should match English; if they're random cipher output,
they should match the position distribution of ALL runes. Words are delimited by '-' etc. in the transcription.
Reference: LP1 plaintext (English) F positions."""
import sys,re; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
from scipy.stats import fisher_exact
def words_of(d):
    txt="".join(p["text"] for p in d["pages"]); return [idx(w) for w in re.split("[^"+A+"]+",txt) if len(idx(w))]
def slot_stats(ws):
    of=0; F=0; fin2=0; tot=0
    for w in ws:
        for i,x in enumerate(w):
            tot+=1; is2=(len(w)==2 and i==1); fin2+=is2
            if x==0: F+=1; of+=is2
    return F,of,tot,fin2
eng_ws=[]
for d in sections():
    if not d["pages"]: continue
    from transposition_test import decrypt
    ws=words_of(d); c=np.concatenate(ws); p=decrypt(d,c)
    if p is None or any(t["type"] in ("VigenereTransformer","TotientPrimeTransformer") for t in d.get("transformers",[])) and False: pass
    if p is not None:
        pos=np.cumsum([0]+[len(w) for w in ws]); eng_ws+=[p[pos[i]:pos[i+1]] for i in range(len(ws))]
F,of,tot,fin2=slot_stats(eng_ws)
print(f"LP1 English: F's {F}, of which in the final slot of a 2-rune word ('OF','IF'): {of} = {of/F:.2f}; base share of that slot among all runes {fin2/tot:.3f}")
print(f"{'group':22s} F  F-in-2final  share | base slot share | Fisher p (F enriched in that slot vs other runes)")
for d in sections():
    if not any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])): continue
    F,of,tot,fin2=slot_stats(words_of(d))
    p=fisher_exact([[of,F-of],[fin2-of,(tot-fin2)-(F-of)]],alternative="greater").pvalue
    print(f"{d['_name'][:22]:22s} {F:3d} {of:3d}        {of/max(F,1):.2f}  | {fin2/tot:.3f}           | {p:.3f}")
