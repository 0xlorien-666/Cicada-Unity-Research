"""'Think differently': every decoder so far scored candidate plaintext as ENGLISH. What if LP2's plaintext is not
English? The word breaks are real and visible, so the word-length profile (in runes) is a language fingerprint
that survives encryption. Compare LP2's profile with LP1 English and with 25 Latin-script languages (wordfreq
frequency-weighted vocabularies, transliterated to runes with Cicada's rules)."""
import sys,re,unicodedata,numpy as np
sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/ledger')
from gp import _eng_to_idx
from lp import sections, idx, A
from wordfreq import top_n_list, word_frequency
def prof(lengths,weights=None):
    h=np.bincount(np.clip(lengths,1,12),weights=weights,minlength=13)[1:]; return h/h.sum()
lp2=[];lp1=[]
for d in sections():
    if not d["pages"]: continue
    txt="".join(p["text"] for p in d["pages"]); L=[len(idx(w)) for w in re.split("[^"+A+"]+",txt) if len(idx(w))]
    (lp2 if any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])) else lp1).extend(L)
P2=prof(np.array(lp2)); P1=prof(np.array(lp1))
def strip(w): return "".join(c for c in unicodedata.normalize("NFKD",w) if c.isascii() and c.isalpha())
def KL(p,q): q=np.maximum(q,1e-6); p=np.maximum(p,1e-12); return float((p*np.log(p/q)).sum())
res=[("LP1 English (solved text)",KL(P2,P1))]
for lang in "ca cs da de en es fi fr hu id is it lt lv ms nb nl pl pt ro sk sl sv tr vi".split():
    ws=[w for w in top_n_list(lang,20000) if w.isalpha()]
    L=[];W=[]
    for w in ws:
        s=strip(w)
        if s: L.append(len(_eng_to_idx(s))); W.append(word_frequency(w,lang))
    res.append((lang,KL(P2,prof(np.array(L),np.array(W)))))
res.sort(key=lambda t:t[1])
print("LP2 word-length profile (1..12+ runes):",np.round(P2,3))
print("closest languages by KL divergence (lower = closer):")
for k,v in res[:10]: print(f"   {k:28s} {v:.4f}")
print("   ...  furthest:",[(k,round(v,3)) for k,v in res[-3:]])
# how much does the LP1 English profile itself vary? KL between halves of LP2 (sampling noise reference)
h=len(lp2)//2; print("reference: KL(LP2 first half, LP2 second half) = %.4f"%KL(prof(np.array(lp2[:h])),prof(np.array(lp2[h:]))))
