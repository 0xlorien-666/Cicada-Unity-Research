"""Encryption-independent attack: word breaks survive encryption, so the sequence of word LENGTHS (in runes) of each
LP2 section is the same as its plaintext's. If LP2 quotes a known text, long runs of word lengths will match.
Step 1 (fidelity): Cicada's transliteration vs ours - re-transliterate the solved LP1 English and compare word
lengths with the actual runes. Step 2: search all LP2 word-length sequences against LP1 itself, Liber AL and 10
Gutenberg books (Emerson Essays incl. Self-Reliance, Blake MHH, KJV Bible, Mabinogion, Tao Te Ching, + controls)
for the longest exact common runs; significance from shuffled-LP2 controls."""
import sys,re,glob,numpy as np,collections
sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/ledger'); sys.path.insert(0,'/home/claude/cicada5/explore')
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from common import *
from gp import _eng_to_idx
def section_words(d):
    txt="".join(p["text"] for p in d["pages"]); return [idx(w) for w in re.split("[^"+A+"]+",txt) if len(idx(w))]
# Step 1 fidelity
agree=tot=0
for d in sections():
    if not d["pages"] or any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])): continue
    from transposition_test import decrypt
    W=section_words(d); c=np.concatenate(W); p=decrypt(d,c)
    if p is None: continue
    pos=np.cumsum([0]+[len(w) for w in W])
    for i in range(len(W)):
        eng=lat(p[pos[i]:pos[i+1]]); agree+= len(_eng_to_idx(eng))==len(W[i]); tot+=1
print(f"fidelity: our transliteration reproduces Cicada's word length for {agree}/{tot} = {agree/tot:.3f} of solved words")
def text_lengths(t):
    return np.array([len(_eng_to_idx(w)) for w in re.findall(r"[A-Za-z]+",t) if _eng_to_idx(w)],dtype=np.int8)
SRC={}
for f in glob.glob("/home/claude/dl/texts/g*.txt"):
    t=open(f,errors="ignore").read(); title=re.search(r"Title: (.*)",t).group(1).strip()[:30]
    a=t.find("*** START"); b=t.find("*** END"); SRC[title]=text_lengths(t[a:b] if a>0 else t)
SRC["Liber AL"]=text_lengths(open("/home/claude/dl/crowley/liber_al.txt").read().split("The Comment")[0])
SRC["LP1 (solved, all)"]=np.array([len(w) for d in sections() if d["pages"] and not any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])) for w in section_words(d)],dtype=np.int8)
LP2={d["_name"]:np.array([len(w) for w in section_words(d)],dtype=np.int8) for d in sections() if any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[]))}
K=8
def longest(q,s):
    # exact common runs via k-gram hashing then extension
    if len(s)<K or len(q)<K: return 0,None
    def grams(a): 
        m=np.lib.stride_tricks.sliding_window_view(a.astype(np.int64),K); return (m*(13**np.arange(K))).sum(1)
    gs=collections.defaultdict(list)
    for i,h in enumerate(grams(s)): gs[h].append(i)
    best=(0,None)
    for i,h in enumerate(grams(q)):
        for j in gs.get(h,[])[:2000]:
            L=K
            while i+L<len(q) and j+L<len(s) and q[i+L]==s[j+L]: L+=1
            if L>best[0]: best=(L,(i,j))
    return best
print(f"\n{'source':32s} words   longest exact word-length run with any LP2 section (words)")
rng=np.random.default_rng(0); allq=np.concatenate(list(LP2.values()))
for name,s in SRC.items():
    b=max((longest(q,s)+(sec,) for sec,q in LP2.items()),key=lambda t:t[0])
    nb=max(longest(rng.permutation(allq),s)[0] for _ in range(3))
    print(f"{name:32s} {len(s):7d}  {b[0]:3d} ({b[2] if b[0] else '-'})   | shuffled-LP2 control: {nb}")

# positive control: plant 30 consecutive words of Self-Reliance (Essays) into a copy of Spiral Branches
s=SRC["Essays — First Series"]; q=LP2["014_spiral_branches"].copy(); q[200:230]=s[40000:40030]
print("CONTROL planted 30-word quote -> longest run found:",longest(q,s)[0])
