"""Follow-up: line-start runes (column 0) are non-uniform (p=0.001). Which runes? Does it survive excluding page
first lines and lines that start a new sentence/paragraph? Is it explained by word structure (a line usually starts
a WORD, and word-initial cipher runes would be uniform under a word-independent key - see wordslots.py)?
Also: rune widths of C, E, A look two-valued - check for glyph variants."""
import csv, json, numpy as np, collections, sys
from scipy.stats import chisquare
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import LAT, lp2_pages, A
good={tuple(x) for x in json.load(open("good_lines.json"))}
R=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(open("glyph_map.csv")) if (int(r["page"]),int(r["line"])) in good]
R=[r for r in R if r["y1"]-r["y0"]<=170 and r["page"]<=55]
P=lp2_pages()
# does a transcription line start mid-word? (previous line ends without separator)
def starts_midword(page,line):
    L=[l for l in P[page]["text"].split("\n") if any(c in A for c in l)]
    if line==0: return False
    prev=L[line-1].rstrip(); return prev[-1] in A
s0=[r for r in R if r["pos"]==0]
h=np.bincount([r["rune"] for r in s0],minlength=29); e=len(s0)/29
print("column-0 counts vs expected %.1f:"%e,[(LAT[i],int(h[i])) for i in np.argsort(-h)[:6]],"... lowest",[(LAT[i],int(h[i])) for i in np.argsort(h)[:4]])
for nm,sel in (("all",s0),("excluding page line 0",[r for r in s0 if r["line"]>0]),("lines starting mid-word",[r for r in s0 if starts_midword(r["page"],r["line"])]),("lines starting a new word",[r for r in s0 if r["line"]>0 and not starts_midword(r["page"],r["line"])])):
    print(f"  {nm:28s} n={len(sel):4d} chi2 p={chisquare(np.bincount([r['rune'] for r in sel],minlength=29)).pvalue:.4f}")
for k in (5,18,24):
    w=np.array([r["x1"]-r["x0"] for r in R if r["rune"]==k]); print(f"width of {LAT[k]}:",dict(collections.Counter(w).most_common(5)))

# Layout explanation? If lines are filled to a fixed width and broken anywhere, the rune that does NOT fit (and so
# starts the next line) tends to be a WIDE rune. Correlate column-0 excess with each rune's glyph width.
from scipy.stats import spearmanr
W=np.array([np.median([r["x1"]-r["x0"] for r in R if r["rune"]==k]) for k in range(29)])
base=np.bincount([r["rune"] for r in R],minlength=29)/len(R)
ratio=h/(base*len(s0))
rho,p=spearmanr(W,ratio); print("Spearman(glyph width, column-0 over-representation) = %.2f, p=%.4f"%(rho,p))
print("widest runes:",[(LAT[i],int(W[i])) for i in np.argsort(-W)[:6]]," narrowest:",[(LAT[i],int(W[i])) for i in np.argsort(W)[:5]])
# Does the last rune of a line fit snugly? right-edge alignment of lines
ends=collections.defaultdict(int)
for r in R: ends[(r["page"],r["line"])]=max(ends[(r["page"],r["line"])],r["x1"])
e=np.array(list(ends.values())); print("line right edges (px): median %d, IQR %d..%d"%(np.median(e),np.percentile(e,25),np.percentile(e,75)))
