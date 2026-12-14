"""Independent check of the glyph map: if every box really holds the rune the transcription says, glyph IMAGES with
the same label look alike. Crop each box, resize to 32x20 binary, build per-rune mean templates from even-indexed
boxes and classify odd-indexed boxes by nearest template (and vice versa). Accuracy ~100% = map is right."""
import csv, glob, numpy as np
from PIL import Image
ROOT="/home/claude/up/tools/cicada_tools-main/liber_primus/"
rows=list(csv.DictReader(open("glyph_map.csv"))); cache={}
X=[];y=[];big=[]
for r in rows:
    n=int(r["page"])
    if n not in cache: cache[n]=Image.open(glob.glob(ROOT+f"*/{n}.jpg")[0]).convert('L')
    b=tuple(int(r[k]) for k in ("x0","y0","x1","y1")); big.append(b[3]-b[1]>170)
    g=np.asarray(cache[n].crop(b).resize((20,32)))<128; X.append(g.ravel().astype(np.float32)); y.append(int(r["rune"]))
X=np.array(X);y=np.array(y);big=np.array(big); ok=~big
acc=[]
for tr,te in ((0,1),(1,0)):
    idx=np.arange(len(y)); trm=ok&(idx%2==tr); tem=ok&(idx%2==te)
    T=np.array([X[trm&(y==k)].mean(0) if (trm&(y==k)).any() else np.full(X.shape[1],9e9) for k in range(29)])
    d=((X[tem][:,None,:]-T[None])**2).sum(-1); pred=d.argmin(1); acc.append((pred==y[tem]).mean())
    bad=np.where(pred!=y[tem])[0]
print(f"boxes {len(y)} (drop caps {big.sum()}); nearest-template accuracy: {acc[0]:.4f} / {acc[1]:.4f}; misclassified in 2nd split: {len(bad)}")

# per-line error rates with templates from ALL boxes (leave-in; fine for spotting misaligned lines)
T=np.array([X[ok&(y==k)].mean(0) for k in range(29)]); pred=((X[:,None,:]-T[None])**2).sum(-1).argmin(1)
from collections import defaultdict
L=defaultdict(list)
for r,p,yy,bg in zip(rows,pred,y,big):
    if not bg: L[(int(r["page"]),int(r["line"]))].append(p==yy)
rates=sorted(((1-np.mean(v),k,len(v)) for k,v in L.items()),reverse=True)
print("lines with error > 30%:",[(k,round(e,2),n) for e,k,n in rates if e>0.3])
good={k for e,k,n in rates if e<=0.3}
print("overall accuracy %.4f; accuracy on lines <=30%% error %.4f"%((pred==y)[ok].mean(), np.mean([p==yy for r,p,yy,bg in zip(rows,pred,y,big) if not bg and (int(r['page']),int(r['line'])) in good])))
conf=defaultdict(int)
for p,yy,bg in zip(pred,y,big):
    if not bg and p!=yy: conf[(yy,p)]+=1
import sys; sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import LAT
print("top confusions (true->pred):",[(LAT[a]+'->'+LAT[b],c) for (a,b),c in sorted(conf.items(),key=lambda t:-t[1])[:8]])
import json; json.dump(sorted([list(k) for k in good]),open("good_lines.json","w"))
