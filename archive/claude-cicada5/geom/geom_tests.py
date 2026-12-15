"""Geometry tests on the verified glyph map (lines whose glyph shapes match their transcribed runes, 99.95%).
(1) Typographic steganography: are gaps between glyphs or glyph baselines/heights two-valued (hidden bits)?
(2) Glyph variants: is any rune drawn in two distinguishable styles (e.g. interrupt F vs normal F)?
(3) Key tied to line position: is the cipher rune distribution non-uniform by column-in-line or by line number?"""
import csv, json, glob, numpy as np, collections, sys
from PIL import Image
from scipy.stats import chisquare
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import LAT, lp2_pages
good={tuple(x) for x in json.load(open("good_lines.json"))}
R=[r for r in csv.DictReader(open("glyph_map.csv")) if (int(r["page"]),int(r["line"])) in good]
for r in R:
    for k in ("page","line","pos","rune","x0","y0","x1","y1"): r[k]=int(r[k])
R=[r for r in R if r["y1"]-r["y0"]<=170]   # drop the few drop caps
print("verified boxes:",len(R))
# (1) gaps and baselines
lines=collections.defaultdict(list)
for r in R: lines[(r["page"],r["line"])].append(r)
gaps=[];base=[];hts=[]
for k,v in lines.items():
    v.sort(key=lambda r:r["pos"]); bl=np.median([r["y1"] for r in v]); h=np.median([r["y1"]-r["y0"] for r in v])
    for a,b in zip(v,v[1:]):
        if b["pos"]==a["pos"]+1: gaps.append(b["x0"]-a["x1"])
    for r in v: base.append(r["y1"]-bl); hts.append((r["y1"]-r["y0"])-h)
def modes(x,name):
    x=np.array(x); h,e=np.histogram(x,bins=np.arange(np.percentile(x,1)-1,np.percentile(x,99)+2))
    print(f"  {name}: n={len(x)} median {np.median(x):.1f} IQR {np.percentile(x,25):.0f}..{np.percentile(x,75):.0f}; histogram: "+" ".join(f"{int(a)}:{c}" for a,c in zip(e,h) if c>len(x)*0.01))
print("(1)"); modes(gaps,"gap between consecutive glyphs (px)"); modes(base,"baseline offset (px)"); modes(hts,"height deviation (px)")
# (2) variants: per rune, spread of glyph widths/heights -> bimodality via 2-means gap
print("(2) per-rune width spread (px): ",{LAT[k]:round(float(np.std([r['x1']-r['x0'] for r in R if r['rune']==k])),1) for k in range(29)})
P56=[r for r in R if r["page"]==56]
if P56:
    runes56=lp2_pages()[56]["runes"]; 
    print("    page 56 F glyphs (interrupt at rune index 56 of the section):",[(r["line"],r["pos"],r["x1"]-r["x0"],r["y1"]-r["y0"]) for r in P56 if r["rune"]==0])
# (3) position-in-line / line-number uniformity of cipher runes (unsolved pages 0-55)
U=[r for r in R if r["page"]<=55]
for nm,key in (("column 0 (line start)",lambda r:r["pos"]==0),("column 1",lambda r:r["pos"]==1),("columns 2-4",lambda r:2<=r["pos"]<=4),("last column",None)):
    if key is None:
        last={k:max(r["pos"] for r in v) for k,v in lines.items()}; sel=[r["rune"] for r in U if r["pos"]==last[(r["page"],r["line"])]]
    else: sel=[r["rune"] for r in U if key(r)]
    print(f"(3) {nm}: n={len(sel)} chi2 p={chisquare(np.bincount(sel,minlength=29)).pvalue:.3f}")
for ln in range(0,12,3):
    sel=[r["rune"] for r in U if ln<=r["line"]<ln+3]; print(f"(3) lines {ln}-{ln+2}: n={len(sel)} chi2 p={chisquare(np.bincount(sel,minlength=29)).pvalue:.3f}")
