"""Cross-page stencil test: lay the five-dot ellipse (as drawn on page 7, 23 and 56) over EVERY page and list the
verified runes whose centres fall inside it. A stencil instruction would give readable letters on some page."""
import csv, json, numpy as np, sys, io, contextlib
sys.path.insert(0,'/home/claude/cicada5/fold'); sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import LAT
with contextlib.redirect_stdout(io.StringIO()): from dots import dots
good={tuple(x) for x in json.load(open("good_lines.json"))}
R=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(open("glyph_map.csv")) if (int(r["page"]),int(r["line"])) in good]
def conic(P):
    x,y=P[:,0],P[:,1]; return np.linalg.svd(np.c_[x*x,x*y,y*y,x,y,np.ones(5)])[2][-1]
E={src:conic(dots(src)) for src in (7,23,56)}
for src,co in E.items():
    A_,B,C,D,F_,G=co; c=dots(src).mean(0); sg=np.sign(A_*c[0]**2+B*c[0]*c[1]+C*c[1]**2+D*c[0]+F_*c[1]+G)
    hits={}
    for r in R:
        x=(r["x0"]+r["x1"])/2; y=(r["y0"]+r["y1"])/2
        if sg*(A_*x*x+B*x*y+C*y*y+D*x+F_*y+G)>0: hits.setdefault(r["page"],[]).append((r["line"],r["pos"],r["rune"]))
    print(f"ellipse from page {src}: pages with runes inside: {len(hits)}")
    for pg,v in sorted(hits.items()):
        v.sort(); print(f"   page {pg:2d}: {len(v):2d} runes  {''.join(LAT[t[2]] for t in v)}")
