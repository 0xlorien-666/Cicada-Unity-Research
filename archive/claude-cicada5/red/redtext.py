"""Small red runes (headings / red lines) on LP2 pages: measure the share of red ink inside every glyph-map box.
Covers verified lines; also scans ALL detected boxes (unverified lines flagged) so red headings in misaligned lines
are not missed. Groups consecutive red runes into red runs per page."""
import csv,json,glob,numpy as np,sys,collections
from PIL import Image
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import LAT,GP
ROOT="/home/claude/up/tools/cicada_tools-main/liber_primus/"
good={tuple(x) for x in json.load(open("/home/claude/cicada5/geom/good_lines.json"))}
R=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(open("/home/claude/cicada5/geom/glyph_map.csv"))]
red=[]; byp=collections.defaultdict(list)
for r in R: byp[r["page"]].append(r)
for n,rs in byp.items():
  img=np.asarray(Image.open(glob.glob(ROOT+f"*/{n}.jpg")[0]).convert('RGB'))
  for r in rs:
    a=img[r["y0"]:r["y1"],r["x0"]:r["x1"]].astype(int); ink=(a.sum(2)<450); rd=(a[:,:,0]>150)&(a[:,:,1]<110)&(a[:,:,2]<110)
    r["red"]=rd.sum()/max(1,(ink|rd).sum()); r["good"]=(n,r["line"]) in good; r["big"]=r["y1"]-r["y0"]>170
    if r["red"]>0.5: red.append(r)
runs=[];cur=[]
for r in sorted(red,key=lambda r:(r["page"],r["line"],r["pos"])):
    if cur and r["page"]==cur[-1]["page"] and ((r["line"]==cur[-1]["line"] and r["pos"]==cur[-1]["pos"]+1) or (r["line"]==cur[-1]["line"]+1 and r["pos"]==0)): cur.append(r)
    else:
        if cur: runs.append(cur)
        cur=[r]
if cur: runs.append(cur)
for run in runs:
    s=[x["rune"] for x in run]; print(f"page {run[0]['page']:2d} line {run[0]['line']:2d} pos {run[0]['pos']:2d}: {len(s):2d} red runes {''.join(LAT[i]+'.' for i in s)[:70]} | GP sum {int(GP[s].sum())} | verified {all(x['good'] for x in run)} | drop cap {any(x['big'] for x in run)}")
json.dump([[ {k:int(v) if not isinstance(v,(bool,float)) else v for k,v in x.items()} for x in run] for run in runs],open("redruns.json","w"))
print("red runs:",len(runs),"red runes:",sum(len(r) for r in runs))
