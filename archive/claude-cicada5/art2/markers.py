"""Small discrete art markers outside the text block (three-dot triangles beside the spiral vines, the insect on the
tree trunk, cross bars) and the text line at the same height. Markers = small ink blobs (not rune boxes) in the
left/right margins; grouped into clusters; reported with their y and the matching text line on that page."""
import csv,json,glob,numpy as np,sys,collections
from PIL import Image; from scipy import ndimage
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import lp2_pages, LAT
ROOT="/home/claude/up/tools/cicada_tools-main/liber_primus/"
R=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(open("/home/claude/cicada5/geom/glyph_map.csv"))]
P=lp2_pages(); out=[]
for n in range(56):
    rb=[r for r in R if r["page"]==n]
    if not rb: continue
    tx0=min(r["x0"] for r in rb); tx1=max(r["x1"] for r in rb)
    ly=collections.defaultdict(list)
    for r in rb: ly[r["line"]].append((r["y0"]+r["y1"])/2)
    lines={k:np.median(v) for k,v in ly.items()}
    im=np.asarray(Image.open(glob.glob(ROOT+f"*/{n}.jpg")[0]).convert('L'))<128
    lab,k=ndimage.label(im); sl=ndimage.find_objects(lab)
    dots=[]
    for i,s in enumerate(sl):
        h=s[0].stop-s[0].start; w=s[1].stop-s[1].start; cx=(s[1].start+s[1].stop)/2; cy=(s[0].start+s[0].stop)/2
        if 12<=h<=45 and 12<=w<=45 and (cx<tx0-30 or cx>tx1+30) and abs(h-w)<10: dots.append((cx,cy))
    # cluster dots within 120 px
    cl=[]
    for d in dots:
        for c in cl:
            if abs(c[-1][0]-d[0])<120 and abs(c[-1][1]-d[1])<120: c.append(d); break
        else: cl.append([d])
    for c in cl:
        if len(c)>=2:
            y=np.mean([d[1] for d in c]); x=np.mean([d[0] for d in c]); li=min(lines,key=lambda k:abs(lines[k]-y))
            out.append((n,P[n]["section"][4:14],len(c),int(x),int(y),li,round(abs(lines[li]-y))))
for o in out: print("page %2d %-10s %d-dot cluster at x=%4d y=%4d -> nearest text line %2d (off by %d px)"%o)
