"""Track B: register rune glyph boxes on pages 7, 23, 56 (connected components of dark ink, grouped into text
lines), then test whether the five-dot ellipse on the SAME page touches any glyph. Output glyph register CSV."""
import glob, numpy as np, csv, sys
from PIL import Image; from scipy import ndimage
sys.path.insert(0,'/home/claude/cicada5/fold'); 
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from dots import dots
L="/home/claude/up/tools/cicada_tools-main/liber_primus/"
def ellipse(P):
    x,y=P[:,0],P[:,1]; return np.linalg.svd(np.c_[x*x,x*y,y*y,x,y,np.ones(5)])[2][-1]
def val(co,x,y): A,B,C,D,E,F=co; return A*x*x+B*x*y+C*y*y+D*x+E*y+F
rows=[]
for n in (7,23,56):
    im=np.array(Image.open(glob.glob(L+f"*/{n}.jpg")[0]).convert('L'))<110
    lab,k=ndimage.label(ndimage.binary_closing(im,iterations=2)); boxes=ndimage.find_objects(lab)
    G=[(s[1].start,s[0].start,s[1].stop,s[0].stop) for s in boxes if 40<s[0].stop-s[0].start<140 and 8<s[1].stop-s[1].start<120]
    co=ellipse(dots(n)); sgn=np.sign(val(co,*dots(n).mean(0)))   # inside sign
    touch=0; inside=0
    for (x0,y0,x1,y1) in G:
        corners=[val(co,x,y)*sgn for x in (x0,x1) for y in (y0,y1)]
        if min(corners)<0<max(corners): touch+=1
        if max(corners)<0: pass
        if all(cv>0 for cv in corners): inside+=1
        rows.append((n,x0,y0,x1,y1))
    ys=[g[1] for g in G]
    print(f"page {n}: glyph-like components {len(G)}, text y-range {min(ys)}-{max(ys)}, dots y {dots(n)[:,1].min():.0f}-{dots(n)[:,1].max():.0f} | glyphs crossed by ellipse: {touch}, fully inside: {inside}")
csv.writer(open("glyph_register_p7_23_56.csv","w")).writerows([("page","x0","y0","x1","y1")]+rows)
