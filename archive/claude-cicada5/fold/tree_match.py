"""Is the blurred tree on page 32 the same tree as the faint outline on page 55 (and mirrored or not)?
Fill the outline, blur both, crop to bounding box, compare correlation for normal vs mirrored.
Control: the left-edge tree on page 8 (a different tree)."""
import glob,numpy as np
from PIL import Image, ImageOps, ImageFilter
from scipy import ndimage
L="/home/claude/up/tools/cicada_tools-main/liber_primus/"
f=lambda n:Image.open(glob.glob(L+f"*/{n}.jpg")[0]).convert('L')
def prep(im,thr,fill=False,box=None):
    if box: im=im.crop(box)
    a=np.array(im)<thr
    if fill: a=ndimage.binary_fill_holes(ndimage.binary_closing(a,iterations=6))
    ys,xs=np.where(a); a=a[ys.min():ys.max(),xs.min():xs.max()]
    return Image.fromarray((a*255).astype('uint8'))
def sim(A,B):
    A=np.array(A.resize((120,120)).filter(ImageFilter.GaussianBlur(6)),float); B=np.array(B.resize((120,120)).filter(ImageFilter.GaussianBlur(6)),float)
    A-=A.mean();B-=B.mean(); return (A*B).sum()/np.sqrt((A*A).sum()*(B*B).sum())
t32=prep(f(32),110,box=(600,1900,1900,3400))
t55=prep(f(55),235,fill=True,box=(600,1650,1900,3000))
t8=prep(f(8),120,box=(0,500,500,3500))
print("32 vs 55 normal  %.3f"%sim(t32,t55)); print("32 vs 55 mirror  %.3f"%sim(t32,ImageOps.mirror(t55)))
print("control 32 vs page-8 tree %.3f / mirrored %.3f"%(sim(t32,t8),sim(t32,ImageOps.mirror(t8))))
