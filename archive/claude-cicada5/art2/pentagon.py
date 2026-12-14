"""The vine frames (pages 40-55) carry two five-dot rings beside the spirals: right ring 5 filled dots, left ring
3 filled + 2 hollow circles. Per page: locate all 5 ring positions (filled = solid blob, hollow = ring blob), record
which are filled; check whether the pattern changes from page to page (= could carry data), and compare the ring's
shape with the five-dot figure of pages 7/23/56."""
import glob,numpy as np,sys,io,contextlib
from PIL import Image; from scipy import ndimage
sys.path.insert(0,'/home/claude/cicada5/fold')
with contextlib.redirect_stdout(io.StringIO()): from dots import dots
ROOT="/home/claude/up/tools/cicada_tools-main/liber_primus/"
def ring(n,box):
    im=np.asarray(Image.open(glob.glob(ROOT+f"*/{n}.jpg")[0]).convert('L').crop(box))
    dark=im<252; lab,k=ndimage.label(dark); out=[]
    for i,s in enumerate(ndimage.find_objects(lab)):
        h=s[0].stop-s[0].start; w=s[1].stop-s[1].start
        if 18<=h<=40 and 18<=w<=40 and abs(h-w)<10:
            fill=(lab[s]==i+1).mean(); out.append(((s[1].start+s[1].stop)/2+box[0],(s[0].start+s[0].stop)/2+box[1],"filled" if im[s].mean()<128 else "hollow",round(fill,2)))
    return sorted(out,key=lambda t:np.arctan2(t[1]-np.mean([o[1] for o in out]),t[0]-np.mean([o[0] for o in out])))
pats={}
for n in range(40,56):
    try: L=ring(n,(300,1400,520,1620)); Rr=ring(n,(1890,1400,2110,1620))
    except IndexError: continue
    pats[n]=("".join("●" if o[2]=="filled" else "○" for o in L),"".join("●" if o[2]=="filled" else "○" for o in Rr),len(L),len(Rr))
    print(n,"left ring",pats[n][0],"| right ring",pats[n][1])
print("distinct left patterns:",set(p[0] for p in pats.values()),"| right:",set(p[1] for p in pats.values()))
L=ring(42,(300,1400,520,1620)); Rr=ring(42,(1890,1400,2110,1620))
def norm(P): P=np.array(P,float); P=P-P.mean(0); return P/np.sqrt((P**2).sum())
def best_match(A,B):
    import itertools; best=9
    for perm in itertools.permutations(range(5)):
        Bp=norm(B[list(perm)]); An=norm(A)
        for flip in (1,-1):
            X=An*[flip,1]; U,s,Vt=np.linalg.svd(X.T@Bp); d=np.sqrt(((X@(U@Vt)-Bp)**2).sum()); best=min(best,d)
    return best
P7=dots(7); Lp=np.array([(o[0],o[1]) for o in L]); Rp=np.array([(o[0],o[1]) for o in Rr])
reg=np.array([(np.cos(a),np.sin(a)) for a in np.linspace(0,2*np.pi,6)[:5]])
print("shape distance (0 = identical up to rotation/scale/reflection): left ring vs regular pentagon %.3f, right ring vs regular pentagon %.3f, page-7 dots vs regular pentagon %.3f, ring vs page-7 dots %.3f"%(best_match(Lp,reg),best_match(Rp,reg),best_match(P7,reg),best_match(Rp,P7)))
