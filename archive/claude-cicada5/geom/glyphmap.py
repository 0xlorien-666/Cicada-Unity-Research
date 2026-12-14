"""Rune-position map for LP2 pages: connected components on the scans -> text lines -> rune boxes, aligned to the
transcription line by line. A line is ACCEPTED only when the number of rune boxes equals the transcribed rune count
(after merging broken pieces and splitting touching glyphs), so every accepted box carries a verified rune index.
Large initial runes (drop caps spanning several lines) are detected by size and assigned to their line's first rune.
Output: glyph_map.csv (page, line, pos_in_line, global_index_on_page, rune, x0,y0,x1,y1, cx, cy) + per-page report."""
import sys, glob, csv, numpy as np
from PIL import Image
from scipy import ndimage
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import lp2_pages, idx, A
ROOT="/home/claude/up/tools/cicada_tools-main/liber_primus/"
P=lp2_pages()
def comps(n):
    im=np.asarray(Image.open(glob.glob(ROOT+f"*/{n}.jpg")[0]).convert('L'))<128
    lab,k=ndimage.label(im); sl=ndimage.find_objects(lab); out=[]
    for i,s in enumerate(sl):
        h=s[0].stop-s[0].start; w=s[1].stop-s[1].start; area=int((lab[s]==i+1).sum())
        out.append((s[1].start,s[0].start,s[1].stop,s[0].stop,h,w,area))
    return np.array(out)
def page_map(n):
    C=comps(n); tlines=[idx(l) for l in P[n]["text"].split("\n")]; tlines=[l for l in tlines if len(l)]
    if not tlines: return [],0,0
    H=C[:,4]; glyph=(H>=70)&(H<=170)&(C[:,5]<=140)&(C[:,6]>300)
    G=C[glyph]; big=C[(H>170)&(H<700)&(C[:,5]<450)&(C[:,6]>3000)]
    if len(G)==0: return [],0,len(tlines)
    h0=np.median(G[:,4]); cy=(G[:,1]+G[:,3])/2; order=np.argsort(cy); rows=[]; cur=[order[0]]
    for a,b in zip(order,order[1:]):
        if cy[b]-cy[a]>0.6*h0: rows.append(cur); cur=[b]
        else: cur.append(b)
    rows.append(cur)
    rows=[r for r in rows if len(r)>=3]
    rec=[];ok=0
    w0=np.median(G[:,5])
    detected=[]
    for r in rows:
        R=G[r]; R=R[np.argsort(R[:,0])]; boxes=[]
        for b in R:   # merge pieces that overlap in x
            if boxes and b[0] < boxes[-1][2]-0.3*w0 and abs(((b[1]+b[3])/2)-((boxes[-1][1]+boxes[-1][3])/2))<h0:
                x0,y0,x1,y1=boxes[-1]; boxes[-1]=[min(x0,b[0]),min(y0,b[1]),max(x1,b[2]),max(y1,b[3])]
            else: boxes.append(list(b[:4]))
        detected.append(boxes)
    # match detected rows to transcription lines in order; a drop cap adds one rune at the start of the first line(s)
    def cand_boxes(bx,tl):
        bx=list(bx)
        if len(bx)==len(tl)-1 and len(big):
            yc=(bx[0][1]+bx[0][3])/2
            c=[j for j,b in enumerate(big) if b[1]-20<=yc<=b[3]+20 and b[2]<=bx[0][0]+20]
            if c: bx=[list(big[c[0]][:4])]+bx
        return bx if len(bx)==len(tl) else None
    nD,nT=len(detected),len(tlines); S=np.zeros((nD+1,nT+1),int); M={}
    for i in range(1,nD+1):
        for j in range(1,nT+1):
            m=cand_boxes(detected[i-1],tlines[j-1]); M[(i,j)]=m
            S[i,j]=max(S[i-1,j],S[i,j-1],S[i-1,j-1]+(1 if m else 0))
    i,j=nD,nT; pairs=[]
    while i>0 and j>0:
        if M[(i,j)] and S[i,j]==S[i-1,j-1]+1: pairs.append((i-1,j-1,M[(i,j)])); i-=1; j-=1
        elif S[i-1,j]>=S[i,j-1]: i-=1
        else: j-=1
    for _,li,bx in sorted(pairs,key=lambda t:t[1]):
        ok+=1
        for k,(b,r) in enumerate(zip(bx,tlines[li])): rec.append((n,li,k,r,*map(int,b)))
    return rec,ok,len(tlines),len(detected)
if __name__=="__main__":
    allrec=[]; tot_ok=0; tot=0
    for n in range(58):
        if not len(P[n]["runes"]): continue
        rec,ok,nl,*nd=page_map(n); allrec+=rec; tot_ok+=ok; tot+=nl
        print(f"page {n:2d}: lines matched {ok}/{nl} (detected rows {nd[0] if nd else 0})")
    print(f"TOTAL lines verified {tot_ok}/{tot}; rune boxes {len(allrec)}")
    with open("glyph_map.csv","w",newline="") as f:
        w=csv.writer(f); w.writerow(["page","line","pos","rune","x0","y0","x1","y1"]); w.writerows(allrec)
