# Find grey dot squares (value 40-120) and cluster them into marks.
import numpy as np,sys,json
from PIL import Image
D='/tmp/lpimg/iddqd/liber-primus__images--full/'
def label(mask):
    H,W=mask.shape; lab=np.zeros((H,W),np.int32); n=0; comps=[]
    ys,xs=np.nonzero(mask)
    seen=set()
    for y,x in zip(ys,xs):
        if lab[y,x]: continue
        n+=1; st=[(y,x)]; lab[y,x]=n; pts=[]
        while st:
            a,b=st.pop(); pts.append((a,b))
            for da,db in ((1,0),(-1,0),(0,1),(0,-1)):
                c,d=a+da,b+db
                if 0<=c<H and 0<=d<W and mask[c,d] and not lab[c,d]:
                    lab[c,d]=n; st.append((c,d))
        comps.append(pts)
    return comps
out={}
for i in range(75):
    im=np.array(Image.open(f'{D}{i:02d}.jpg').convert('L'))
    m=(im<130)
    from scipy import ndimage
    lab,n=ndimage.label(m); objs=ndimage.find_objects(lab); sq=[]
    for k,o in enumerate(objs):
        h=o[0].stop-o[0].start; w=o[1].stop-o[1].start
        if 6<=h<=26 and 6<=w<=26 and abs(h-w)<=5 and (lab[o]==k+1).sum()>0.65*h*w:
            sq.append(((o[0].start+o[0].stop)//2,(o[1].start+o[1].stop)//2))
    cl=[]
    for p in sorted(sq):
        for c in cl:
            if any(abs(p[0]-q[0])<60 and abs(p[1]-q[1])<45 for q in c): c.append(p);break
        else: cl.append([p])
    marks=[]
    for c in cl:
        if len(c)<4: continue
        xs=sorted(q[1] for q in c); cols=[]
        for q in sorted(c,key=lambda q:q[1]):
            if cols and abs(q[1]-cols[-1][0])<12: cols[-1][1]+=1
            else: cols.append([q[1],1])
        import statistics
        g=int(np.median([im[q[0],q[1]] for q in c]))
        marks.append({'grey':g,'y':min(q[0] for q in c),'x':min(q[1] for q in c),'n':len(c),'cols':[k for _,k in cols]})
    marks.sort(key=lambda m:(m['y']//80,m['x']))
    out[i]=marks
    print(i,[(m['n'],m['cols'],m['grey']) for m in marks],flush=True)
json.dump(out,open('marks2.json','w'))
