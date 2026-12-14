"""Spatial register audit: raw scans 40–57, earlier measured registrations, known p56 control."""
from pathlib import Path
import io,zipfile,itertools,hashlib
import numpy as np,pandas as pd
from PIL import Image
from scipy.ndimage import label,find_objects,center_of_mass
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment
from sympy import primerange
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).parent
Z=zipfile.ZipFile(R/'cicada_work/LP2_pages_40_to_57.zip')
def dots(p):
    im=Image.open(io.BytesIO(Z.read(f'page_{p}.jpg'))).convert('L'); assert im.size==(2400,3600)
    a=np.asarray(im)<100; lab,_=label(a);pts=[]
    for i,sl in enumerate(find_objects(lab),1):
        h,w=[s.stop-s.start for s in sl]
        if not (25<h<80 and 25<w<80 and abs(h-w)<8):continue
        m=lab[sl]==i;area=m.sum()
        if area<=.7*h*w*.785:continue
        cy,cx=center_of_mass(m);pts.append((cx+sl[1].start,cy+sl[0].start))
    return np.array(pts).reshape(-1,2)
D={p:dots(p) for p in range(40,58)};P=D[56];assert len(P)==5
print('p56 actual centroids',P.round(3).tolist())
print('all candidate component counts',[(p,len(q)) for p,q in D.items()])
# H,V measurements are archived, not remeasured here for pages 7 and 23.
h,v,d=2400.6268,3674.0184,419.3576
H=lambda q:q*np.array([-1,1])+[h,-d]
Hi=lambda q:q*np.array([-1,1])+[h,d]
V=lambda q:q*np.array([1,-1])+[0,v]
Q=Hi(P);print('p7 inferred',Q.round(3).tolist());print('p23 inferred',V(Q).round(3).tolist())
S=H(V(Q));T=V(H(Q)); print('HV prediction centroid',S.mean(0).round(3).tolist(),'VH prediction centroid',T.mean(0).round(3).tolist(),'delta', (T-S).mean(0).round(3).tolist())
print('H twice displacement',(H(H(Q))-Q).mean(0).round(3).tolist())
# Match shape, preserve size, search translations, distinct point assignment; use 15px tolerance (0.625% page width).
def match(a,b,tol=15,free=True):
    if not len(b):return 0,None
    shifts=[np.zeros(2)] if not free else [q-r for q in b for r in a]
    best=(-1,None)
    for t in shifts:
        dist=cdist(a+t,b);ii,jj=linear_sum_assignment(np.minimum(dist,tol+1));n=int((dist[ii,jj]<=tol).sum());
        if n>best[0]:best=(n,t)
    return best
print('half-turn predictions, fixed location and free translation, all raw scans')
for p,q in D.items():
    print(p,'HV',match(S,q,free=False)[0],'VH',match(T,q,free=False)[0],'free',match(S,q)[0])
# Affine spatial frame: use each noncollinear triple of the five actual dot points.
# Fit degree 1 or 2 polynomial modulo29 on first 42 active shifts, test last42, and assess rank/consistency.
with zipfile.ZipFile(R/'cicada_work/cicada5-research.zip') as z:
    g=pd.read_csv(z.open('cicada5/geom/glyph_map.csv')).query('page==56').sort_values(['line','pos'])
c=g.rune.to_numpy();alpha='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';assert hashlib.sha256(''.join(alpha[i] for i in c).encode()).hexdigest()=='c7fbf793ff74c949c7e250d1ed4e9d420a48f4ceef604dc00b10f02971c6bb6e'
xy=np.c_[(g.x0+g.x1)/2,(g.y0+g.y1)/2];active=np.delete(xy,56,axis=0);key=(np.array(list(primerange(2,1000)))[:84]-1)%29
# Fixed feature definition: round barycentric axes times 29, combine with square-derived E/O; test direct readouts, no fitted seeds.
E=np.array([[19,25],[28,21]]);O=np.array([[0,15],[14,8]])
I=np.eye(2,dtype=int);ops=[I,E,O,E@O%29,O@E%29]
def candidates(pts):
    out=[]
    for ids in itertools.permutations(range(5),3):
        a,b,c=pts[list(ids)];M=np.stack([b-a,c-a],1)
        if abs(np.linalg.det(M))<1000:continue
        q=(active-a)@np.linalg.inv(M).T
        q=np.rint(29*q).astype(int)%29
        for i,m in enumerate(ops):
            s=q@m.T%29
            for k,arr in enumerate([s[:,0],s[:,1],s.sum(1)%29,(s[:,0]-s[:,1])%29]):
                out.append((ids,i,k,arr))
    return out
def search(pts):
    cand=candidates(pts);arr=np.array([c[-1] for c in cand]);
    # all shifts and signs, train only first42. For each base candidate choose the most frequent training offset.
    a=np.concatenate([arr,-arr],0)%29;dif=(key[:42]-a[:,:42])%29
    counts=np.array([(dif==b).sum(1) for b in range(29)]).T
    i,b=np.unravel_index(counts.argmax(),counts.shape);pred=(a[i]+b)%29
    return int(counts[i,b]),int((pred[42:]==key[42:]).sum()),len(a)*29,(cand[i%len(cand)][:3],int(i>=len(cand)),int(b))
res=search(P);print('dot-frame key prediction train42, held42, configs, rule',res)
# Random anchor sets within the true dot bounding box, matched search budget. No claimed significance due to choice of feature map.
rng=np.random.default_rng(3301);null=[search(rng.uniform(P.min(0),P.max(0),(5,2)))[:2] for _ in range(100)]
print('random frame controls median',np.median(null,axis=0).tolist(),'held >= observed',sum(x[1]>=res[1] for x in null),'train >= observed',sum(x[0]>=res[0] for x in null))
# Plot actual p56 and inferred alternatives in absolute page coordinates.
fig,axs=plt.subplots(1,4,figsize=(10,4.6),layout='constrained')
for ax,pts,name,col in zip(axs,[Q,V(Q),P,np.vstack([S,T])],['p7 inferred','p23 inferred','p56 measured','Two fourth-state\npredictions'],['#436E9D','#436E9D','#436E9D','#B57635']):
    ax.set(xlim=(0,2400),ylim=(3600,0),aspect='equal',title=name);ax.set_xticks([0,1200,2400]);ax.set_yticks([0,1200,2400,3600]);ax.tick_params(labelsize=7)
    if ax==axs[-1]:
        ax.scatter(S[:,0],S[:,1],c=col,s=30,label='H after V');ax.scatter(T[:,0],T[:,1],facecolors='none',edgecolors='#527C6A',s=45,label='V after H');ax.legend(fontsize=7,loc='lower center')
    else:ax.scatter(pts[:,0],pts[:,1],c=col,s=30)
fig.suptitle('Absolute page coordinates, including the measured vertical displacement',fontsize=12);fig.savefig(R/'cicada_dot_spatial_register.png',dpi=160)
