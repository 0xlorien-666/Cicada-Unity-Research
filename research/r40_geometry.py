"""R40 original scan geometry. Input directory contains external JPEGs named per manifest.
No image output or copyrighted scan storage in research repo. Unicode is inventory label only."""
import json,sys,hashlib,collections
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage as ndi,signal
MANIFEST=json.loads(r'''{"p0.jpg":{"path":"liber_primus/007_sign_post_cross/0.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"abab573f7a3786f46fe4fab17d5f2dcf2476136b"},"p3.jpg":{"path":"liber_primus/008_spirals/3.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"3a7badc18e859868ef28d5b8b81bfde38e0ebbde"},"p6.jpg":{"path":"liber_primus/008_spirals/6.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"f442a9333c78e39bef3f53487ca24dac0c7942de"},"p8.jpg":{"path":"liber_primus/009_branches/8.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"504f0e193c393f67e16643cbe9b6288190b5a4e4"},"p15.jpg":{"path":"liber_primus/010_mobius/15.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"f380a4771461ad74eddf5b4e3e366c28ebc827c5"},"p23.jpg":{"path":"liber_primus/011_mayfly/23.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"feee4eed2a4f6d66456ff5a977f43c7ef297f8eb"},"p27.jpg":{"path":"liber_primus/012_wing_tree/27.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"b2fc14497a1def3bb20b0c4ab88d50ebd3a036ff"},"p33.jpg":{"path":"liber_primus/013_cuneiform/33.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"68d3e28d8c4161fdfe91a542f5bac8e276bc441e"},"p39.jpg":{"path":"liber_primus/013_cuneiform/39.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"819261c833837cbaa2bd200d210ca299d79031f3"},"p54.jpg":{"path":"liber_primus/015_hollow/54.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"5658a7f992c06ac7191f275cf32be2ce35b59754"},"p56.jpg":{"path":"liber_primus/016_an_end/56.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"afa3428764199ddf590baf0c055c8caedc079cb1"},"p57.jpg":{"path":"liber_primus/017_parable/57.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"4397143b4df5ad729b00cfd740a74994052f46d2"},"lp1_1.jpg":{"path":"liber_primus/000_a_warning/a_warning.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"73142da4b986c2679a100ac7be5399619d87843b"},"lp1_2.jpg":{"path":"liber_primus/001_welcome/welcome_1.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"fb390cedd9e26547f0b39563a1ce8998f0def030"},"lp1_3.jpg":{"path":"liber_primus/001_welcome/welcome_2.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"e6a27cd5b25948d27d3af5ba029e4ba44fbff46f"},"lp1_5.jpg":{"path":"liber_primus/003_a_koan/a_koan_1.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"596ae8f80ada7657f77f342d38d05ed0f997cae7"},"lp1_8.jpg":{"path":"liber_primus/003_a_koan/a_koan_4.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"fa928ae55ac841a795b5c12eead3e14efc8c419b"},"lp1_9.jpg":{"path":"liber_primus/004_the_loss_of_divinity/the_loss_of_divinity_1.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"369ee0a0eb59b999a5f9c0574d306fb78fa0b9ec"},"lp1_12.jpg":{"path":"liber_primus/004_the_loss_of_divinity/the_loss_of_divinity_4.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"754a18ce2d0b2f8bcdd03e0a0e458e2bc4912a0a"},"lp1_13.jpg":{"path":"liber_primus/005_a_koan/a_koan_1.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"28a1ac59a2f1f51d272e4e362c0c35b4be241347"},"lp1_15.jpg":{"path":"liber_primus/006_an_instruction/an_instruction.jpg","repo":"yo-yo-yo-jbo/cicada_tools","commit":"717625c5c742a706149a4aedd4e5e7d4d92fdd71","sha":"6f8059f7e8025bf3f51fceefe20be0cce8ce1e20"},"p40.jpg":{"path":"archives/scream314/assets/2014/liber-primus-complete/57.jpg","repo":"krisyotam/cicada3301","commit":"ccb069b25cce2cf1aa590ce9bdc88a51715c6a0d","sha":"83f661b6107587c5d153d6dea3f6bf03090a70bc"}}''')
ROWS=json.loads(r'''[{"book":1,"page":1,"glyph":"ᚱ","local1":1,"decoded":"ᚪ"},{"book":1,"page":2,"glyph":"ᚢ","local1":1,"decoded":"ᚹ"},{"book":1,"page":3,"glyph":"ᛒ","local1":144,"decoded":"ᚹ"},{"book":1,"page":5,"glyph":"ᚹ","local1":1,"decoded":"ᚪ"},{"book":1,"page":8,"glyph":"ᚹ","local1":104,"decoded":"ᚪ"},{"book":1,"page":9,"glyph":"ᚦ","local1":1,"decoded":"ᚦ"},{"book":1,"page":12,"glyph":"ᛋ","local1":45,"decoded":"ᛋ"},{"book":1,"page":12,"glyph":"ᚪ","local1":130,"decoded":"ᚪ"},{"book":1,"page":13,"glyph":"ᚪ","local1":1,"decoded":"ᚪ"},{"book":1,"page":15,"glyph":"ᚪ","local1":1,"decoded":"ᚪ"},{"book":2,"page":0,"glyph":"ᛋ","local1":1,"decoded":"-"},{"book":2,"page":3,"glyph":"ᛚ","local1":1,"decoded":"-"},{"book":2,"page":3,"glyph":"ᛈ","local1":120,"decoded":"-"},{"book":2,"page":6,"glyph":"ᚪ","local1":72,"decoded":"-"},{"book":2,"page":8,"glyph":"ᛉ","local1":1,"decoded":"-"},{"book":2,"page":15,"glyph":"ᛚ","local1":10,"decoded":"-"},{"book":2,"page":23,"glyph":"ᚢ","local1":1,"decoded":"-"},{"book":2,"page":27,"glyph":"ᛗ","local1":1,"decoded":"-"},{"book":2,"page":33,"glyph":"ᛞ","local1":1,"decoded":"-"},{"book":2,"page":33,"glyph":"ᛝ","local1":92,"decoded":"-"},{"book":2,"page":39,"glyph":"ᛡ","local1":120,"decoded":"-"},{"book":2,"page":40,"glyph":"ᚠ","local1":1,"decoded":"-"},{"book":2,"page":54,"glyph":"ᚪ","local1":1,"decoded":"-"},{"book":2,"page":56,"glyph":"ᚫ","local1":1,"decoded":"ᚪ"},{"book":2,"page":57,"glyph":"ᛈ","local1":1,"decoded":"ᛈ"}]''')

root=Path(sys.argv[1])
def fname(r):return ('lp1_' if r['book']==1 else 'p')+str(r['page'])+'.jpg'
def blob(p):
    b=p.read_bytes();return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def cc(m):
    a,n=ndi.label(m,np.ones((3,3),int));s=ndi.find_objects(a)
    counts=np.bincount(a.ravel())
    return a,[(j+1,t,counts[j+1]) for j,t in enumerate(s) if t is not None]
def box(t):
    y,x=t;return x.start,y.start,x.stop-x.start,y.stop-y.start
def colmask(a,k):
    r,g,b=a.transpose(2,0,1).astype(np.int16)
    return (r>=80)&(r-g>=k)&(r-b>=k)
def caps(a,k):
    m=colmask(a,k);lab,parts=cc(m)
    return lab,parts,sorted([(i,t,z)for i,t,z in parts if box(t)[3]>=300 and box(t)[2]>=15],key=lambda q:(box(q[1])[1],box(q[1])[0]))
def norm(m):
    h,w=m.shape;f=220/max(h,w);p=np.array(Image.fromarray(m).resize((max(1,round(w*f)),max(1,round(h*f))),Image.Resampling.NEAREST),bool)
    a=np.zeros((256,256),bool);y=(256-p.shape[0])//2;x=(256-p.shape[1])//2;a[y:y+p.shape[0],x:x+p.shape[1]]=p;return a
def d4(m):
    return [np.rot90(m,k)for k in range(4)]+[np.rot90(m[:,::-1],k)for k in range(4)]
def iou(x,y):
    return (x&y).sum()/(x|y).sum()
def bands(proj):
    z=np.flatnonzero(proj>=15)
    if not len(z):return []
    seg=np.split(z,np.flatnonzero(np.diff(z)>11)+1)
    return [(int(a[0]),int(a[-1])+1)for a in seg if 40<=a[-1]-a[0]+1<=180]
def fold_test(a,m,x,y):
    h,w=m.shape
    if x<w:return None
    dark=(a.max(2)<160)[:,:x]
    Y,X=np.ogrid[-5:6,-5:6];disk=X*X+Y*Y<=25
    v=m[:,::-1].astype(float);out=[]
    for z in [dark,ndi.binary_dilation(dark,structure=disk)]:
        cor=signal.correlate(z[:,x-w:x].astype(float),v,mode='valid',method='fft').ravel()
        c=np.rint(cor).astype(int);real=c[y]
        out.append([int(real),int(m.sum()),float(real/m.sum()),int(sum(c>=real)),len(c),int(c.argmax()),float(c.max()/m.sum())])
    plant=np.zeros((a.shape[0],w),float);plant[y:y+h]=v
    q=signal.correlate(plant,v,mode='valid',method='fft').ravel()
    out.append(['plant',float(q[y]/m.sum()),int(q.argmax())==y])
    return out
groups=collections.defaultdict(list)
for r in ROWS:groups[fname(r)].append(r)
registered=[];layout=[];folds={}
for f,rs in groups.items():
    p=root/f;assert blob(p)==MANIFEST[f]['sha'], f
    a=np.array(Image.open(p).convert('RGB'));assert a.shape==(3600,2400,3)
    lab,parts,c=caps(a,30)
    sens=[]
    for k in (20,40):
        _,_,c2=caps(a,k);sens.append([len(c2),[box(t)for _,t,_ in c2]])
    print('page',f,'detected',len(c),'expected',len(rs),'threshold sensitivity',sens)
    if len(c)!=len(rs):
        print('UNREGISTERED',f,[box(t)for _,t,_ in c]);continue
    ink=(a.max(2)<160)|colmask(a,30)
    _,inkparts=cc(ink)
    small=[box(t)for _,t,_ in inkparts if 40<=box(t)[3]<=180 and 8<=box(t)[2]<=180]
    sb=bands(ink[:,1100:1600].sum(1))
    for r,(i,t,z) in zip(rs,c):
        x,y,w,h=box(t);m=lab[t]==i
        hs=[box(v)[3] for j,v,k in parts if 50<=box(v)[3]<=180 and 8<=box(v)[2]<=180 and box(v)[0]>=x+w and abs(box(v)[1]-y)<=50]
        med=float(np.median(hs))if hs else None
        info=[r['book'],r['page'],r['glyph'],r['local1'],x,y,w,h,int(z),med,None if med is None else h/med]
        print('cap',*info)
        registered.append((r,info,norm(m)))
        bb=[]
        for lo,hi in sb:
            if lo<y-30 or lo>y+h+300:continue
            start=[u for u,v,ww,hh in small if u>=x-15 and u<min(x+1000,1900) and lo<=v+hh/2<hi]
            if start:bb.append((lo,hi,min(start),int(min(start)-x)))
            else:bb.append((lo,hi,None,None))
        within=[v for lo,hi,u,v in bb if (lo+hi)/2<y+h and v is not None]
        after=[v for lo,hi,u,v in bb if (lo+hi)/2>=y+h and v is not None]
        ok=bool(within and after and min(within)>=w and abs(after[0])<=15)
        layout.append((r,ok,bb))
        print('layout',r['book'],r['page'],r['local1'],'band starts relative capLeft',bb,'drop-cap',ok)
        if r['book']==2 and r['page'] in (8,54):
            folds[r['page']]=fold_test(a,m,x,y);print('fold',r['page'],folds[r['page']])
print('registered',len(registered),'of',len(ROWS))
print('height histogram',collections.Counter(t[1][7]for t in registered))
print('height range',min(t[1][7]for t in registered),max(t[1][7]for t in registered))
print('drop-cap strict matches',sum(t[1]for t in layout),'of',len(layout))
refs={}
for r,info,m in registered:
    k=r['glyph'];id=(r['book'],r['page'],r['local1'])
    if k not in refs:refs[k]=(id,m)
n=0;good=0;win=0;matches=[]
for r,info,m in registered:
    k=r['glyph'];id=(r['book'],r['page'],r['local1'])
    rid,ref=refs[k]
    if rid==id:continue
    s=np.array([iou(m,t)for t in d4(ref)])
    near=[(float(iou(m,v)),g)for g,(_,v)in refs.items()]
    score,pred=max(near)
    good+=int(pred==k);win+=int(s[0]>=s.max()-.02);n+=1;matches.append((id,k,s[0],s.max(),int(s.argmax())))
    print('repeat template',id,k,'ref',rid,'D4',np.round(s,4),'identity nearest',pred,round(score,4),'ties within .02',np.flatnonzero(s>=s.max()-.02).tolist())
print('repeat glyph holdout',good,n,'identity within .02',win,n)
# Compare distinct glyph near matches using identical normalization; display only top geometry cross-glyph candidates.
cross=[]
for k,(rid,m)in refs.items():
    for g,(qid,v)in refs.items():
        if k<g:
            s=np.array([iou(m,t)for t in d4(v)])
            cross.append((float(s.max()),k,g,int(s.argmax()),float(s[0])))
print('cross-glyph top D4',sorted(cross,reverse=True)[:10])
asym=[]
for k,(rid,m)in refs.items():
    s=np.array([iou(m,t)for t in d4(m)])
    if max(s[1:])<.95:
        plant=np.rot90(m);sc=[iou(plant,t)for t in d4(m)]
        asym.append((k,int(np.argmax(sc)),float(max(sc))))
print('asymmetric 90-degree plant',asym)

