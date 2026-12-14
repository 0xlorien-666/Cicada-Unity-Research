import zipfile,io,numpy as np
from PIL import Image,ImageDraw
from scipy.ndimage import label,center_of_mass,binary_dilation
from itertools import permutations
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip')
W,H=480,720
ps=[0,2,7,8,14,22,23,53,54,55,56,57]
ims={p:np.asarray(Image.open(io.BytesIO(z.read(next(n for n in z.namelist() if n.endswith('/%d.jpg'%p))))).convert('RGB').resize((W,H))) for p in ps}
# fixed side strip, at source coordinates, no registration or fitted scale.
y,x=np.indices((H,W));side=(x<110)|(x>=370);side &= (y>=100)&(y<590)
trans={'identity':lambda a:a,'left-right':lambda a:a[:,::-1],'top-bottom':lambda a:a[::-1,:],'half-turn':lambda a:a[::-1,::-1]}
print('SIDE MASKS, exact IoU, thresholds 90/130/170, no translation')
for p in ps:
 if p==55:continue
 rs=[]
 for t,f in trans.items():
  sc=[]
  for th in (90,130,170):
   a=(ims[55].min(2)<th)&side;b=(f(ims[p]).min(2)<th)&side
   sc.append((a&b).sum()/max(1,(a|b).sum()))
  rs.append((round(sc[1],4),t,[round(v,4) for v in sc]))
 print(p,sorted(rs,reverse=True))
# five dots are dark isolated components in a broad artwork window at each page edge.
# select only near-round components with area 15..200 at 480x720, and radius aspect 0.65..1.55.
from scipy.ndimage import find_objects
pts={}
for p in [7,23,56]:
 a=ims[p].min(2)<100
 a &= (y>480) if p!=23 else (y<240)
 labs,n=label(a); cells=find_objects(labs); cand=[]
 for i,sl in enumerate(cells):
  if sl is None:continue
  h=sl[0].stop-sl[0].start;w=sl[1].stop-sl[1].start; m=labs[sl]==i+1; area=m.sum()
  if 15<=area<=200 and .65<=w/h<=1.55 and area/(w*h)>.55:
   yy,xx=center_of_mass(m);cand.append((area,xx+sl[1].start,yy+sl[0].start))
 print('DOT candidates',p,cand)
 pts[p]=np.array([(x,y) for _,x,y in sorted(cand,reverse=True)[:5]])
# compare all four orientations with centroid translation only, no scale. exhaust assignments.
print('DOT FIT rms pixels, normalized by reference RMS radius')
for p in [23,56]:
 a=pts[7]-pts[7].mean(0);b=pts[p]-pts[p].mean(0);r=np.sqrt(np.mean(np.sum(a*a,axis=1)))
 for name,sign in [('identity',[1,1]),('left-right',[-1,1]),('top-bottom',[1,-1]),('half-turn',[-1,-1])]:
  B=b*sign; best=min(np.sqrt(np.mean(np.sum((a-B[list(k)])**2,axis=1))) for k in permutations(range(5)))
  print(p,name,round(best,3),round(best/r,4))
# produce three separate crops with no contrast manipulation except isolated faint tree enhancement
im=Image.fromarray(ims[55]); im.save('/mnt/data/page55_source.png')
# central gray artwork approximate rectangle x 130..350 y 275..490; verify visually
im.crop((125,270,355,490)).save('/mnt/data/page55_tree_crop.png')
# visual overlays for page 2,53,54 using LR and identity. Red: moving, blue: target, black overlap.
out=Image.new('RGB',(960,3*740),'white');d=ImageDraw.Draw(out)
for i,p in enumerate([2,53,54]):
 for j,(name,f) in enumerate(list(trans.items())[:2]):
  a=ims[55].min(2)<130;b=f(ims[p]).min(2)<130
  rgb=np.full((H,W,3),255,np.uint8);rgb[a]=[45,90,180];rgb[b]=[210,45,45];rgb[a&b]=[25,25,25]
  out.paste(Image.fromarray(rgb),(j*480,i*740+20));d.text((j*480+10,i*740+3),f'55 vs {p} | {name} | blue=55 red={p}',fill='black')
out.save('/mnt/data/tree_fixed_overlays.jpg',quality=93)
