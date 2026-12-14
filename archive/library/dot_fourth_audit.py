import zipfile,io,numpy as np
from PIL import Image,ImageDraw
from scipy.ndimage import label,find_objects,center_of_mass
from scipy.spatial.distance import cdist
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip')
def dots(p):
 n=next(n for n in z.namelist() if n.endswith('/%d.jpg'%p));a=np.array(Image.open(io.BytesIO(z.read(n))).convert('RGB').resize((480,720))).min(2)<100
 lab,n=label(a);pts=[]
 for i,sl in enumerate(find_objects(lab)):
  if sl is None:continue
  h=sl[0].stop-sl[0].start;w=sl[1].stop-sl[1].start
  if not (9<=h<=17 and 9<=w<=17 and .8<=w/h<=1.25):continue
  m=lab[sl]==i+1;area=m.sum()
  if 110<=area<=165 and area/(w*h)>.65:
   yy,xx=center_of_mass(m);pts.append((xx+sl[1].start,yy+sl[0].start))
 return np.array(pts).reshape(-1,2)
base=dots(7);base=base[base[:,1]>480];base-=base.mean(0);assert len(base)==5
sgns=np.array([[1,1],[1,-1],[-1,1],[-1,-1]])
print('Reference centered coordinates:',base.round(3).tolist())
print('Whole-page search: all 58 LP2 pages, four orientations, translations only; 1 px tolerance; components selected by size/roundness')
for p in range(58):
 a=dots(p)
 if len(a)<3:continue
 hits=[]
 for s in sgns:
  b=base*s;mx=0
  for v in a:
   for w in b:
    ds=cdist(b+(v-w),a).min(1);mx=max(mx,int((ds<=1).sum()))
  hits.append(mx)
 if max(hits)>=3:print(p,len(a),hits)
# make schematic
im=Image.new('RGB',(720,540),'white');d=ImageDraw.Draw(im)
for i,(s,name) in enumerate(zip(sgns,['Page 7: identity','Page 23: top-bottom','Page 56: left-right','Predicted: half-turn'])):
 x=(i%2)*360;y=(i//2)*270
 d.rectangle((x+10,y+10,x+350,y+260),outline='#999999',width=2);d.text((x+20,y+20),name,fill='black')
 for px,py in base*s:
  cx=x+180+px*1.8;cy=y+140+py*1.8;d.ellipse((cx-10,cy-10,cx+10,cy+10),fill='#1c536b' if i!=3 else '#cc8833')
im.save('/mnt/data/dot_four_orientations.png')
