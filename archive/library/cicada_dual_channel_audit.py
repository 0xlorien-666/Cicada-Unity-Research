from pathlib import Path
import numpy as np, sympy as s, pandas as pd, zipfile,json,cv2,re,textblob,hashlib
from PIL import Image
from scipy.ndimage import gaussian_filter
R=Path(__file__).parent;p=29
exec((R/'cicada_tensor_blocks.py').read_text().split('D={}')[0])
# exact artwork comparison of crops from archived montage: align independently by threshold bounding box
im=np.array(Image.open(R/'visual_revisit_motifs.jpg').convert('L'))
boxes={'LP1 figure':(5,85,520,193),'p22 figure':(533,240,1041,342),'p53 cicada':(85,793,439,929),'p55 cicada':(708,933,886,1006)}
from PIL import ImageDraw
canvas=Image.new('RGB',(900,480),'white');draw=ImageDraw.Draw(canvas)
def prep(box):
 x,y,X,Y=box;a=255-im[y:Y,x:X];yy,xx=np.where(a>80);a=a[yy.min():yy.max()+1,xx.min():xx.max()+1];return cv2.resize(a.astype('float32')/255,(400,120),interpolation=cv2.INTER_AREA)
def compare(a,b):
 # compare at all integer offsets +/- 12 pixels in fixed central crop; no warping after bounding-box rescale.
 aa=a[12:-12,12:-12];res=[]
 for y in range(-12,13):
  for x in range(-12,13):
   bb=b[12+y:108+y,12+x:388+x]; v=np.corrcoef(aa.ravel(),bb.ravel())[0,1];res.append((v,x,y))
 return max(res)
for k,(a,b) in enumerate([('LP1 figure','p22 figure'),('p53 cicada','p55 cicada')]):
 u=prep(boxes[a]);v=prep(boxes[b]);orient={'identity':v,'H':v[:,::-1],'V':v[::-1,:],'HV':v[::-1,::-1]};res={name:compare(u,w) for name,w in orient.items()};print('art',a,b,{n:(round(v[0],4),*v[1:]) for n,v in res.items()});name=max(res,key=lambda x:res[x][0]);r,dx,dy=res[name];a0=u[12:-12,12:-12];b0=orient[name][12+dy:108+dy,12+dx:388+dx];rgb=np.stack([1-a0,1-np.maximum(a0,b0),1-b0],2);draw.text((20,240*k+8),f'{a} vs {b} | best {name} | r={r:.3f}',fill='black');canvas.paste(Image.fromarray(np.uint8((1-u)*255)).convert('RGB'),(20,240*k+30));canvas.paste(Image.fromarray(np.uint8((1-orient[name])*255)).convert('RGB'),(460,240*k+30));canvas.paste(Image.fromarray(np.uint8(rgb*255)),(260,240*k+145))
canvas.save(R/'cicada_art_alignment_audit.png')
# Two 2D channels, using the original square products. Keep state scale and signs.
E=np.array(blocks(A)[1]*blocks(B)[1],dtype=np.int32)%p;O=np.array(blocks(A)[2]*blocks(B)[2],dtype=np.int32)%p
print('E O',E.tolist(),O.tolist())
# The relative sign is a character of D4: reflection in rows or columns -> - on odd; half-turn -> +.
# For this pair, compute joint exact order and observation rank under page parity schedules.
def rows(flags,style='readout'):
 U=np.eye(2,dtype=np.int32);V=U.copy();out=[]
 for f in flags:
  out.append(np.r_[U[0],f*V[0] if style=='readout' else V[0]]%p)
  U=E@U%p;V=O@V%p if style=='readout' else f*O@V%p
 return np.array(out,dtype=np.int32)
def solve(M,y):
 A=np.c_[M,y].astype(np.int64)%p;r=0;piv=[]
 for j in range(M.shape[1]):
  ii=next((i for i in range(r,len(A)) if A[i,j]),None)
  if ii is None:continue
  A[[r,ii]]=A[[ii,r]];A[r]=A[r]*pow(int(A[r,j]),-1,p)%p
  for i in range(len(A)):
   if i!=r:A[i]=(A[i]-A[i,j]*A[r])%p
  piv.append(j);r+=1
 x=np.zeros(M.shape[1],int)
 for i,j in enumerate(piv):x[j]=A[i,-1]
 return x,r,not np.any((np.all(A[:,:-1]==0,axis=1))&(A[:,-1]!=0))
with zipfile.ZipFile(R/'cicada_work/cicada5-research.zip') as z:
 d=pd.read_csv(z.open('cicada5/geom/glyph_map.csv')).sort_values(['page','line','pos']);good=set(map(tuple,json.loads(z.read('cicada5/geom/good_lines.json'))))
a=d[d.page==56].rune.to_numpy();alpha='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';assert hashlib.sha256(''.join(alpha[i] for i in a).encode()).hexdigest()=='c7fbf793ff74c949c7e250d1ed4e9d420a48f4ceef604dc00b10f02971c6bb6e'
key=(np.array(list(s.primerange(2,1000)))[:84]-1)%p
# no fitting beyond four known positions: recover synthetic seed, then compare actual known key.
for label,flags in [('constant',np.ones(84,int)),('alternate',(-1)**np.arange(84)),('F pulse',np.where(np.delete(a,56)==0,-1,1))]:
 for style in ['readout','transition']:
  M=rows(flags,style);seed=np.array([7,23,15,19]);syn=M@seed%p
  # first eight values suffice even if initial four are not full rank
  x,r,ok=solve(M[:8],syn[:8]);t,rr,okk=solve(M[:8],key[:8]);print('p56',label,style,'rank',r,'synthetic match',int(np.sum(M@x%p==syn)),'actual first8 consistent',okk,'actual held matches',int(np.sum(M[8:]@t%p==key[8:])))
# roots: partial accepted line map; reset on every line (explicit model). Use same 2-coordinate seed for both channels, then compare parity assignment to its complement and constant orientation.
# Language bigram model as in previous work, but all adjacent within mapped lines (including word boundaries).
L=['F','U','TH','O','R','C','G','W','H','N','I','J','EO','P','X','S','T','B','E','M','L','NG','OE','D','A','AE','Y','IA','EA'];mp={v.lower():i for i,v in enumerate(L)};mp.update(k=5,q=5,v=1,z=15)
def enc(t):
 out=[];i=0
 while i<len(t):
  c=t[i:i+2] if t[i:i+2] in mp else t[i];i+=len(c)
  if c in mp:out.append(mp[c])
 return np.array(out,int)
counts=np.ones((29,29))*10
for l in next(Path(textblob.__file__).parent.rglob('en-spelling.txt')).read_text().splitlines():
 q=l.split()
 if len(q)==2 and q[1].isdigit():
  v=enc(q[0]);np.add.at(counts,(v[:-1],v[1:]),int(q[1]))
log=np.log2(counts/counts.sum(1,keepdims=True)*29)
valid=d[[t in good for t in zip(d.page,d.line)]].query('8<=page<=14');lines=[(pg,g.rune.to_numpy()) for (pg,ln),g in valid.groupby(['page','line'])];seeds=np.indices((29,29)).reshape(2,-1).T
print('root lines',len(lines),'runes',sum(len(v) for _,v in lines),'seeds',len(seeds));print('baseline',*[round(sum(log[v[:-1],v[1:]].sum() for pg,v in lines if (pg<=10)==train)/sum(len(v)-1 for pg,v in lines if (pg<=10)==train),5) for train in [True,False]])
for label,fn in [('left plus right minus',lambda pg: (-1)**pg),('left minus right plus',lambda pg: -(-1)**pg),('all plus',lambda pg:1),('all minus',lambda pg:-1)]:
 for style in ['readout','transition']:
  score=np.zeros((2,len(seeds)));n=np.zeros(2,int)
  for pg,v in lines:
   M=rows(np.full(len(v),fn(pg)),style);M=(M[:,:2]+M[:,2:])%p;y=(v-seeds@M.T)%p;k=int(pg>10);score[k]+=log[y[:,:-1],y[:,1:]].sum(1);n[k]+=len(v)-1
  score/=n[:,None];j=score[0].argmax();print('roots',label,style,'seed',seeds[j].tolist(),'train/held',score[:,j].round(5).tolist(),'held percentile',round(np.mean(score[1]<=score[1,j]),4))
# Full independent 4D initial state. Precompute shift-pair scores by page side and within-line position.
# Avoid fitting test pages. All 29^4 seeds, including zero; line-local reset as above.
maxlen=max(len(v) for _,v in lines);ss=np.indices((29,29,29,29),dtype=np.int32).reshape(4,-1).T
scores=np.zeros((2,2,maxlen-1,29,29),np.float64);den=np.zeros(2,int);shift=np.arange(29)
for pg,v in lines:
 k=int(pg>10);b=pg%2;den[k]+=len(v)-1
 for j,(a,b0) in enumerate(zip(v[:-1],v[1:])):scores[k,b,j]+=log[(a-shift[:,None])%p,(b0-shift[None,:])%p]
print('independent states',len(ss),'line-local transition counts',den.tolist())
for label,f in [('art readout', [1,-1]),('opposite art readout',[-1,1]),('constant plus',[1,1]),('constant minus',[-1,-1])]:
 best=(-np.inf,None,None); held_all=[];train_all=[]
 rm=[rows(np.full(maxlen,sign)) for sign in f]
 for start in range(0,len(ss),20000):
  q=ss[start:start+20000];sc=np.zeros((2,len(q)))
  for side in range(2):
   k=q@rm[side].T%p
   for j in range(maxlen-1):sc+=scores[:,side,j,k[:,j],k[:,j+1]]
  sc/=den[:,None];m=sc[0].argmax()
  if sc[0,m]>best[0]:best=(sc[0,m],q[m].tolist(),sc[1,m]);held_all.append(sc[1]);train_all.append(sc[0])
  else:held_all.append(sc[1]);train_all.append(sc[0])
 print('full independent',label,'best',best,'held percentile',float(np.mean(np.concatenate(held_all)<=best[2])))
# Verify relative signs using sum/difference of two readouts and tensor product identity.
u=np.array([7,23]);v=np.array([15,19]);even=E@u%p;odd=O@v%p;plus=(even+odd)%p;minus=(even-odd)%p
print('sample separated vectors',even.tolist(),odd.tolist(),'plus',plus.tolist(),'minus',minus.tolist(),'recovered',((plus+minus)*15%p).tolist(),((plus-minus)*15%p).tolist())
# H/V distinction: introduce independent spatial coordinates and retain them (not inferred from square).
# algebraic four-state action diag(sx,sy,1,sx*sy). Two generators commute, independent, each squares to I.
for sx,sy in [(1,1),(-1,1),(1,-1),(-1,-1)]:print('state',sx,sy,'diagonal', [sx,sy,1,sx*sy])
