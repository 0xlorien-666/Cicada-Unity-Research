import cv2,numpy as np,json,zipfile,csv
from pathlib import Path
from sympy import primerange
base=Path(__file__).parent
z=zipfile.ZipFile(base/'recovered/cicada_tools-main.zip'); j=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/015_hollow/section.json'))))
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; G=np.array(list(primerange(2,110)))%29; S=np.unique(G)
rows=[]
for p in j['pages']:
 n=p['number']; im=cv2.imread(str(base/f'lp2_last_sections/page_{n}.jpg')); gray=cv2.cvtColor(im,cv2.COLOR_BGR2GRAY); m=gray<140
 for i,line in enumerate(p['text'].splitlines()):
  y=(976 if n==54 else 730)+188*i; x0=760 if n==54 and i<3 else 590
  a=m[y-65:y+65,x0:1810].astype('uint8'); N,_,s,c=cv2.connectedComponentsWithStats(a)
  cc=sorted([(int(x+x0),int(yy+y-65),int(w),int(h),float(cx+x0),float(cy+y-65)) for (x,yy,w,h,area),(cx,cy) in zip(s[1:],c[1:]) if h>65 and area>80])
  if n==54 and i==0:
   aa=im[880:1450,580:755]; mm=((aa[:,:,2]>aa[:,:,1].astype(float)*1.5)&(aa[:,:,1]<150)).astype('uint8'); _,_,ss,ct=cv2.connectedComponentsWithStats(mm); k=1+ss[1:,-1].argmax(); x,yy,w,h,_=ss[k];cx,cy=ct[k];cc.insert(0,(x+580,yy+880,w,h,cx+580,cy+880))
  runes=[A.index(c) for c in line if c in A];assert len(cc)==len(runes),(n,i,len(cc),len(runes))
  for k,(r,(x,yy,w,hh,cx,cy)) in enumerate(zip(runes,cc)):
   rows.append([len(rows),n,i,k,r,x,yy,w,hh,x+w/2,yy+hh/2,cx,cy,y,cc[k+1][0]-x-w if k+1<len(cc) else -1])
R=np.array(rows); h=R[:,4].astype(int); assert len(h)==308
with open(base/'hollow_physical_coordinates.csv','w') as f:
 w=csv.writer(f);w.writerow('address page line column rune_index left top width height box_x box_y ink_x ink_y nominal_line_y gap_after'.split());w.writerows(rows)
print('all glyph boxes',len(rows),'pages',np.unique(R[:,1],return_counts=True)[1].tolist(),'ordinary heights median',np.median(R[1:,8]),'width median',np.median(R[1:,7]))
print('line counts',[(int(p),int(l),int(np.sum((R[:,1]==p)&(R[:,2]==l)))) for p,l in sorted(set(map(tuple,R[:,1:3])))])
print('gap after counts',np.unique(R[R[:,14]>=0,14],return_counts=True));
# Width predictable from glyph identity: leave-one-out median and check residuals.
e=[]
for i in range(1,len(R)):
 others=(h==h[i])&(np.arange(len(R))!=i)&(np.arange(len(R))!=0)
 if others.any():e.append(abs(R[i,7]-np.median(R[others,7])))
print('glyph width leave-one-out absolute residual median / <=2px fraction',np.median(e),np.mean(np.array(e)<=2))
c=np.array([61,111,161,211,261]);k=np.arange(1,25);L=c[:,None]-k;Q=c[:,None]+k;d=np.r_[0,np.diff(h)%29];D=(d[Q]-d[L]-12)%29
# Physical coordinates in natural units, centered at the artwork's page midpoint or text left margin.
# For each candidate take nearest integer then residue. Use geometry only, not rune values.
x=R[:,9]; y=R[:,10]; line=R[:,2];col=R[:,3]; width=np.median(R[1:,7]);height=np.median(R[1:,8]);pitch=188
F={ 'x glyph-width units':(x-1200)/width, 'y line-pitch units':(y-1800)/pitch,'x glyph-height units':(x-1200)/height,'page-centered radial glyph-height units':np.hypot(x-1200,y-1800)/height,'line number':line,'column number':col,'within-line gap glyph-width units':np.maximum(R[:,14],0)/width}
AA=[];lab=[]
for name,f in F.items():
 for mode,v in [('left',f[L]),('right',f[Q]),('midpoint',(f[L]+f[Q])/2),('displacement',f[Q]-f[L])]:
  AA.append(np.rint(v).astype(int)%29);lab.append((name,mode))
AA=np.array(AA); good=lambda a,d:np.isin((a-15*d)%29,S)&np.isin((a+15*d)%29,S)
s=good(AA,D).sum(-1);w=s[:,:2].sum(1).argmax();best=s.sum(1).argmax();print('geometry candidate count',len(lab),'selected',lab[w],'train',s[w,:2].sum(),'test',s[w,2:].sum(),'per frame',s[w].tolist(),'best all',lab[best],s[best].sum())
# Compare with previous arithmetic feature selected in prior turn.
prev=(G[h[Q]]-1)%29; print('previous GP totient feature support',good(prev,D).sum(-1).tolist())
# Permute D within frame, retaining the measured feature arrays, repeat training selection in each null.
rng=np.random.default_rng(805); B=20000; tails=np.zeros(2,int); means=np.zeros(2);obs=np.array([s[best].sum(),s[w,2:].sum()]);
for _ in range(B//100):
 ds=rng.permuted(np.broadcast_to(D,(100,*D.shape)),axis=-1);ss=good(AA[None],ds[:,None]).sum(-1); ww=ss[:,:,:2].sum(2).argmax(1); vals=np.stack([ss.sum(2).max(1),ss[np.arange(100),ww,2:].sum(1)],axis=1);tails+=(vals>=obs).sum(0);means+=vals.sum(0)
print('null full / heldout tails',tails.tolist(),'of',B,'means',means/B)
# Physical frame mirror about same-page fixed vertical axis x=1200: direct tolerance at half typical glyph width.
for i in range(5):
 same=R[L[i],1]==R[Q[i],1]; same_line=same&(line[L[i]]==line[Q[i]]); err=abs(x[L[i]]+x[Q[i]]-2400)/2; print('mirror centre',c[i],'same page',same.sum(),'same line',same_line.sum(),'near page axis',int((same&(err<=width/2)).sum()),'median midpoint x error (same page px)',float(np.median(err[same])) if same.any() else None)
# Apply 13 known multiplicative anchors, not select from them: measure horizontal and vertical separation.
a=np.arange(308).reshape(14,22)[3:7,3:-3].ravel();b=a+88;mask=h[b]==14*h[a]%29
print('geometric anchors',mask.sum(),'same physical page',int(np.sum((R[a,1]==R[b,1])&mask)))
for nm,f in [('horizontal distance',abs(x[b]-x[a])),('vertical distance',abs(y[b]-y[a])),('horizontal reflection error',abs(x[b]+x[a]-2400)/2)]:
 print(nm,'anchor median',np.median(f[mask]),'other median',np.median(f[~mask]));
 obs0=np.median(f[mask]); vv=np.array([np.median(f[rng.choice(len(f),mask.sum(),replace=False)]) for _ in range(10000)]); print('lower-tail',np.mean(vv<=obs0))
# Scan all eligible mirror centres at same axis tolerance, without optimizing the axis.
scan=[]
for cc in range(24,len(h)-24):
 ll=cc-k;rr=cc+k; same=R[ll,1]==R[rr,1]; err=abs(x[ll]+x[rr]-2400)/2
 scan.append((cc,int((same&(err<=width/2)).sum())))
print('axis scan centres >=13',sum(v>=13 for _,v in scan),'of',len(scan),'top',sorted(scan,key=lambda a:-a[1])[:8]);print('centre 211 physical page/line/column',R[211,1:4].astype(int).tolist())
# Export geometry, not the underlying rune sequence.
with open(base/'hollow_physical_coordinates.csv','w') as f:
 w=csv.writer(f); w.writerow('address page line column left top width height box_x box_y ink_x ink_y nominal_line_y gap_after'.split()); w.writerows([r[:4]+r[5:] for r in rows])
