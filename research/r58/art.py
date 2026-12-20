from PIL import Image
import numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree
def get(p,box):return 255.-np.array(Image.open(f'r{57 if p==26 else 56}/p{p}.jpg').convert('L').crop(box),float)
A=get(57,(690,1970,1750,3170));B=get(26,(0,1100,590,1790))
def dots(t):
 l,n=nd.label(A>t,np.ones((3,3)));s=np.bincount(l.ravel());idx=np.where((s>=2)&(s<=100))[0];y,x=np.array(nd.center_of_mass(A,l,idx)).T
 q=(abs(x-528)>60)&(y>=60)&(y<540)&(x>60)&(x<1000)
 return y[q],x[q],s[idx][q]
for t in [100,127,155]:
 y,x,s=dots(t);print('threshold',t,'components',len(y),'area quartiles',np.percentile(s,[25,50,75]),'nearest',np.percentile(cKDTree(np.c_[y,x]).query(np.c_[y,x],k=2)[0][:,1],[10,50,90]))
 for blur in [0,4]:
  src=nd.gaussian_filter(B,blur)
  def sample(y,x):return nd.map_coordinates(src,[(y-300)/1.6+220,(x+4-528)/1.6+312],order=1)
  base=sample(y,x)
  for radius in [8,16,32]:
   ring=np.array([sample(y+radius*np.sin(a),x+radius*np.cos(a)) for a in np.arange(8)*np.pi/4])
   print('blur radius',blur,radius,'center mean, ring mean, center beats all, ties, pair win+half ties',round(base.mean(),2),round(ring.mean(),2),sum(base>ring.max(0)),sum(base==ring.max(0)),round(((base>ring)+.5*(base==ring)).mean(),3))
print('pixel values',len(np.unique(A)),np.percentile(A[A>0],[0,25,50,75,100]))
for axis in [0,1]:
 d=np.diff((A>127).astype(int),axis=axis)
 print('edge phase mod8',np.bincount((np.where(d)[axis]+1)%8))
def crop(z,t):
 y,x=np.where(z>t);print('bounds',x.min(),x.max(),y.min(),y.max(),z.shape);return z[y.min():y.max()+1,x.min():x.max()+1]
def norm(z):return nd.gaussian_filter(np.array(Image.fromarray(z.astype('f')).resize((300,300))),2)
target=norm(crop(A,127))
for p,z in [(2,get(2,(750,2500,1800,2900))),(14,get(14,(960,2020,1880,2680))),(55,get(55,(660,2750,1860,3210))),(26,B)]:
 m=norm(crop(z,25 if p==26 else 127))
 print('correlation',p,[round(float(np.corrcoef(target.ravel(),np.rot90(w,k).ravel())[0,1]),4) for w in (m,m[:,::-1]) for k in range(4)])
for limits in [(1,100),(2,100),(3,100),(2,200),(1,1e6)]:
 l,n=nd.label(A>127,np.ones((3,3)));s=np.bincount(l.ravel());idx=np.where((s>=limits[0])&(s<=limits[1]))[0];idx=idx[idx>0];y,x=np.array(nd.center_of_mass(A,l,idx)).T
 print('areas',limits,'all',len(y),'ROI',sum((abs(x-528)>60)&(y>=60)&(y<540)&(x>60)&(x<1000)))
for axis in [0,1]:
 e=np.unique(np.where(np.diff((A>127).astype(int),axis=axis))[axis]+1)
 print('edges',axis,len(e),e[:25])
 train=e[::2];hold=e[1::2]
 periods=np.arange(4,4.5,.00001)
 strength=np.exp(2j*np.pi*train[:,None]/periods).mean(0)
 k=abs(strength).argmax();step=periods[k];phase=np.angle(strength[k])*step/(2*np.pi)
 residual=lambda z:np.abs(z-(np.round((z-phase)/step)*step+phase))
 print('pitch,phase',step,phase,'holdout',len(hold),np.percentile(residual(hold),[50,95,100]),'within .51',sum(residual(hold)<=.51))
axes=[]
for axis in [0,1]:
 e=np.unique(np.where(np.diff((A>127).astype(int),axis=axis))[axis]+1)
 k=np.rint((e-e[0])/4.165)
 i,j=np.triu_indices(len(e),1)
 lo=((e[j]-e[i]-1)/(k[j]-k[i])).max();hi=((e[j]-e[i]+1)/(k[j]-k[i])).min()
 step=(lo+hi)/2;res=e-k*step;start=(res.min()+res.max())/2
 edges=np.rint(start+step*np.arange(int(k[-1])+1)).astype(int)
 print('full grid',axis,lo,hi,'missing edges',len(set(e)-set(edges)),'n cells',len(edges)-1)
 axes.append(edges)
Y,X=axes
M=A[np.ix_(Y[:-1],X[:-1])]>127
repro=M.repeat(np.diff(Y),axis=0).repeat(np.diff(X),axis=1)
print('black cells',M.sum(),'binary mismatch',np.sum(repro!=(A[Y[0]:Y[-1],X[0]:X[-1]]>127)))
y,x=np.meshgrid((Y[1:]+Y[:-1]-1)/2,(X[1:]+X[:-1]-1)/2,indexing='ij')
q=(abs(x-528)>60)&(y>=60)&(y<540)&(x>60)&(x<1000)
Z=nd.map_coordinates(B,[(y-300)/1.6+220,(x+4-528)/1.6+312],order=1)
for lo,hi in [(0,2),(2,10),(10,30),(30,256)]:
 sel=q&(Z>=lo)&(Z<hi);print('tone',lo,hi,sel.sum(),M[sel].sum(),round(M[sel].mean(),4))
for t in [60,100,127,155,200]:
 print('threshold',t,'all differing pixels',np.sum((A>t)!=(A>127)),'outside',np.sum(A>t)-np.sum(A[Y[0]:Y[-1],X[0]:X[-1]]>t))
print('pitch spacings',[(int(np.sum(np.diff(z)==4)),int(np.sum(np.diff(z)==5))) for z in axes])
print('bounds',X[0]+690,X[-1]+690,Y[0]+1970,Y[-1]+1970)
