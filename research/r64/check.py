exec(open('r64/logo.py').read().split('for im in [old')[0])
from scipy.ndimage import binary_closing,binary_fill_holes,gaussian_filter
t=np.asarray(old.resize((1200,729),Image.Resampling.BILINEAR),float)
for im,x,y in [(a,602,2515),(b,668,2582)]:
 z=np.asarray(im.crop((x,y,x+1200,y+729)),float)
 for name,sl in [('all',np.s_[:,:]),('ink box',np.s_[180:610,15:1180]),('left hind',np.s_[390:510,210:490]),('right hind',np.s_[390:510,720:960])]:
  m=t[sl];n=z[sl];u=m<128;w=n<128
  print(x,name,round(cc(m,n),6),'IoU',round((u&w).sum()/(u|w).sum(),6),'MAE',round(abs(m-n).mean(),3))
 # compare archived background noise away from wing strokes, source-specific
 mask=gaussian_filter((t<180).astype(float),9)<.0001
 mask[:180]=False;mask[610:]=False;mask[:,:20]=False;mask[:,1160:]=False
 print('blank correlation',mask.sum(),cc(t[mask],z[mask]),t[mask].std(),z[mask].std())
def read(p,box):return 255.-np.asarray(get(f'r56/p{p}.jpg').crop(box),float)
u=read(32,(600,2050,1800,3250));v=read(55,(600,1350,1800,2550))
def reduce(a):return a.reshape(300,4,300,4).mean((1,3))
def diff(a):return a[:200,150:]-a[:200,149::-1]
for th in [15,30]:
 w=gaussian_filter(reduce(binary_fill_holes(binary_closing(v>th,iterations=3))),35/4)
 d,e=diff(reduce(u)),diff(w)
 print('tree',th,'asymmetry',cc(d,e),'rank/200',sum(cc(d,np.roll(e,i,0))>=cc(d,e) for i in range(200)))
 def patch(a):return a.reshape(20,10,15,10).mean((1,3)).ravel()
 j=np.argsort(-abs(patch(e)))
 for n in [30,60,120]:print(n,np.sum((patch(d)*patch(e))[j[:n]]>0))
