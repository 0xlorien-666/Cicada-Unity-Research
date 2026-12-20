exec(open('r66/verify.py').read().split('for x in range(0,230')[0])
exec(open('r60/copies.py').read().split('for i,u')[0])
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize
Y,X=np.indices(m.shape)
y0=220+(59+2-300)/1.6;x0=312+(52+2-524)/1.6
print(y0,x0)
for v in [a,b,c,d]:
 yy,xx=np.where(v>40);print(yy.min(),yy.max(),xx.min(),xx.max(),v.max())
u=map_coordinates(a,[y0+Y*2.604,x0+X*2.604],order=1)
for l,h in zip([0,1,3,6,12,24,48,96,150],[1,3,6,12,24,48,96,150,256]):
 k=(u>=l)&(u<h);print(l,k.sum(),m[k].sum(),round(255*m[k].mean(),1),np.percentile(z[k&m],[10,50,90]) if (k&m).any() else '')
src=p[1100:1900,:590]
def stats(k,pred):
 t=(m&pred&k).sum();f=(~m&pred&k).sum();n=(m&~pred&k).sum()
 return (int(t),int(f),int(n),round(2*t/(2*t+f+n),5))
def sample(par,y,x,S):
 dy,dx,sy,sx,g,h=par
 return map_coordinates(S,[y0+dy+y*(2.604+sy/100),x0+dx+x*(2.604+sx/100)],order=1)*g+h
def fit(train,S):
 y,x=np.where(train);sign=1-2*m[train].astype(float);w=z[train]+.5
 def err(par):
  delta=sign*(sample(par,y,x,S)-w)
  return np.logaddexp(delta/3,0).sum()
 res=minimize(err,np.array([0,0,0,0,1,0]),method='L-BFGS-B',bounds=[(-4,4)]*4+[(.5,1.5),(-4,4)])
 return res.x
L=X<115;top=Y<130
for train in [L,L&top]:
 par=fit(train,src)
 print('fit',par)
 t=sample(par,Y,X,src)
 for k in [L,~L,~L&top,~L&~top,m|~m]:
  print(stats(k,t>z+.5))
 for j in [1,-1,5]:
  print('control',j,stats(~L&top,t>np.roll(z,j,1)+.5))
 for j in range(0,262,20):print('band',j,stats((Y>=j)&(Y<j+20),t>z+.5))
