exec(open("r70/test.py").read().split("for p in [40")[0])
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares
a=get(55)
def extract(x,y):
 Y,X=np.mgrid[int(y)-21:int(y)+22,int(x)-21:int(x)+22]
 L=a[Y,X];R=a[Y,2399-X]; d=np.hypot(X-x,Y-y)
 mask=d<17
 R[d>17]=0
 rad=np.sqrt(((R>=128).sum())/np.pi)
 u=R/255;g=np.hypot(*np.gradient(R))
 s=dist(u>=.5)-dist(u<.5)
 return L[mask],dict(blank=np.zeros_like(R)[mask],tone=R[mask],edge=(R*(1-u))[mask],gradient=g[mask],circle=(d-rad)[mask],outline=(s-.5*np.sign(s))[mask],u=u[mask])
def calc(p,z,k):
 x=z[k]
 if k in ['circle','outline']:return p[0]*np.exp(-.5*((x-p[1])/p[2])**2)
 return p[0]*x
A=extract(395.5,1476.5);B=extract(379.5,1540.)
for tr,te in [(A,B),(B,A)]:
 for k in ['blank','tone','circle','outline','edge','gradient']:
  p=least_squares(lambda p:calc(p,tr[1],k)-tr[0],[20,0,1.5] if k in ['circle','outline'] else [.4]).x
  t=calc(p,te[1],k);y=te[0]
  print(k,p.round(4),'rmse %.3f r2 %.4f'%(np.mean((t-y)**2)**.5,1-((t-y)**2).sum()/((y-y.mean())**2).sum()))
for i in [A,B]:
 L,z=i
 print('observed total %.1f predicted raw removal %.1f'%(L.sum(),z['edge'].sum()))
for x,y in [(366.5,1497.5),(424.5,1498.5),(419.5,1534.)]:
 L,z=extract(x,y)
 print('filled',x,y,'corr',np.corrcoef(L,z['tone'])[0,1],'mean error',np.mean(abs(L-z['tone'])))
tree=a[1400:2500,600:1800]
print('tree peak',tree.max(),'tree percentiles',np.percentile(tree[tree>10],[25,50,75,90,99]))
