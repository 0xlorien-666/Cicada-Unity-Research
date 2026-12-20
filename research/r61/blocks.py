# exploratory follow-up: average 20x20 native pixel patches, choose by p26 only
exec(open('r61/wing.py').read().split('for sigma in')[0])
u=gaussian_filter(q,4);v=gaussian_filter(p,4)
def avg(z):return z[:,:100].reshape(24,5,20,5).mean((1,3))
def diff(s):
 X=528+s*D
 return map_coordinates(v,[220+(Y-300)/1.6,312+(X+4-528)/1.6],order=1),u[Y,X]
a,b=diff(1);c,d=diff(-1)
for x,y in [(avg(a-c),avg(b-d)),(avg(residual(a,c)),avg(residual(b,d)))]:
 for n in [24,48,96]:
  idx=np.argsort(abs(x).ravel())[-n:]
  counts=np.array([np.sum((x.ravel()[idx]*np.roll(y,i,0).ravel()[idx])>0) for i in range(24)])
  print(n,counts[0],max(counts[1:]),np.median(counts[1:]))
