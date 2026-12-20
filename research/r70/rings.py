exec(open('r70/test.py').read().split('for p in [40')[0])
a=get(55)
for x,y in [(395.5,1476.5),(379.5,1540.)]:
 Y,X=np.mgrid[int(y)-17:int(y)+18,int(x)-17:int(x)+18]
 d=np.hypot(X-x,Y-y)
 L=a[Y,X];R=a[Y,2399-X]
 mask=(R>=128)&(d<17)
 rim=abs(dist(mask)-dist(~mask))<=2
 theta=(np.arctan2(Y-y,X-x)+np.pi)*12/(2*np.pi)
 sect=np.floor(theta).astype(int)%12
 print('centres',x,y)
 for t in [5,10,15]:
  print('sectors with pixel above',t,np.unique(sect[(L>t)&rim]).size,'of 12')
 print('sector maxima',[int(L[rim&(sect==i)].max()) for i in range(12)])
 print('within radius 17, >10 on rim vs total',(rim&(L>10)).sum(),((d<17)&(L>10)).sum())
 def score(dx,dy):return np.minimum(a[Y+dy,X+dx],45)[rim].mean()
 s=sorted([(score(i,j),i,j) for i in range(-5,6) for j in range(-5,6)],reverse=True)
 print('best',s[:3],'actual',score(0,0),'rank',1+sum(v>score(0,0) for v,i,j in s))
