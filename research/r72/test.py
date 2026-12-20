exec(open('r57/study.py').read().split('for t in [15,30]')[0])
V=reduce(b)
print('max',a.max(),b.max(),'energy',a.sum(),b.sum())
def stats(y,p):
 return np.round([cc(y,p),1-((p-y)**2).sum()/((y-y.mean())**2).sum(),np.sqrt(np.mean((p-y)**2))],4)
print('cc R2 rmse')
for train,test in [(X<135,X>=165),(X>=165,X<135),(Y<185,(Y>=215)&(X>=85)&(X<215))]:
 tr=train&(Y<200)
 te=test if np.any(test[0])==False else test&(Y<200)
 print('training and test',tr.sum(),te.sum())
 for key,v in [('dot fixed',reduce(.4396*a*(1-a/255))),('linear',U),('edge',reduce(a*(1-a/255))),('gradient',np.hypot(*np.gradient(U)))]:
  gain=1 if key=='dot fixed' else (v[tr]*V[tr]).sum()/(v[tr]**2).sum()
  print(key,round(gain,4),stats(V[te],v[te]*gain))
for t in [15,30]:
 fill=nd.binary_fill_holes(nd.binary_closing(b>t,iterations=3))
 print('fill',t,fill.sum())
 for kind,m in [('edges',b>t),('fill',fill)]:
  s=nd.gaussian_filter(reduce(m)*255,35/4)
  for flip in [False,True]:
   x=s[:,::-1] if flip else s
   tr=Y<185
   te=(Y>=215)&(X>=85)&(X<215)
   gain,off=np.polyfit(x[tr],U[tr],1);p=gain*x+off
   print(kind,flip,'trunk',stats(U[te],p[te]),'gain',round(gain,3),'peak',p[te].max().round(1),U[te].max())
print('trunk rows: y, p32 50% bounds, p55 outer bounds and peak, p32 peak')
for i in range(800,1110,20):
 r=a[i,300:900];s=b[i,300:900]
 def rng(r,t):
  xx=np.where(r>t)[0]+900
  return (int(xx.min()),int(xx.max())) if xx.size else ()
 print(i,rng(r,r.max()/2),rng(s,15),s.max(),r.max())
