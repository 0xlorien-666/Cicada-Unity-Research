import numpy as np,zipfile,json
from sympy import primerange
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array(list(primerange(2,110)))
j=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/015_hollow/section.json')))); h=np.array([A.index(c) for p in j['pages'] for c in p['text'] if c in A]); assert len(h)==308
print('Hollow total length',len(h))
def half(v):
 v=np.array(v,float); a=(v[:-1]+v[1:])/2; c=np.r_[0,np.cumsum(a)]; target=c[-1]/2;i=np.searchsorted(c,target,side='right')-1; i=min(i,len(v)-2); q=target-c[i]; slope=v[i+1]-v[i]; t=2*q/(v[i]+np.sqrt(v[i]**2+2*slope*q)) if q else 0
 return c[-1],i+t
for name,raw in [('full',h),('body',h[9:]),('p54',h[:232]),('p55',h[232:])]:
 print(name, 'GP',half(gp[raw]),'index',half(raw),'geometric midpoint',(len(raw)-1)/2,'ends',raw[[0,-1]])
# Closed perimeter trapezoid integral = sum exactly, test open six ring
r,c=np.indices((14,22)); d=np.minimum.reduce([r,13-r,c,21-c]).ravel()
for k in range(7):
 y=k; x=k; yy=13-k; xx=21-k; ids=[y*22+i for i in range(x,xx+1)]+[i*22+xx for i in range(y+1,yy+1)]+[yy*22+i for i in range(xx-1,x-1,-1)]+[i*22+x for i in range(yy-1,y,-1)]
 v=gp[h[ids]]; a=(v+np.roll(v,-1))/2; print('ring',k+1,'closed area',a.sum(),'raw sum',v.sum())
# Fixed 64 interior pairs, calculate trapezoid mean and differences modulo29 horizontally within each half; compare +/-2 slope in the two coordinates. Also direct midpoint values against 0, prime-residue eligibility.
grid=h.reshape(14,22)[3:11,3:19]; u,v=grid[:4],grid[4:]; assert u.shape==(4,16)
# forward relation v=14*u, for pairs of neighboring columns
# zero-key candidate: means must be prime residues; test on actual pair averages, difference, GP residue, no selection

def scores(b):
 g=b.reshape(-1,14,22)[:,3:11,3:19]; u=g[:,:4];v=g[:,4:];
 m=(u[:,:,1:]+u[:,:,:-1])*15%29;n=(v[:,:,1:]+v[:,:,:-1])*15%29
 du=np.diff(u,axis=2)%29;dv=np.diff(v,axis=2)%29
 prior=(v==14*u%29); old=prior[:,:,1:]&prior[:,:,:-1]
 return np.stack([(prior).sum((1,2)),(n==14*m%29).sum((1,2)),(dv==14*du%29).sum((1,2)),((n==14*m%29)&~old).sum((1,2)),((dv==14*du%29)&~old).sum((1,2)),np.isin((u+v)*15%29,gp%29).sum((1,2))],axis=1)
obs=scores(h[None])[0];print('fixed metrics raw, mean, diff, novel mean, novel diff, pair midpoint compatible',obs)
# preserve original matches exactly by shuffling nonmatched v positions within rows, excluding page crossing and F; hold u fixed. Also original ring and page shuffle for unconditional comparison
rng=np.random.default_rng(601); B=20000; chunks=[];fix=[]
for _ in range(B//1000):
 b=np.tile(h,(1000,1))
 for p in [np.arange(232),np.arange(232,308)]:
  for ring in range(7):
   ids=p[(d[p]==ring)&(h[p]!=0)]; b[:,ids]=rng.permuted(b[:,ids],axis=1)
 chunks.append(scores(b))
 b=np.tile(h,(1000,1)); ids=np.arange(308).reshape(14,22)[7:11,3:19].ravel(); good=(v==14*u%29).ravel()
 for p in [ids[ids<232],ids[ids>=232]]:
  ids2=np.intersect1d(p,ids[~good]); ids2=ids2[h[ids2]!=0]; b[:,ids2]=rng.permuted(b[:,ids2],axis=1)
 fix.append(scores(b))
for name,vals in [('ring/page preserve',np.concatenate(chunks)),('freeze matched lower cells',np.concatenate(fix))]:
 if name.startswith('freeze'): vals=vals[vals[:,0]==obs[0]]
 print(name,'N',len(vals),'means',vals.mean(0),'exceed', (vals>=obs).sum(0))
# How exceptional is the weighted midpoint displacement, conditional on page inventories?
for name,raw in [('full',h),('body',h[9:]),('p54',h[:232]),('p55',h[232:])]:
 o=half(gp[raw])[1]; center=(len(raw)-1)/2; b=np.tile(raw,(B,1)); offset=9 if name=='body' else (232 if name=='p55' else 0)
 for page in [0,1]:
  ids=np.flatnonzero(((np.arange(len(raw))+offset>=232)==bool(page))&(raw!=0));b[:,ids]=rng.permuted(b[:,ids],axis=1)
 v=gp[b];c=np.c_[np.zeros(B),np.cumsum((v[:,:-1]+v[:,1:])/2,axis=1)];q=c[:,-1]/2;i=(c<=q[:,None]).sum(1)-1;rr=np.arange(B);a=v[rr,i];s=v[rr,i+1]-a; q=q-c[rr,i]; t=2*q/(a+np.sqrt(a*a+2*s*q));mid=i+t
 print('weighted midpoint',name,'observed',o,'null mean',mid.mean(),'abs distance from null mean tail',np.mean(abs(mid-mid.mean())>=abs(o-mid.mean())))
