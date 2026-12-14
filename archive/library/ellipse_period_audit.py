import numpy as np
from scipy.special import ellipk,ellipe,ellipkinc,ellipeinc
from fractions import Fraction
from itertools import combinations
from scipy.optimize import brentq
p=np.array([[1296.931,2866.789],[1527.153,2936.153],[796.941,3105.773],[1479.265,3127.5],[992.5,3166.637]])
def fit(p):
 u=(p-p.mean(0))/400;x,y=u.T
 _,_,vt=np.linalg.svd(np.c_[x*x,x*y,y*y,x,y,np.ones(5)]);a,b,c,d,e,f=vt[-1];Q=np.array([[a,b/2],[b/2,c]]);l=np.array([d,e]);c=-np.linalg.solve(Q,l)/2;k=-(c@Q@c+l@c+f);M=Q/k/400**2
 v,V=np.linalg.eigh(M);assert min(v)>0; a,b=1/np.sqrt(v);v0=V[:,0];v0*=np.sign(v0[0]);R=np.stack([v0,[-v0[1],v0[0]]],axis=1);return p.mean(0)+400*c,a,b,R
c,a,b,R=fit(p);m=1-(b/a)**2;K=ellipk(m);Kp=ellipk(1-m);E=ellipe(m);C=4*a*E;j=256*(1-m+m*m)**3/(m*m*(1-m)**2)
print('center',c,'a,b',a,b,'tilt deg',np.degrees(np.arctan2(R[1,0],R[0,0])))
print('m',m,'ecc',np.sqrt(m),'K',K,'Kp',Kp,'E',E,'perimeter',C,'tau imaginary',Kp/K,'nome',np.exp(-np.pi*Kp/K),'j',j)
# measure phase from positive major axis. angle theta uses x=a cos theta,y=b sin theta.
# First-kind coordinate along the same curve with differential dtheta/sqrt(1-m*cos(theta)^2).
def coords(theta,m):
 K=ellipk(m);E=ellipe(m)
 return np.array([theta/(2*np.pi),(ellipeinc(theta-np.pi/2,m)+E)/(4*E),(ellipkinc(theta-np.pi/2,m)+K)/(4*K)])%1
print('dot phases angular ellipse param, arc, elliptic period')
q=(p-c)@R; th=np.arctan2(q[:,1]/b,q[:,0]/a)%(2*np.pi)
for n,t in enumerate(th): print(n+1,*coords(t,m))
print('intersection positions on original ellipse (12 incidences)')
# Four ellipses equal radial form intersection angles bisect their axes or perpendicular bisector.
for d in [45,90,135]:
 for phi in [d/2,d/2+90,d/2+180,d/2+270]:
  f=np.radians(phi);t=np.arctan2(a*np.sin(f),b*np.cos(f))%(2*np.pi);v=coords(t,m)
  print('pair angle',d,'polar',phi,'phase',np.round(v,8),'period*29',round(v[2]*29,6),'arc*29',round(v[1]*29,6))
# The two first-quadrant interior angles 22.5,45,67.5 suffice (reflections generate rest).
def phases(m):
 ratio=1/np.sqrt(1-m);t=np.arctan(ratio*np.tan(np.radians([22.5,45,67.5]))); return coords(t,m)
print('first quadrant phases',phases(m))
print('grid rms phase residuals (in units of grid steps), 3 independent offsets')
for n in [8,12,16,24,25,27,28,29,32,44,55,64,128]:
 u=phases(m)*n;err=np.sqrt(np.mean((u-np.round(u))**2,axis=1));print(n,err)
# Fixed grid 29, compare to nearby ellipse shapes rather than arbitrary choice of units. Scan uniformly in log axis ratio [1,5].
N=200000;r=np.exp(np.linspace(0,np.log(5),N));mm=1-r**-2;t=np.arctan(r[:,None]*np.tan(np.radians([22.5,45,67.5])));kv=ellipk(mm);ev=ellipe(mm);arc=(ellipeinc(t-np.pi/2,mm[:,None])+ev[:,None])/(4*ev[:,None]);period=(ellipkinc(t-np.pi/2,mm[:,None])+kv[:,None])/(4*kv[:,None]);ang=t/(2*np.pi);ph=np.stack([ang,arc,period],axis=1);u=ph*29;err=np.sqrt(np.mean((u-np.round(u))**2,axis=2));v=phases(m)*29;obs=np.sqrt(np.mean((v-np.round(v))**2,axis=1)); print('grid29 residual observed',obs,'fraction shapes at least as close',np.mean(err<=obs,axis=0))
# perturb dot centers independently with 0.5px Gaussian sd; sensitivity not confidence interval
rng=np.random.default_rng(3301);vals=[]
for _ in range(2000):
 try:
  _,aa,bb,_=fit(p+rng.normal(0,.5,p.shape));mm=1-(bb/aa)**2;kk=ellipk(mm);kp=ellipk(1-mm);vals.append([4*aa*ellipe(mm),kp/kk,256*(1-mm+mm*mm)**3/(mm*mm*(1-mm)**2)])
 except Exception:pass
print('0.5px perturbation 2.5/50/97.5 percentiles',np.percentile(vals,[2.5,50,97.5],axis=0))
print('full intersection grid tests and five dots')
polar=np.radians(np.array([22.5,112.5,202.5,292.5,45,135,225,315,67.5,157.5,247.5,337.5]));t=np.arctan2(a*np.sin(polar),b*np.cos(polar))%(2*np.pi); v=coords(t,m);d=coords(th,m)
for n in [24,28,29,32,64]:
 print('n',n,'intersection',np.sqrt(np.mean((v*n-np.round(v*n))**2,axis=1)),'dots',np.sqrt(np.mean((d*n-np.round(d*n))**2,axis=1)))
print('rational approximations m and tau',[(lim,str(Fraction(m).limit_denominator(lim)),str(Fraction(Kp/K).limit_denominator(lim))) for lim in [8,13,19,29,64,128]])
print('m minus 25/29',m-25/29,'axis ratio at exact m',np.sqrt(29)/2)
