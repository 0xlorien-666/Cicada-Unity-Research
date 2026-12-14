import numpy as np, sympy as s
exec(open('/mnt/data/hollow_backward.py').read().split('# 128 hex chars')[0])
cy=np.array([pow(27,i,29) for i in range(28)]); lg=np.full(29,-1); lg[cy]=np.arange(28)
z=core[::-1]; pre=z[:7]; b=z[7:]; e=lg[z]; print('prefix e,g,t',lg[pre],lg[pre]%7,lg[pre]%4); print('remaining 121 sum',gp[b].sum(),b.sum(),'factor',s.factorint(int(gp[b].sum())))
# CRT is a true product decomposition; test dependence vs mixed radix and spatial structure.
def mi(e,crt):
 g=e%7;t=e%4 if crt else e//7; c=np.eye(28,dtype=int)[7*t+g].sum(1).reshape(-1,4,7);p=c/c.sum((1,2),keepdims=True);q=p.sum(1,keepdims=True)*p.sum(2,keepdims=True);return (p*np.log2(np.maximum(p,1e-20)/np.maximum(q,1e-20))).sum((1,2))
print('MI mixed, CRT',mi(e[None],False),mi(e[None],True))
# Spatial test on 11x11 payload, 8x16 whole and 1D lag 1..16, fixed generator and both +/-1; also CRT components as secondary tests.
labels=[]; pairs=[]
for name,ix in [('8x16',np.arange(128).reshape(8,16)),('11x11',np.arange(7,128).reshape(11,11))]:
 for dr,dc in [(0,1),(1,0),(1,1),(1,-1),(0,2),(2,0),(0,4),(4,0)]:
  r,c=np.indices(ix.shape); valid=(r+dr<ix.shape[0])&(c+dc>=0)&(c+dc<ix.shape[1]);i=ix[r[valid],c[valid]];j=ix[r[valid]+dr,c[valid]+dc];pairs.append((i,j));labels.append((name,dr,dc))
 for name2,j in [('H reflection',ix[:,::-1]),('V reflection',ix[::-1,:]),('180',ix[::-1,::-1])]:
  i=ix.ravel();j=j.ravel();keep=i<j;pairs.append((i[keep],j[keep]));labels.append((name,name2))
for lag in range(1,17):pairs.append((np.arange(128-lag),np.arange(lag,128)));labels.append(('linear lag',lag))
# 4 metrics: forward/inverse, same orbit, same CRT state. count and calibration for family-wise max.
def spatial(e):
 out=[]
 for i,j in pairs:
  d=(e[:,i]-e[:,j])%28;out.append(np.column_stack([(d==1).sum(1),(d==27).sum(1),(d%7==0).sum(1),(d%4==0).sum(1)]))
 return np.stack(out,1)
obs=spatial(e[None])[0]; rng=np.random.default_rng(1128);N=20000;null=[]
for _ in range(N//500):
 q=np.tile(e,(500,1));q[:,7:]=rng.permuted(q[:,7:],axis=1);null.append(spatial(q))
null=np.concatenate(null);mu=null[:4000].mean(0);sd=null[:4000].std(0);zs=(obs-mu)/np.maximum(sd,1e-9);ns=(null[4000:]-mu)/np.maximum(sd,1e-9); top=np.argsort(zs.ravel())[-10:][::-1]; names=['+1','-1','same orbit','same CRT state'];
for i in top:
 r,c=np.unravel_index(i,zs.shape);print('spatial',labels[r],names[c],obs[r,c],len(pairs[r][0]),round(zs[r,c],3),'local',(1+(null[4000:,r,c]>=obs[r,c]).sum())/16001)
print('spatial global p',(1+(ns.max((1,2))>=zs.max()).sum())/16001)
# Disjoint header, payload and page 56 hash: 2-bit streams 256 bits each, use actual concatenation instead of comparing nibbles. Test hash Hamming distance in direct/interleaved/reverse orientations, and group stream base7 parity reductions. No keys optimized.
hx='36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4'; hb=np.unpackbits(np.frombuffer(bytes.fromhex(hx),dtype=np.uint8)); print('hashbits',len(hb))
labels2=[]
def hashmodels(e,lab=False):
 out=[];g=e%7
 for mode,t in [('CRT',e%4),('mixed',e//7)]:
  for groupmode,u in [('g mod4',g%4),('g div2',g//2)]:
   for rev in [False,True]:
    a=t[:,::-1] if rev else t;b=u[:,::-1] if rev else u
    for style,vals in [('concat',np.concatenate([a,b],1)),('concat swap',np.concatenate([b,a],1)),('interleave',np.stack([a,b],2).reshape(-1,256)),('interleave swap',np.stack([b,a],2).reshape(-1,256))]:
     bits=np.stack([vals//2,vals%2],2).reshape(-1,512);out.append((bits==hb).sum(1));
     if lab:labels2.append((mode,groupmode,rev,style))
 return np.stack(out,1)
o=hashmodels(e[None],True)[0];ct=0
for _ in range(N//500):
 q=np.tile(e,(500,1));q[:,7:]=rng.permuted(q[:,7:],axis=1);ct+=(hashmodels(q).max(1)>=o.max()).sum()
print('hash best',labels2[o.argmax()],o.max(),'of512','null max',ct,N)
# actual two-page control: compare positional F structure across backwards pages, no broad target fishing.
for name,vv in [('An End cipher',x),('An End decoded',dec),('Parable',y),('Hollow core',z)]:
 ee=lg[vv]; valid=(ee[:-1]>=0)&(ee[1:]>=0);d=(ee[:-1]-ee[1:])%28;print('control',name,'valid',valid.sum(),'forward',sum(valid&(d==1)),'inverse',sum(valid&(d==27)))
# MI null under same full-page selection as prior, CRT and mixed both. For CRT changing primitive generator just permutes rows and columns.
groups=[np.flatnonzero((a!=0)&(np.arange(308)<232)),np.flatnonzero((a!=0)&(np.arange(308)>=232))]; ct=np.zeros(2,int); n=20000;ob=np.array([mi(e[None],False)[0],mi(e[None],True)[0]]);
for _ in range(n//500):
 q=np.tile(a,(500,1));
 for ix in groups:q[:,ix]=rng.permuted(q[:,ix],axis=1)
 ee=lg[q[:,ids]];ct+=np.array([(mi(ee,False)<=ob[0]+1e-12).sum(),(mi(ee,True)<=ob[1]+1e-12).sum()])
print('MI low tail mixed CRT',ct,n)
# Wing checksum diagonal test, conditional on fixed 121-rune inventory.
q=gp[b].reshape(11,11);print('11x11 center index GP',b.reshape(11,11)[5,5],q[5,5]);print('diags',np.trace(q),np.trace(q[:,::-1]));targets=np.array([1109,9227,587,1637,2203,2029,3571]);print('targets',targets)
def wingstats(m):
 q=m.reshape(-1,11,11);d=np.stack([np.trace(q,axis1=1,axis2=2),np.trace(q[:,:,::-1],axis1=1,axis2=2)],axis=1);l=np.concatenate([q.sum(1),q.sum(2),d],1);return np.column_stack([d[:,0]==587,(d==587).any(1),np.isin(l,targets).any(1),np.isin(l,targets).sum(1)])
ob=wingstats(gp[b][None])[0];print('wing diagonal obs',ob);rng=np.random.default_rng(587);N=50000;cnt=np.zeros(4,int)
for _ in range(N//500):
 m=rng.permuted(np.tile(gp[b],(500,1)),axis=1);cnt+=(wingstats(m)>=ob).sum(0)
print('wing diagonal null',cnt,N)
# Prime sums of random selections from page 54.
rng=np.random.default_rng(6359);q=a[:232];q=q[q!=0];N=50000;hit=both=exact=0;valid=np.zeros(109*121+1,bool);valid[list(s.primerange(2,len(valid)))]=True;validi=np.zeros(28*121+1,bool);validi[list(s.primerange(2,len(validi)))]=True
for _ in range(N//500):
 m=rng.permuted(np.tile(q,(500,1)),axis=1)[:,:121];gg=gp[m].sum(1);ii=m.sum(1);hit+=valid[gg].sum();both+=(valid[gg]&validi[ii]).sum();exact+=(gg==6359).sum()
print('prime selection tails',hit,both,exact,N)
