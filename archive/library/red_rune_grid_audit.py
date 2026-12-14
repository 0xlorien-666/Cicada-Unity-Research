from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
# Large initial positions verified against contact sheets, selecting by first rune in marked heading.
entries=[(1,1,'ᚱ'),(1,2,'ᚢ'),(1,3,'ᛒ'),(1,5,'ᚹ'),(1,8,'ᚹ'),(1,9,'ᚦ'),(1,12,'ᛋ'),(1,12,'ᚪ'),(1,13,'ᚪ'),(1,15,'ᚪ'),(2,0,'ᛋ'),(2,3,'ᛚ'),(2,3,'ᛈ'),(2,6,'ᚪ'),(2,8,'ᛉ'),(2,15,'ᛚ'),(2,23,'ᚢ'),(2,27,'ᛗ'),(2,33,'ᛞ'),(2,33,'ᛝ'),(2,39,'ᛡ'),(2,40,'ᚠ'),(2,54,'ᚪ'),(2,56,'ᚫ'),(2,57,'ᛈ')]
P={}; n=0
for i in range(18):
 for (p,t,r),(_,u,v) in zip(page_arrays(i),page_arrays(i,i in solved)):
  if i<7:n+=1; k=(1,n)
  else:k=(2,p['number'])
  P[k]=(i,t,r,u,v)
rows=[]
for b,p,c in entries:
 i,t,r,u,v=P[b,p]
 mm=[m for m in re.finditer(r'<[^>]*>',t) if len(seq(m.group())) and a[seq(m.group())[0]]==c]; assert len(mm)==1,(b,p,c,mm)
 m=mm[0]; pos=len(seq(t[:m.start()])); h=seq(m.group()); zc=a.index(c); v0=int(v[pos]); print('PAGE',b,p,'section',i,'rune',c,'prime',gp[zc],'idx',zc+1,'position',pos+1,'heading_n',len(h),'heading_sum',gp[h].sum(),'page_n',len(r),'page_sum',gp[r].sum(),'occ',sum(r==zc),'decoded',a[v0] if i in solved else '-', 'decodedprime',gp[v0] if i in solved else '-')
 rows.append((b,p,zc,pos,len(h),int(gp[h].sum()),len(r),int(gp[r].sum()),v0))
R=np.array(rows); C=gp[R[:,2]].reshape(5,5); D=gp[R[:,8]].reshape(5,5); I=(R[:,2]+1).reshape(5,5)
A=np.array([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
B=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
print('counts',len(set(R[:,2])),len(set(R[:10,2])),collections.Counter(R[:,2]),'sums',C.sum(),C[:2].sum(),C.ravel()[10:23].sum(),C.ravel()[23:].sum(),D.sum(),'solved',D.ravel()[:10],D.ravel()[23:])
for name,g in [('red',C),('known decoded / unsolved raw',D),('index',I),('pages',R[:,1].reshape(5,5)),('A',A),('B',B)]:
 print(name,g.tolist(),'row',g.sum(1),'col',g.sum(0),'diag',np.trace(g),np.trace(np.fliplr(g)),'center',g[2,2],'pair equal',np.sum(g==g[::-1,::-1]),'opposite sums', (g+g[::-1,::-1]).tolist())
# Test all dihedral orientations with same search in random controls.
def orientations(g):return np.array([np.rot90(x,k) for x in (g,np.fliplr(g)) for k in range(4)])
T=np.array([279,421,1031,1033,1229,1259,3301,3299,217,308,1440,1680])
# score max pointwise mod29 agreements, abs correlation, number of target lines after +- and XOR overlays.
def lines(g):return np.concatenate((g.sum(-1),g.sum(-2),np.trace(g,axis1=-2,axis2=-1)[...,None],np.trace(g[...,::-1],axis1=-2,axis2=-1)[...,None]),axis=-1)
def stats(c):
 o=orientations(c); out=[]
 for s in [A,B]:
  r=o.reshape(8,25); v=s.ravel(); rc=r-r.mean(1,keepdims=True); vc=v-v.mean(); corr=np.max(np.abs(rc@vc/np.sqrt((rc**2).sum(1)*(vc**2).sum())))
  match=np.max(np.sum(o%29==s%29,axis=(1,2)))
  ov=np.concatenate([s+o,s-o,o-s,s^o]); hit=np.max(np.isin(lines(ov),T).sum(1));out.append([match,corr,hit])
 return np.max(out,axis=0)
obs=stats(C); null=np.array([stats(rng.permutation(C.ravel()).reshape(5,5)) for _ in range(4999)])
print('overlay stats max matches correlation targetlines',obs,'control counts',np.sum(null>=obs,axis=0))
for s in [A,B]:
 for k,o in enumerate(orientations(C)):
  for op,g in [('+',s+o),('-',s-o),('xor',s^o)]:
   hits=[(j,int(x)) for j,x in enumerate(lines(g)) if x in T]
   if hits:print('overlay hit',s.sum(1)[0],k,op,hits)
print('marked page count',len(set((b,p) for b,p,c in entries)),'page start',sum(R[:,3]==0),'non-start',R[R[:,3]>0,:4].tolist())
# Are oversized headings unusual checksum fragments? compare to other headings.
head=[]; marks={(b,p,pos) for b,p,_,pos,*_ in rows}
for (b,p),(i,t,r,u,v) in P.items():
 for m in re.finditer(r'<[^>]*>',t):
  h=seq(m.group()); pos=len(seq(t[:m.start()]));
  if len(h): head.append((b,p,pos,len(h),int(gp[h].sum()),int(gp[h[0]]),(b,p,pos) in marks))
print('headings',len(head),'marked',sum(x[-1] for x in head))
print('unmarked headings', [x[:-1] for x in head if not x[-1]])
# fixed repeated marker for page seed: compare page sums mod29 to marker index and prime, test correlations within all LP2 marked positions.
q=R[10:]; print('LP2 page sum mod29',q[:,7]%29,'prime mod29',gp[q[:,2]]%29,'index',q[:,2], 'page length mod29',q[:,6]%29)
print('LP2 direct hits',np.sum(q[:,7]%29==gp[q[:,2]]%29),np.sum(q[:,7]%29==q[:,2]),np.sum(q[:,6]%29==q[:,2]))
print('index total',I.sum(),'hex reinterpret',int(str(I.sum()),16),'zero based',I.sum()-25,'subgroups',I.ravel()[:10].sum(),I.ravel()[10:23].sum(),I.ravel()[23:].sum())
# sum compared with random heading initials, selecting equal count by LP1/LP2 status; all observed heading initials fixed pool.
for b in [1,2]:
 z=np.array([x[5] for x in head if x[0]==b]); print('heading pool',b,z)
print('index prime factors',sp.factorint(int(I.sum())),'base8 of sum',oct(int(C.sum())))
# Segment between actual oversized LP2 headings; all 13 unsolved markers + 2 solved.
flat=np.concatenate([raw(i) for i in range(7,16)]); off={}; t=0
for (b,p),(i,tx,r,u,v) in P.items():
 if b==2 and p<56: off[p]=t; t+=len(r)
z=R[10:23]; starts=np.array([off[p]+pos for _,p,_,pos,*_ in z]); print('LP2 intervals:')
for q,st,en in zip(z,starts,np.r_[starts[1:],len(flat)]):
 v=flat[st:en]; prime=int(gp[q[2]]); print(q[1],a[q[2]],prime,'n',len(v),'sum',gp[v].sum(),'nmod29',len(v)%29,'sum mod29',gp[v].sum()%29,'F',sum(v==0))
# Test fixed red-initial based parameters for each artwork. Compare entire model search with shuffled page runes (F retained).
counts=np.ones((29,29)); uni=np.ones(29)
for i in solved:
 v=decode(i); np.add.at(counts,(v[:-1],v[1:]),1);np.add.at(uni,v,1)
ll=np.log(counts/counts.sum(1,keepdims=True))-np.log(uni/uni.sum())[None,:]
def score(v):return ll[v[...,:-1],v[...,1:]].mean(-1)
for i in range(7,16):
 s=raw(i); v=next(q for q in R[10:23] if P[2,q[1]][0]==i); idx=int(v[2]); prime=int(gp[idx]); pg=int(v[1]); K=[]; names=[]
 for skip in (False,True):
  j=np.arange(len(s)) if not skip else np.cumsum(s!=0)-1; j=np.maximum(j,0)
  for start in set([idx,idx+1,prime,pg,pg+1]):
   for typ,base in [('constant',np.full(len(j),start)),('linear',j+start),('prime',ps[j+start]),('totient',ps[j+start]-1)]:
    for sign in (-1,1):
     for direction in (-1,1):
      key=(sign*base)%29; K.append(key);names.append((skip,start,typ,sign,direction))
 K=np.array(K); signs=np.array([x[-1] for x in names])[:,None]; skip=np.array([x[0] for x in names])[:,None];
 def run(x):
  vv=(signs*x+K)%29; vv=np.where(skip & (x==0),0,vv);return score(vv)
 ss=run(s); best=ss.argmax(); hits=0
 for _ in range(199):
  x=s.copy();st=0
  for p,tx,r in page_arrays(i):
   ids=np.arange(st,st+len(r));ids=ids[s[ids]!=0];x[ids]=rng.permutation(s[ids]);st+=len(r)
  hits+=run(x).max()>=ss[best]
 print('seed',i,'models',len(K),'best',names[best],round(ss[best],4),'raw',round(score(s),4),'controls',hits,'/199')
