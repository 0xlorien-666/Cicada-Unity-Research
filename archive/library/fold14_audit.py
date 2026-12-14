from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
meta={p['number']:(p,t,i) for i in range(7,18) for p,t,r in page_arrays(i)}
N=np.array([len(P[n]) for n in range(56)]); S=np.array([gp[P[n]].sum() for n in range(56)])
print('axis 14: pairs, lengths, sums, difference')
for n in range(14):
 m=28-n;print(n,m,N[n],N[m],S[n],S[m],S[m]-S[n])
print('axis14 two-page blocks: start, reflected start, length, reflected length, sum, reflected sum')
for n in range(13):
 m=27-n;print(n,m,N[n:n+2].sum(),N[m:m+2].sum(),S[n:n+2].sum(),S[m:m+2].sum())
# Every integer/half-integer axis, disjoint adjacent blocks, both confined to an artwork group
sec=np.array([meta[n][2] for n in range(56)])
starts=np.where(sec[:-1]==sec[1:])[0]
x,y=np.triu_indices(55,2); good=np.isin(x,starts)&np.isin(y,starts);x=x[good];y=y[good];axis=x+y+1
lens=N[:-1]+N[1:];eq=lens[x]==lens[y]
print('same-art-internal equal pairs',list(zip(x[eq],y[eq],lens[x[eq]],axis[eq]/2)))
print('axis14 count',sum(eq&(axis==28)))
print('all axis counts',collections.Counter(axis[eq]/2))
B=19999; rr=np.random.default_rng(14); null=[]; nullall=[]; null404=[]; nullfixed=[]; nullfixedpair=[]
for k in range(B):
 v=N.copy()
 for i in set(sec):v[sec==i]=rr.permutation(v[sec==i])
 w=v[:-1]+v[1:]; e=w[x]==w[y];null.append(sum(e&(axis==28)));nullall.append(max(np.bincount(axis[e],minlength=112)));null404.append(np.any(e&(axis==28)&(w[x]==404)));nullfixed.append(w[6]==w[21]);nullfixedpair.append(w[6]==w[21]==404)
print('controls within art',B,'axis14>=2',sum(np.array(null)>=2),'any axis>=2',sum(np.array(nullall)>=2),'axis14 equal404',sum(null404),'fixed 6/21 equal',sum(nullfixed),'fixed 6/21 both404',sum(nullfixedpair))
# direct reflection of 71 and 85 complement lengths, 14-rune suffix, and 531 pair
for n,m in [(6,21),(9,18)]:
 A=np.r_[P[n],P[n+1]];Q=np.r_[P[m],P[m+1]][::-1];print('pair',n,m,'length',len(A),'direct reversed match',sum(A==Q),'sum delta',int(gp[A].sum()-gp[Q].sum()))
 for l in [14,71,85,91,137,196,202,273,319,333]:
  if l>len(A):continue
  u,v=int(gp[A[:l]].sum()),int(gp[Q[:l]].sum());print('prefix',l,u,v,'delta',u-v,'phi',sp.totient(u),sp.totient(v))
# all natural sentence/line boundary positions along four-page arrays, reflect to opposite reading order
for n,m in [(6,21),(9,18)]:
 def boundaries(start,kind):
  off=0;out=set()
  for p in [start,start+1]:
   t=meta[p][1];fr=t.splitlines() if kind=='line' else t.split('.')
   out.update(off+int(z) for z in np.cumsum([len(seq(q)) for q in fr]));off+=len(P[p]);out.add(off)
  return out
 A=np.r_[P[n],P[n+1]];Q=np.r_[P[m],P[m+1]][::-1];L=len(A)
 for kind in ['line','sentence']:
  aa=boundaries(n,kind)-{0,L}; bb={L-i for i in boundaries(m,kind)}-{0,L}; print('natural common',n,m,kind,sorted(aa&bb));print('natural common totals',[(l,int(gp[A[:l]].sum()),int(gp[Q[:l]].sum())) for l in sorted(aa&bb)])
# 404 paired prefixes totient collision rates, fixed lengths only, no reoptimization
A=np.r_[P[6],P[7]];Q=np.r_[P[21],P[22]][::-1]
maxs=404*109;phi=np.arange(maxs+1)
for p in list(sp.primerange(2,maxs+1)):phi[p::p]-=phi[p::p]//p
u=np.cumsum(gp[A]);v=np.cumsum(gp[Q]);print('all aligned equal phi prefix',[(i+1,int(u[i]),int(v[i]),int(phi[u[i]])) for i in np.flatnonzero(phi[u]==phi[v])]);
# preserve page-level composition & F positions, test both 71 and 85 reflected on target
r=P[22];ix=np.flatnonzero(r!=0);hit=np.zeros(3,int)
for k in range(B):
 q=r.copy();q[ix]=rr.permutation(q[ix]);vv=gp[q[::-1]];a71=int(vv[:71].sum());a85=int(vv[:85].sum());hit+=np.array([phi[a71]==1440,phi[a85]==1440,phi[a71]==1440 and phi[a85]==1440])
print('null suffix phi1440 fixed71,85,both',B,hit)
# actual artwork contact sheet
from PIL import ImageDraw
pairs=[(6,22),(7,21),(9,19),(10,18),(11,17)]
canvas=Image.new('RGB',(1180,5*475+55),'white');draw=ImageDraw.Draw(canvas);draw.text((20,10),'LP2: reflection about page 14 (p -> 28-p); original images, not flipped',fill='black')
for j,(n,m) in enumerate(pairs):
 for k,p in enumerate([n,m]):
  pp,t,i=meta[p];im=Image.open(BytesIO(z.read(d[i][0].rsplit('/',1)[0]+'/'+pp['filename']))).convert('RGB');im.thumbnail((290,435)); xx=155+580*k; yy=35+j*475;canvas.paste(im,(xx,yy+22));draw.text((xx,yy),f'Page {p} | {N[p]} runes | sum {S[p]}',fill='black')
 draw.line((590,35+j*475,590,35+j*475+455),fill=(170,30,30),width=2)
canvas.save(Path(__file__).with_name('fold14_contact.jpg'),quality=88)
# Three disjoint equal-length units under the predetermined page-centred fold.
hits=np.zeros(3,int)
for k in range(B):
 v=N.copy()
 for i in set(sec):v[sec==i]=rr.permutation(v[sec==i])
 w=v[:-1]+v[1:]; cond=[w[6]==w[21],w[9]==w[18],v[11]==v[17]]
 hits+=np.array([all(cond[:2]),all(cond),cond[2]])
print('fixed groups: both adjacent pairs, both plus 11/17, 11/17 alone',B,hits)
for label,T in [('left',A),('right-reflected',Q)]:
 u=int(gp[T[:71]].sum());v=int(gp[T[-14:]].sum());print('disjoint ends',label,u,v,u+v,phi[u+v])
print('p14 midpoint',len(P[14]),int(gp[P[14]].sum()),'index of length',sp.primepi(len(P[14])))
