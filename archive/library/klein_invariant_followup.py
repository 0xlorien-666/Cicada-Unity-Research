import numpy as np,zipfile,json,re
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:p['text'] for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages'] if p['number']<56}
seq=lambda t:np.array([a.index(c) for c in t if c in a],int)
X={p:seq(t) for p,t in P.items()}; W={p:[seq(w) for w in re.split(r'[-.<>0-9]+',t) if len(seq(w))] for p,t in P.items()}
I=np.array([-1]+[(x*x+pow(x,-2,29))%29 for x in range(1,29)])
print('invariant classes',[(int(v),np.flatnonzero(I==v).tolist()) for v in np.unique(I)])
# Test fixed pairs. Conditional null randomizes the assignment of ordinary states to six four-member classes, leaving exceptional states fixed.
# This keeps all actual cipher pairs, all equality counts and shift patterns unchanged. Test raw and differential representations separately.
R=np.flatnonzero(~np.isin(np.arange(29),[0,1,12,17,28])); rng=np.random.default_rng(421); B=20000
# Preserve ordinary-rune index parity within each class via shuffling only among same parity states.
T=np.tile(I,(B+1,1))
for p in [0,1]:
 r=R[R%2==p]; T[1:,r]=I[r][np.argsort(rng.random((B,len(r))),axis=1)]
models=[]
def add(name,u,v,half):
 u=np.asarray(u);v=np.asarray(v);half=np.asarray(half);ok=(u!=v)&np.isin(u,R)&np.isin(v,R); models.append((name,u[ok],v[ok],half[ok]))
for lag in [1,5,11,28]:
 us=[];vs=[];hs=[]
 for p,x in X.items():
  if len(x)<=lag:continue
  u=x[:-lag];v=x[lag:];m=np.ones(len(u),bool)
  if lag==11:m&=(v-u)%29!=15
  us.extend(u[m]);vs.extend(v[m]);hs.extend([p>=28]*m.sum())
 add('raw within page lag '+str(lag),us,vs,hs)
for parity in [0,1]:
 us=[];vs=[];hs=[]
 for p,ws in W.items():
  for w in ws:
   if len(w)>5 and w.sum()%2==parity:us.extend(w[:-5]);vs.extend(w[5:]);hs.extend([p>=28]*(len(w)-5))
 add('within word lag5 parity '+str(parity),us,vs,hs)
# fixed 308 reflection, both raw and written differences; first difference excluded.
S=np.r_[X[6][82:],X[7][:194]]; H=np.r_[X[54],X[55]]
# verify correct start using red markup, not assumed offsets
end6=list(re.finditer(r'<[^>]+>',P[6])); end7=list(re.finditer(r'<[^>]+>',P[7]));S=np.r_[seq(P[6][end6[-1].end():]),seq(P[7][:end7[0].start()])];assert len(S)==len(H)==308
perm=np.arange(308).reshape(14,22)[:,::-1].ravel();h=np.arange(308)>=232
add('308 raw reflection',S[perm],H,h)
keep=(perm>0)&(np.arange(308)>0);sd=np.r_[-1,np.diff(S)%29];hd=np.r_[-1,np.diff(H)%29];add('308 differential reflection',sd[perm[keep]],hd[keep],h[keep])
# Fixed published Cuneiform mirror, shifted differential values; split by page seam not fit.
x=np.concatenate([X[p] for p in range(33,40)]); d=np.r_[-1,np.diff(x)%29];starts=np.r_[0,np.cumsum([len(X[p]) for p in range(33,40)])]
l=[];r=[]
for c in range(170,1559,80):
 for k in range(28):
  if c-1-k>=99 and c+k<1559:l.append(c-1-k);r.append(c+k)
l=np.array(l);r=np.array(r);cross=np.searchsorted(starts[1:],l,side='right')!=np.searchsorted(starts[1:],r,side='right')
for name,sel,shift in [('within',~cross,15),('seam',cross,0)]:
 add('Cuneiform '+name+' corrected differential',d[l[sel]],(d[r[sel]]-shift)%29,r[sel]>=984)
# Null of random class labels conditional on actual pairs. Evaluate 10-model max absolute standardized statistic.
N=[];detail=[]
for name,u,v,h in models:
 C=np.zeros((29,29),int);np.add.at(C,(u,v),1)
 mask=(T[:,:,None]==T[:,None,:]);n=np.einsum('bij,ij->b',mask,C); N.append(n)
 detail.append((name,len(u),int(n[0]),[(int((h==k).sum()),int(((I[u]==I[v])&(h==k)).sum())) for k in [False,True]]))
N=np.array(N).T; mu=N[1:].mean(0); sd=N[1:].std(0); Z=(N-mu)/sd; mx=np.max(abs(Z[1:]),axis=1)
for j,(name,n,hit,halves) in enumerate(detail):print(name,'n',n,'hits',hit,'null mean',round(mu[j],3),'halves n/hits',halves,'z',round(Z[0,j],3),'family p',round((1+sum(mx>=abs(Z[0,j])))/(B+1),5))
# Quantify information carried by orbit vs orientation under empirical marginal distribution (not evidence of encoding).
p=np.bincount(np.concatenate(list(X.values())),minlength=29);p=p/p.sum();q=np.array([p[I==v].sum() for v in np.unique(I)]);ent=lambda p:-sum(p*np.log2(p));print('entropy rune',ent(p),'invariant',ent(q),'conditional orientation',ent(p)-ent(q))
