from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('H=seq(text(15))')[0])
from itertools import product
x=seq(D[15]['pages'][1]['text']); x54=seq(D[15]['pages'][0]['text'])
I=np.arange(29); inv=np.array([0]+[pow(int(i),-1,29) for i in I[1:]])
# Each map operates on the rune's index, not a phonetic guess. Prime representation may lose information mod 29.
funcs={'index':I,'GP':gp,'phi(GP)':gp-1,'phi(index+1)':np.array([int(totient(int(i+1))) for i in I]),'inverse':inv,'Atbash':28-I}
# T_n(x) is the documented additive operation; also combine the same operands by other arithmetic operations.
def make(x,offs):
 n=len(x);maps=[];labels=[];masks=[]
 for off,rev,skip in product(offs,[False,True],[False,True]):
  idx=np.arange(n)[::-1] if rev else np.arange(n); active=idx[x[idx]!=0] if skip else idx
  t=np.zeros(n,dtype=int); t[active]=P[off:off+len(active)]-1; t=t[:,None]; a=I[None,:]; v=t%29; safe=np.where(v==0,1,v); vi=inv[safe]; m=np.ones(n,bool);m[active]=False
  def add(name,z):
   z=np.broadcast_to(z,(n,29)).copy()%29;z[m]=I;maps.append(z.astype('int8'));labels.append((off,rev,skip,name))
  for name,b in funcs.items():
   b=b[None,:]
   for sign in [-1,1]:
    add(f'{name}(x){sign:+d}t', b+sign*t)
    add(f'{name}(x{sign:+d}t)',funcs[name][(a+sign*t)%29])
   add(f't-{name}(x)',t-b)
   add(f'{name}(x)*t (zero->1)',b*safe)
   add(f'{name}(x)/t (zero->1)',b*vi)
   add(f'{name}(x) XOR t',b^t)
   add(f'{name}(x) XOR (t mod29)',b^v)
  # Combine the original index and the totient-transformed index rather than switching.
  u=(a-t)%29
  for name,z in [('x+T(x)',a+u),('x-T(x)',a-u),('T(x)-x',u-a),('x*T(x)',a*u),('x XOR T(x)',a^u),('GP(x)+GP(T(x))',gp[a]+gp[u]),('GP(x)-GP(T(x))',gp[a]-gp[u]),('phi(GP(x))*phi(GP(T(x)))',(gp[a]-1)*(gp[u]-1)),('T(T(x))',a-2*t),('T(x)+GP(x)',u+gp[a]),('T(x)-GP(x)',u-gp[a])]:add(name,z)
 M=np.array(maps); M,ix=np.unique(M,axis=0,return_index=True);labs=[labels[i] for i in ix]; return M,labs
# offsets specified by prior page numbers/lengths, not optimised
M,labs=make(x,[0,55,84,85,229,232]); n=len(x); pos=np.arange(n)
valid=np.all(np.sort(M,axis=2)==I,axis=(1,2)); o=score(M[:,pos,x]);
print('models',len(M),'bijective',valid.sum(),'raw',score(x),'F',np.flatnonzero(x==0)+1)
for kind,mask in [('all',np.ones(len(M),bool)),('bijective',valid),('nonbijective',~valid)]:
 ids=np.where(mask)[0]; top=ids[np.argsort(o[ids])[-5:][::-1]];print(kind,[(labs[j],float(o[j])) for j in top])
# Null preserves printed-line inventory and F positions, identical entire search each trial.
rng=np.random.default_rng(551225); line=np.repeat(np.arange(4),[len(seq(s)) for s in D[15]['pages'][1]['text'].splitlines()]); groups=[np.flatnonzero((line==k)&(x!=0)) for k in range(4)]
B=1000; hit=np.zeros(3,int); sums=np.zeros(3); maxima=np.array([o.max(),o[valid].max(),o[~valid].max()]);
for _ in range(B//10):
 q=np.tile(x,(10,1));
 for ids in groups:q[:,ids]=rng.permuted(q[:,ids],axis=1)
 a=M[None,np.arange(len(M))[None,:,None],pos[None,None,:],q[:,None,:]] if False else M[np.arange(len(M))[None,:,None],pos[None,None,:],q[:,None,:]]
 s=score(a); z=np.stack([s.max(1),s[:,valid].max(1),s[:,~valid].max(1)],axis=1);hit+=(z>=maxima).sum(0);sums+=z.sum(0)
print('null all bijective nonbijective',hit.tolist(),B,'mean maxima',(sums/B).tolist())
# Check that the documented cipher on page 56 is recovered as a positive control.
print('positive page56',score(decode(16)))
# Show why transliteration alone is just a relabeling, and information-loss degeneracies.
for name,b in funcs.items():print('mapping',name,'distinct mod29',len(set(b%29)))
# Transfer winner(s) to page54, keeping method and offset fixed, not optimizing again.
M54,L54=make(x54,[0,55,84,85,229,232]); d54={l:i for i,l in enumerate(L54)}; print('page54 raw',score(x54))
for j in [o.argmax(),np.where(valid)[0][o[valid].argmax()]]:
 l=labs[j]; k=d54.get(l);print('transfer',l,'score',None if k is None else float(score(M54[k,np.arange(len(x54)),x54])))
