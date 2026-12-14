from pathlib import Path
import numpy as np,re, math
from itertools import product
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
# Nonempty marked blocks only; ignore empty numeric/non-runic annotations.
pages={p['number']:p['text'] for s in range(7,18) for p in D[s]['pages']}
book=np.concatenate([seq(pages[p]) for p in range(56)])
H=[]; g=0
for p in range(56):
 for m in re.finditer(r'<([^>]*)>',pages[p]):
  a=seq(m[1]); pos=g+len(seq(pages[p][:m.start()]))
  if len(a):H.append((p,pos,a))
 g+=len(seq(pages[p]))
assert len(H)==16
R=np.concatenate([a for p,pos,a in H[-2:]]); assert len(R)==60
U=np.array([i for i in range(60) if math.gcd(i,60)==1]); print('units',U.tolist())
print('13 orbit lanes by residue mod12')
for j in [1,5,7,11]:
 a=int(U[U%12==j][0]);print(j,[a*pow(13,k,60)%60 for k in range(4)])
print('1033 mod60',1033%60,'1729 mod60',1729%60,'3301 mod60',3301%60)
print('unit involutions including identity',[int(u) for u in U if u*u%60==1])
fields=['length','index sum','GP sum','first index','last index','first GP','last GP','start address']
F=np.array([[len(a),a.sum(),gp[a].sum(),a[0],a[-1],gp[a[0]],gp[a[-1]],pos] for p,pos,a in H]);
for name,v in zip(fields,F.T):
 print('header',name,'mod60', (v%60).tolist(),'unique',len(set(v%60)),'coprime',int(np.sum(np.gcd(v,60)==1)))
# The payload of each red block extends until the next marked block; exclude zero-length gaps.
B=[]; ids=[]
for j,(p,s,a) in enumerate(H):
 end=H[j+1][1] if j+1<len(H) else len(book)
 x=book[s+len(a):end];print('payload',j+1,'page',p,'len',len(x))
 if len(x)>=3: B.append(x);ids.append(j)
ids=np.array(ids);N=len(ids)
# Train language model on known LP1; test blockwise. Each block has equal weight, avoiding domination by long sections.
counts=np.ones((29,29))
for s in range(7):
 q=decode(s);np.add.at(counts,(q[:-1],q[1:]),1)
L=np.log(counts/counts.sum(1,keepdims=True));score=lambda x:L[x[...,:-1],x[...,1:]].mean(-1)
D8=seq(D[1]['transformers'][0]['key']);C13=seq(D[5]['transformers'][0]['key']);
# Precompute all possible offset values 0..59 and eight operations. Header feature gives offset, optionally read through final red register. Also include selecting one of 3 known functions or 4 elementary ones.
ops=['shift -','shift +','reflected shift','DIVINITY phase','CIRCUMFERENCE phase','totient prime offset','three-way selector','four-way selector']
tables=[]
for x in B:
 i=np.arange(len(x));k=np.arange(60)[:,None]; d=D8[i%8];c=C13[i%13]
 v=[x-k,x+k,28-x+k,x-D8[(i+k)%8],x-C13[(i+k)%13],x-P[i+k]+1,np.stack([x-c,x-d+c-1,x-d])[k[:,0]%3],np.stack([x,28-x,x-d,x-c])[k[:,0]%4]]
 tables.append(np.stack([score(a%29)-score(x) for a in v]))
T=np.array(tables); # blocks x 8 x 60
# Red-derived parameter methods. A separate control uses header ordinal assigned to ascending units or four 13-orbit lanes.
lanes=np.array([a*pow(13,k,60)%60 for a in [1,17,7,11] for k in range(4)])
param=[];names=[]
for k,f in enumerate(fields):
 v=F[:,k]%60
 for label,z in [('direct',v),('register index',R[v]),('register GP',gp[R[v]]%60)]:
  param.append(z);names.append((f,label))
for label,v in [('ascending units',U),('13-orbit units',lanes)]:
 for l,z in [('direct',v),('register index',R[v]),('register GP',gp[R[v]]%60)]:param.append(z);names.append((label,l))
Q=np.array(param)[:,ids];M=len(Q); print('models',M*len(ops),'eligible blocks',N)
# Baseline: no header-specific parameter, same operation and offset across all blocks.
# Fold chosen in advance using red block ordinal parity; reselect winner on training for each permutation.
mask=(ids%2==0); raw=T[np.arange(N)[None,None,:],np.arange(8)[None,:,None],Q[:,None,:]]; print('shape',raw.shape)
rng=np.random.default_rng(3301); perms=np.array([rng.permutation(N) for _ in range(10000)]); 
for tr in [mask,~mask]:
 te=~tr; z=raw[...,tr].mean(-1); j=np.unravel_index(z.argmax(),z.shape); held=raw[j][te].mean(); const=T[tr].mean(0); cj=np.unravel_index(const.argmax(),const.shape); ch=T[te][:,cj[0],cj[1]].mean()
 vals=[]
 for pp in np.array_split(perms,100):
  # permute parameters jointly between blocks; keep actual payloads fixed
  qp=Q[:,pp].transpose(1,0,2)
  a=T[np.arange(N)[None,None,None,:],np.arange(8)[None,None,:,None],qp[:,:,None,:]]
  t=a[...,tr].mean(-1).reshape(len(pp),-1); e=a[...,te].mean(-1).reshape(len(pp),-1); vals.extend(e[np.arange(len(pp)),t.argmax(1)])
 print('TRAIN ordinals',ids[tr]+1,'selected',names[j[0]],ops[j[1]],'train',z[j],'test gain',held,'positive blocks',sum(raw[j][te]>0),'/',sum(te),'perm p',(1+sum(np.array(vals)>=held))/(len(vals)+1),'const baseline',ops[cj[0]],cj[1],ch)
 print('test per block',list(zip((ids[te]+1).tolist(),np.round(raw[j][te],5).tolist())))
# Fixed clock label mapping: compare opposite stations' header lengths or GP sum residues. Eight opposing pairs. No fitted offset.
for label,u in [('ascending',U),('13-orbit',lanes)]:
 pairs=np.array([(i,int(np.where(u==(-v)%60)[0][0])) for i,v in enumerate(u) if v<30]);
 print('pairs',label,(pairs+1).tolist())
 for k in [0,1,2]:
  v=F[:,k]; a,b=pairs.T; obs=np.sum((v[a]+v[b])%29==0); exp=[]
  for _ in range(10000):
   w=rng.permutation(v);exp.append(np.sum((w[a]+w[b])%29==0))
  print('opposite sum0 mod29',fields[k],obs,'expected',np.mean(exp),'p',(1+sum(np.array(exp)>=obs))/10001)
# Check uniqueness of header sums under page-matched contiguous windows, with lengths fixed.
Bnull=50000
Vs=[]
for p,pos,a in H:
 x=seq(pages[p]); starts=rng.integers(0,len(x)-len(a)+1,Bnull); w=x[starts[:,None]+np.arange(len(a))]
 Vs.append(np.stack([w.sum(1),gp[w].sum(1),w[:,0],w[:,-1],gp[w[:,0]],gp[w[:,-1]]],axis=1))
V=np.stack(Vs,axis=1) # trials x blocks x feature
for m in [29,60]:
 print('uniqueness modulus',m)
 for k,col in enumerate([1,2,3,4,5,6]):
  obs=len(set(F[:,col]%m)); a=np.sort(V[:,:,k]%m,axis=1); u=1+(a[:,1:]!=a[:,:-1]).sum(1)
  print(fields[col],obs,'null mean',u.mean(),'p',(1+sum(u>=obs))/(Bnull+1))
 # explicitly selected GP result, also family count any of six achieving full distinctness
 a=np.sort(V%m,axis=1); u=1+(a[:,1:,:]!=a[:,:-1,:]).sum(1);print('any feature fully distinct',np.mean((u==16).any(1)))
print('uniform independent chance of 16 distinct mod60',math.prod((60-j)/60 for j in range(16)))
