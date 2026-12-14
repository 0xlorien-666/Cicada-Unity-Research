# Reuse the ring traversal definitions, but do not rerun the preceding Monte Carlo.
exec(open('/mnt/data/hollow_instruction_audit.py').read().split('I=[];K=[];labs=[]')[0])
keys={D[s]['title']:seq(t['key']) for s in [1,5] for t in D[s]['transformers'] if t['type']=='VigenereTransformer'}
print('key lengths',[(k,len(v)) for k,v in keys.items()]); I=[];K=[];labs=[]
for corner in range(4):
 for dr in [1,-1]:
  for inward in [True,False]:
   rr=[]
   for k,r in enumerate(rings):
    h,w=14-2*k,22-2*k; start=[0,w-1,w+h-2,2*w+h-3][corner];rr.append(r[(start+dr*np.arange(len(r)))%len(r)])
   order=list(range(7)) if inward else list(range(6,-1,-1)); paths=[rr[k] for k in order]; idx=np.concatenate(paths)
   for skip in ['none','F','five']:
    m=~np.isin(H[idx],[] if skip=='none' else [0] if skip=='F' else E)
    for name,word in keys.items():
     for restart in [False,True]:
      key=np.zeros(len(idx),int)
      if not restart:key[m]=np.resize(word,m.sum())
      else:
       off=0
       for r in paths:
        mask=m[off:off+len(r)];key[off:off+len(r)][mask]=np.resize(word,mask.sum());off+=len(r)
      for sign in [-1,1]:I.append(idx);K.append(sign*key);labs.append((corner,dr,inward,skip,name,restart,sign))
I=np.array(I);K=np.array(K);obs=score((H[I]+K)%29);print('Vigenere models',len(I),'best',labs[obs.argmax()],obs.max());
rng=np.random.default_rng(3301);groups=[]
for r in rings:
 for p in [r<232,r>=232]:groups.append(r[p&~np.isin(H[r],E)])
B=1000;hits=0
for _ in range(B//20):
 q=np.tile(H,(20,1))
 for ids in groups:q[:,ids]=rng.permuted(q[:,ids],axis=1)
 hits+=(score((q[:,I]+K)%29).max(1)>=obs.max()).sum()
print('Vigenere conditional null',hits,B)
