import numpy as np, zipfile,json
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; pages={}
for n in z.namelist():
 if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7:
  for p in json.loads(z.read(n))['pages']:pages[p['number']]=np.array([A.index(c) for c in p['text'] if c in A],dtype=np.int16)
rng=np.random.default_rng(55215); N=3000; glob=np.zeros(N-1000); results=[]
for p in range(55):
 a,b=pages[p],pages[p+1]; k=min(76,len(b)); b=b[:k];
 if len(a)<k or k<40:continue
 x=np.lib.stride_tricks.sliding_window_view(a,k); valid=(x!=0)&(b!=0); keep=valid.sum(1)>=40;x=x[keep];valid=valid[keep]; starts=np.flatnonzero(keep); want=(x[:,None,:]*np.array([14,27])[None,:,None])%29; valid=valid[:,None,:]
 def calc(q):return ((q[:,None,None,:]==want[None,:,:,:])&valid[None,:,:,:]).sum(-1)
 obs=calc(b[None])[0]; g=np.flatnonzero(b!=0); out=[]
 for _ in range(N//100):
  m=np.tile(b,(100,1)); m[:,g]=rng.permuted(m[:,g],axis=1);out.append(calc(m))
 out=np.concatenate(out);mu=out[:1000].mean(0);sd=out[:1000].std(0);zz=(obs-mu)/np.maximum(sd,1e-8); nul=((out[1000:]-mu)/np.maximum(sd,1e-8)).max((1,2)); glob=np.maximum(glob,nul);i,j=np.unravel_index(np.argmax(zz),zz.shape);results.append((float(zz[i,j]),p,p+1,int(starts[i]),[14,27][j],int(obs[i,j]),int((nul>=zz[i,j]).sum())))
print('scan: later first <=76 runes, all fully overlapping earlier windows, both multipliers; 1000 calibration + 2000 eval shuffles per page pair. Later prefix inventory and F positions preserved.')
for r in sorted(results,reverse=True)[:10]:print(r)
h=next(r for r in results if r[1]==54);print('Hollow',h,'pairs tested',len(results),'global tail',int((glob>=h[0]).sum()),len(glob))
