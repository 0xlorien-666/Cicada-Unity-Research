exec(open('/mnt/data/parity_endpoint_checksum.py').read().split('rng=np.random')[0])
rng=np.random.default_rng(1033421);B=10000
# Test per-page word parity bits, without removing either parity class. Preserve exact page and word-length parity counts.
# Fixed lags 1,5,28; 5-bit masks conditional on weight 3. Nonadjacent zeros in cyclic ordering (10110 family).
L=[1,5,28];N=np.zeros(3,int);O=np.zeros(5,int);R=np.zeros((B,5),int)
for p,ws in W.items():
 b=np.array([w.sum()%2 for w in ws],int); n=len(b)
 if not n:continue
 lens=np.array([len(w) for w in ws]); v=np.tile(b,(B,1))
 for k in np.unique(lens):
  ii=np.flatnonzero(lens==k)
  if len(ii)>1:v[:,ii]=b[ii][np.argsort(rng.random((B,len(ii))),axis=1)]
 def score(x):
  q=np.zeros((len(x),5),int)
  for i,k in enumerate(L):
   if n>k:q[:,i]=(x[:,k:]==x[:,:-k]).sum(1)
  if n>=5:
   w=np.lib.stride_tricks.sliding_window_view(x,5,axis=1);m=w.sum(2)==3;adj=((w==0)&(np.roll(w,1,axis=2)==0)).any(2);q[:,3]=(m&~adj).sum(1);q[:,4]=m.sum(1)
  return q
 O+=score(b[None,:])[0];R+=score(v);N+=np.maximum(0,n-np.array(L))
print('words',sum(map(len,W.values())))
print('lags',L,'match counts',O[:3],'pairs',N,'controls mean',R[:,:3].mean(0))
# two-sided max standardized for three lags
mu=R[:,:3].mean(0);sd=R[:,:3].std(0);obs=(O[:3]-mu)/sd;rr=(R[:,:3]-mu)/sd
print('z',obs,'individual p',(1+(abs(rr)>=abs(obs)).sum(0))/(B+1),'family p',(1+sum(np.max(abs(rr),axis=1)>=max(abs(obs))))/(B+1))
x=O[3]/O[4];y=R[:,3]/R[:,4];print('5-bit weight 3 nonadjacent zeros',O[3:],x,'controls mean',y.mean(),'two-sided p',(1+sum(abs(y-y.mean())>=abs(x-y.mean())))/(B+1))
