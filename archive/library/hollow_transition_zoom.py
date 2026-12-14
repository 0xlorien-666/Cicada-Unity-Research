from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
pages=[seq(p['text']).astype(int) for s in range(7,16) for p in D[s]['pages'] if len(seq(p['text']))>1]
C=np.zeros((29,29),int)
for q in pages:np.add.at(C,(q[:-1],q[1:]),1)
ix=np.arange(29);delta=(ix[None,:]-ix[:,None])%29
obs=np.bincount(delta.ravel(),C.ravel(),minlength=29);print('all adjacent transitions',obs.sum(),'delta counts',obs.astype(int).tolist());print('equal',np.trace(C))
# Permute labels globally, retaining actual directed graph, and hold F fixed. Tests arithmetic of differences beyond suppression of repeats.
rng=np.random.default_rng(29);ns=[]
for _ in range(10000):
 p=np.r_[0,rng.permutation(np.arange(1,29))];ns.append(np.bincount(((p[None,:]-p[:,None])%29).ravel(),C.ravel(),minlength=29))
ns=np.array(ns);m=ns[:2000,1:].mean(0);sd=ns[:2000,1:].std(0);z=(obs[1:]-m)/sd;zz=(ns[2000:,1:]-m)/sd;print('nonzero diff strongest',int(np.argmax(abs(z))+1),'z',z[np.argmax(abs(z))],'max tail',sum(np.max(abs(zz),axis=1)>=max(abs(z))),len(zz));print('distribution chi-square-like tail',sum((zz**2).sum(1)>=(z**2).sum()),len(zz));print('nonzero top',[(int(j+1),int(obs[j+1]),round(float(m[j]),2),round(float(z[j]),2)) for j in np.argsort(abs(z))[-5:][::-1]])
