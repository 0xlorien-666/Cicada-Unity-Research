from pathlib import Path
import numpy as np
from collections import Counter
exec((Path(__file__).parent/'lp1_f_reset_audit.py').read_text().split('rng=np.random')[0])
# Fixed F switching cycle; F remains literal, advances physical clock.
N=max(len(seq(text(s))) for s in range(7,18)); i=np.arange(N,dtype=np.int64); p=P[:N].astype(np.int64)
# Reduce before powers, because only key position modulo 104 matters.
clocks={'ordinary':i,'prime':p,'prime-totient':p-1,'prime-zero-based':p-2,'J2':(p%104)**2-1,'J3':(p%104)**3-1,'J4':(p%104)**4-1,'octal-prime-digits':np.array([int(format(v,'o'))%104 for v in p]),'octal-totient-digits':np.array([int(format(v-1,'o'))%104 for v in p]),'binary-prime-digits':np.array([int(format(v,'b'))%104 for v in p]),'prime-gap':np.diff(np.r_[0,p]),'prime-totient-mod29':(p-1)%29,'J2-mod29':(p%29)**2%29-1,'J4-mod29':(p%29)**4%29-1}
names=list(clocks); K=np.array([v%104 for v in clocks.values()]); phases=np.arange(104)
# Clock phase is added modulo 104, spanning all pairs of key phases via CRT.
def candidate(x,k,phase=0):
 f=np.cumsum(x==0)-(x==0);j=k+phase
 sh=np.choose(f%3,[-C13[j%13],-D8[j%8]+C13[j%13]-1,-D8[j%8]])
 return np.where(x==0,x,(x+sh)%29)
def sc(y):return score(y).mean(-1)
def results(s):
 x=seq(text(s));n=len(x);k=K[:,:n];cut=len(seq(D[s]['pages'][0]['text'])) if s==15 else n//2
 y=candidate(x,k[:,None,:],phases[None,:,None]); v=score(y); raw=score(x)
 tr=v[...,:cut-2].mean(-1);te=v[...,cut:].mean(-1);full=v.mean(-1)
 return x,cut,y,tr,te,full,raw
print('Fixed F cycle, keep F literal, no reset. 14 clocks and 104 common phases per clock. Prime and prime-totient differ only by phase; prime-zero-based too. Scores are natural-log trigram probabilities. Training on LP1 sections only.')
x,cut,y,tr,te,full,raw=results(15)
print('Hollow train page54/test page55. raw',raw[:cut-2].mean(),raw[cut:].mean())
for j,name in enumerate(names):
 print(name,'fixed gain',round(float(tr[j,0]-raw[:cut-2].mean()),5),round(float(te[j,0]-raw[cut:].mean()),5),'phase rank train/test',int(1+sum(tr[j]>tr[j,0]+1e-12)),int(1+sum(te[j]>te[j,0]+1e-12)),'word hits',hits(y[j,0],spans(text(15))))
a=int(tr[:,0].argmax()); b,c=np.unravel_index(tr.argmax(),tr.shape)
print('HOLLOW train-selected fixed clock',names[a],'test gain',float(te[a,0]-raw[cut:].mean()),'test rank among clocks',int(1+sum(te[:,0]>te[a,0]+1e-12)))
print('HOLLOW train-selected clock+phase',names[b],int(c),'test gain',float(te[b,c]-raw[cut:].mean()),'test phase rank',int(1+sum(te[b]>te[b,c]+1e-12)))
# Phase control: same phase applied to all clocks, refit on train and measure test.
obs=te[a,0]; pick=tr.argmax(0); null=te[pick,phases];print('Phase control refitting clock',int(sum(null>=obs-1e-12)),'/104 including observed')
# Fixed ordinary clock vs each prime clock, Mayfly is retrospective transfer, not new holdout.
for s in [11,9,13,12,8,7,10,14]:
 x,cut,y,tr,te,full,raw=results(s); k=int(tr[:,0].argmax()); print('TRANSFER',s,'fixed chosen from Hollow',names[a],'gain',round(float(full[a,0]-raw.mean()),5),'ordinary gain',round(float(full[0,0]-raw.mean()),5),'fixed rank',int(1+sum(full[a]>full[a,0]+1e-12)),'words',hits(y[a,0],spans(text(s))),'local best on train',names[k],'test gain',round(float(te[k,0]-raw[cut:].mean()),5))
# Positive control: encrypt solved p57 with fixed J2 clock, explicitly choose F marker positions from plaintext, retain F, reject accidental ciphertext F by using provided markers for this control.
plain=decode(17); m=plain==0; f=np.cumsum(m)-m; k=K[names.index('J2'),:len(plain)]; sh=np.choose(f%3,[-C13[k%13],-D8[k%8]+C13[k%13]-1,-D8[k%8]]); enc=np.where(m,plain,(plain-sh)%29); recovered=np.where(m,enc,(enc+sh)%29)
print('Planted J2 exact recovery with supplied marker positions',np.array_equal(recovered,plain),'accidental ciphertext F',int(sum((enc==0)&~m)))
# Independent scoring at F-free trigrams: retaining literal F can bias score.
x,cut,y,tr,te,full,raw=results(15);mask=(x[:-2]!=0)&(x[1:-1]!=0)&(x[2:]!=0)&(np.arange(len(x)-2)>=cut);v=score(y)[...,mask].mean(-1);print('Hollow F-free heldout gains ordinary and train-selected',float(v[0,0]-raw[mask].mean()),float(v[a,0]-raw[mask].mean()))
