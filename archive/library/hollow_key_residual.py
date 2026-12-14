from pathlib import Path
import numpy as np
from sympy import primerange
R=Path(__file__).parent
exec((R/'hollow_mask_reconstruction.py').read_text().split('def rank')[0])
ids=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel()[::-1];u,v=r[ids].reshape(2,64);q=(v+2*u)%29;k=q*10%29
# If plaintext layers are scaled by -2 but share an additive key, then K=(B+2A)/3.
# Candidate clocks are fixed before phase selection. Test first 32 positions, hold out last 32.
pr=np.array(list(primerange(2,150000)));seqs={'prime minus one':(pr-1)%29,'prime':pr%29,'prime ordinal':np.arange(1,len(pr)+1)%29}
a=np.zeros(24391,int);a[:3]=[1,0,0]
for i in range(24388):a[i+3]=(-3*a[i]+11*a[i+1]-6*a[i+2])%29
assert np.array_equal(a[-3:],a[:3]);seqs['cube recurrence']=a[:24388]
clocks={'compressed':np.arange(64),'physical distance':ids[0]-ids[:64]}
for name,seq in seqs.items():
 for mode,clk in clocks.items():
  for direction in (1,-1):
   if name=='cube recurrence':phase=np.arange(len(seq));ix=(phase[:,None]+direction*clk)%len(seq)
   else:
    phase=np.arange(max(0,int(clk.max()) if direction==-1 else 0),min(10000,len(seq)-int(clk.max()) if direction==1 else len(seq)));ix=phase[:,None]+direction*clk
   eq=seq[ix]==k;train=eq[:,:32].sum(1);test=eq[:,32:].sum(1);j=train.argmax();print(name,mode,direction,'phase',phase[j],'train',train[j],'held',test[j],'max total retrospectively',eq.sum(1).max(),'ties',sum(train==train[j]))
# Direct recurrence in compressed ordering or reversed ordering: exact relation must hold at all 61 positions.
for label,t in [('forward',k),('reverse',k[::-1])]:print('cubic recurrence residual',label,int(sum((t[3:]+6*t[2:-1]-11*t[1:-2]+3*t[:-3])%29==0)),61)
