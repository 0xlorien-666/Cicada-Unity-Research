"""Second look for pictures/text in the spectrum: (a) sub-bass 0-400 Hz with long windows, mid & side;
(b) side channel 0-6 kHz with per-frequency whitening (divide by each bin's median) so faint shapes stand out;
(c) opening burst 0.3-4.3 s, 4-8 kHz, whitened, high time resolution; (d) log-frequency view of the whole mid."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.signal import stft
x=np.fromfile('pcm.f32',np.float32).reshape(-1,2).astype(np.float64); sr=44100; mid=(x[:,0]+x[:,1])/2; side=(x[:,0]-x[:,1])/2
def S(sig,n,hop): f,t,Z=stft(sig,sr,nperseg=n,noverlap=n-hop); return f,t,np.abs(Z)
fig,ax=plt.subplots(4,1,figsize=(16,20))
f,t,A=S(mid,32768,4096); m=f<400; ax[0].imshow(20*np.log10(A[m]+1e-12),origin='lower',aspect='auto',extent=[t[0],t[-1],0,400],cmap='magma',vmin=-120); ax[0].set_title("mid 0-400 Hz (32k window)")
f,t,A=S(side,4096,512); m=f<6500; W=A[m]/np.median(A[m],1,keepdims=True); ax[1].imshow(np.log10(W+1e-6),origin='lower',aspect='auto',extent=[t[0],t[-1],0,6500],cmap='gray',vmin=-1,vmax=1.5); ax[1].set_title("side 0-6.5 kHz whitened")
seg=mid[int(0.3*sr):int(4.3*sr)]; f,t,A=S(seg,1024,64); m=(f>4000)&(f<8000); W=A[m]/np.median(A[m],1,keepdims=True); ax[2].imshow(np.log10(W+1e-6),origin='lower',aspect='auto',extent=[0.3,4.3,4000,8000],cmap='gray',vmin=-1,vmax=1); ax[2].set_title("opening burst 4-8 kHz whitened")
f,t,A=S(mid,8192,1024); fl=np.geomspace(30,16000,600); idx=np.searchsorted(f,fl); ax[3].imshow(20*np.log10(A[idx]+1e-12),origin='lower',aspect='auto',extent=[t[0],t[-1],0,600],cmap='magma',vmin=-110); ax[3].set_title("mid, log-frequency 30 Hz-16 kHz")
plt.tight_layout(); plt.savefig("spectro2.png",dpi=60)
