"""Spectrograms (STFT) of 761.mp3: Left, Right, Mid (L+R)/2, Side (L-R)/2, full track, 0-22 kHz, log magnitude.
Also a high-band view (12-22 kHz) and a low-band view (0-1.5 kHz) where images/tones are usually hidden.
Output PNGs for visual inspection; also global averaged spectrum peaks for each channel."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.signal import stft, find_peaks
x=np.fromfile('pcm.f32',np.float32).reshape(-1,2); sr=44100
ch={"left":x[:,0],"right":x[:,1],"mid":(x[:,0]+x[:,1])/2,"side":(x[:,0]-x[:,1])/2}
print("samples",len(x),"duration %.2fs"%(len(x)/sr)," RMS:",{k:float(np.sqrt((v**2).mean())) for k,v in ch.items()})
def plot(sig,name,fmin,fmax,n=4096,hop=1024,vmin=-120):
    f,t,Z=stft(sig,sr,nperseg=n,noverlap=n-hop); m=(f>=fmin)&(f<=fmax); D=20*np.log10(np.abs(Z[m])+1e-12)
    plt.figure(figsize=(16,6)); plt.imshow(D,origin='lower',aspect='auto',extent=[t[0],t[-1],f[m][0],f[m][-1]],cmap='magma',vmin=max(vmin,D.max()-100),vmax=D.max())
    plt.colorbar(label='dB'); plt.xlabel('s'); plt.ylabel('Hz'); plt.title(f"761.mp3 {name} {fmin}-{fmax} Hz"); plt.tight_layout(); plt.savefig(f"spec_{name}_{fmin}_{fmax}.png",dpi=80); plt.close()
for k,v in ch.items(): plot(v,k,0,22050)
plot(ch["side"],"side",12000,22050); plot(ch["mid"],"mid",12000,22050); plot(ch["mid"],"mid",0,1500,n=16384,hop=2048)
for k,v in ch.items():
    F=np.abs(np.fft.rfft(v*np.hanning(len(v)))); f=np.fft.rfftfreq(len(v),1/sr)
    dB=20*np.log10(F+1e-9); pk,_=find_peaks(dB,distance=200,prominence=20)
    top=pk[np.argsort(-dB[pk])[:12]]
    print(f"{k:5s} top spectral peaks (Hz): "+", ".join(f"{f[i]:.2f}" for i in sorted(top))+f" | energy above 16 kHz: {(F[f>16000]**2).sum()/(F**2).sum():.2e}")
