"""Zoom on the non-musical features: (a) the steady faint line near 15.6 kHz (whole track) and a fainter one near
7.8 kHz, (b) the opening 0-4 s blob (5-7 kHz and ~1.3 kHz). Exact frequencies from a long high-resolution FFT,
and the line's amplitude over time (an on/off pattern would mean data)."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.signal import stft
x=np.fromfile('pcm.f32',np.float32).reshape(-1,2); sr=44100; mid=(x[:,0]+x[:,1])/2; side=(x[:,0]-x[:,1])/2
seg=mid[int(5*sr):int(160*sr)]; F=np.abs(np.fft.rfft(seg*np.hanning(len(seg)))); f=np.fft.rfftfreq(len(seg),1/sr)
for lo,hi in ((15000,16500),(7500,8200),(31000/2,16000)):
    m=(f>lo)&(f<hi); i=np.argmax(F[m]); fr=f[m][i]; nb=np.median(F[m]); print(f"strongest line {lo}-{hi} Hz: {fr:.3f} Hz, {20*np.log10(F[m][i]/nb):.1f} dB above local median")
# envelope of the ~15.6 kHz line over time
fz,t,Z=stft(mid,sr,nperseg=8192,noverlap=8192-2048)
for target in (15625.0,15734.0,7812.5):
    k=np.argmin(abs(fz-target)); env=20*np.log10(np.abs(Z[k-1:k+2]).max(0)+1e-12); nb=20*np.log10(np.median(np.abs(Z[k+8:k+30]),0)+1e-12)
    print(f"bin {fz[k]:.1f} Hz: median line-to-neighbour {np.median(env-nb):.1f} dB; present (>10 dB) in {(env-nb>10).mean()*100:.0f}% of frames")
plt.figure(figsize=(16,7))
plt.subplot(2,1,1); k=np.argmin(abs(fz-15625)); plt.plot(t,20*np.log10(np.abs(Z[k])+1e-12)); plt.title("level of the ~15.6 kHz bin over time"); plt.ylabel("dB")
f2,t2,Z2=stft(mid[:int(5*sr)],sr,nperseg=2048,noverlap=2048-128); D=20*np.log10(np.abs(Z2)+1e-12)
plt.subplot(2,1,2); plt.imshow(D,origin='lower',aspect='auto',extent=[0,t2[-1],0,f2[-1]],cmap='magma',vmin=D.max()-90); plt.title("opening 0-5 s, mid, full band"); plt.ylabel("Hz")
plt.tight_layout(); plt.savefig("zoom_lines_opening.png",dpi=80)
