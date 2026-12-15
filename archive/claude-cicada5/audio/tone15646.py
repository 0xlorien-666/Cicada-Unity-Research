"""The steady 15,646 Hz line: is it a carrier with data? (1) fine spectrum +-300 Hz (sidebands = modulation),
(2) frequency stability over time (synth tone vs. analogue whine), (3) complex demodulation -> amplitude & phase
sequences at 100 Hz; check for discrete levels / phase jumps / periodicity. Left vs right too."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.signal import butter, sosfiltfilt
x=np.fromfile('pcm.f32',np.float32).reshape(-1,2).astype(np.float64); sr=44100
for nm,s in (("left",x[:,0]),("right",x[:,1]),("side",(x[:,0]-x[:,1])/2)):
    seg=s[5*sr:160*sr]; F=np.abs(np.fft.rfft(seg*np.hanning(len(seg)))); f=np.fft.rfftfreq(len(seg),1/sr)
    m=(f>15300)&(f<16000); i=np.argmax(F[m]); print(f"{nm:5s}: peak {f[m][i]:.3f} Hz, level {20*np.log10(F[m][i]/len(seg)*2):.1f} dBFS")
mid=(x[:,0]+x[:,1])/2
# frequency stability: peak per 10-s block
for a in range(5,160,15):
    seg=mid[a*sr:(a+10)*sr]; F=np.abs(np.fft.rfft(seg*np.hanning(len(seg)))); f=np.fft.rfftfreq(len(seg),1/sr); m=(f>15500)&(f<15800)
    print(f"  {a:3d}-{a+10:3d}s: peak {f[m][np.argmax(F[m])]:.2f} Hz",end="")
print()
t=np.arange(len(mid))/sr; bb=mid*np.exp(-2j*np.pi*15646.148*t)
sos=butter(6,50,fs=sr,output='sos'); bb=sosfiltfilt(sos,bb.real)+1j*sosfiltfilt(sos,bb.imag); bb=bb[::441]  # 100 Hz
amp=np.abs(bb[500:-300]); ph=np.unwrap(np.angle(bb[500:-300]))
print("amplitude: CV %.2f; phase drift over track %.1f rad; largest phase jump between 10 ms samples %.2f rad"%(amp.std()/amp.mean(),ph[-1]-ph[0],np.abs(np.diff(ph)).max()))
seg=mid[5*sr:160*sr]; F=np.abs(np.fft.rfft(seg*np.hanning(len(seg)))); f=np.fft.rfftfreq(len(seg),1/sr); m=(f>15346)&(f<15946)
plt.figure(figsize=(14,8)); plt.subplot(3,1,1); plt.plot(f[m],20*np.log10(F[m]+1e-12)); plt.title("mid spectrum around 15,646 Hz (5-160 s)")
plt.subplot(3,1,2); plt.plot(np.arange(len(amp))/100+5,amp); plt.title("demodulated amplitude (100 Hz)")
plt.subplot(3,1,3); plt.plot(np.arange(len(ph))/100+5,ph-np.linspace(ph[0],ph[-1],len(ph))); plt.title("demodulated phase (linear trend removed)")
plt.tight_layout(); plt.savefig("tone15646.png",dpi=80)
