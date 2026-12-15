"""Tuning of the music: deviation (cents) of spectral peaks from the A=440 equal-tempered grid, pooled over the
track (circular mean over 100-cent cycle, Rayleigh test). Also the drone's fundamental from its harmonic series."""
import numpy as np
from scipy.signal import stft, find_peaks
x=np.fromfile('pcm.f32',np.float32).reshape(-1,2).astype(np.float64); sr=44100; mid=(x[:,0]+x[:,1])/2
f,t,Z=stft(mid,sr,nperseg=32768,noverlap=32768-8192); A=np.abs(Z)
devs=[];w=[]
for j in range(A.shape[1]):
    s=A[:,j]; m=(f>60)&(f<2000); pk,_=find_peaks(s,prominence=s[m].max()*0.05)
    pk=[p for p in pk if 60<f[p]<2000 and 1<p<len(f)-1]
    for p in pk:
        a,b,c=np.log(s[p-1:p+2]+1e-20); d=0.5*(a-c)/(a-2*b+c); fr=f[p]+d*(f[1]-f[0])   # parabolic interpolation
        cents=1200*np.log2(fr/440.0); devs.append(((cents+50)%100)-50); w.append(s[p])
devs=np.array(devs); w=np.array(w); ang=devs/100*2*np.pi
C=(w*np.cos(ang)).sum()/w.sum(); Sn=(w*np.sin(ang)).sum()/w.sum(); mean=np.arctan2(Sn,C)/(2*np.pi)*100; R=np.hypot(C,Sn)
n=len(devs); Rz=n*R**2
print(f"peaks used {n}; weighted circular-mean deviation {mean:+.1f} cents from A440 grid; resultant length {R:.3f} (Rayleigh z {Rz:.0f})")
print(f"implied reference pitch A4 = {440*2**(mean/1200):.2f} Hz")
seg=mid[20*sr:100*sr]; F=np.abs(np.fft.rfft(seg*np.hanning(len(seg)))); ff=np.fft.rfftfreq(len(seg),1/sr)
est=[]
for k in range(1,9):
    m=(ff>68.6*k-3)&(ff<68.6*k+3); est.append(ff[m][np.argmax(F[m])]/k)
print("drone harmonics -> f0 estimates:",[round(e,3) for e in est]," median %.3f Hz"%np.median(est))
