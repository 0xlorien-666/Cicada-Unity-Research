import numpy as np, scipy.signal as s, subprocess
from pathlib import Path
p=Path(__file__).parent.parent/'761.MP3'
x=np.frombuffer(subprocess.check_output(['ffmpeg','-v','error','-i',str(p),'-f','f32le','-acodec','pcm_f32le','-']),dtype=np.float32).reshape(-1,2)
fs=44100
# Same band and fit/holdout windows as the published Interconnectedness comparison.
for channel,raw in [('left',x[:,0]),('mid',x.mean(axis=1)),('side',(x[:,0]-x[:,1])/2)]:
 y=s.sosfiltfilt(s.butter(5,[3500,9000],btype='bandpass',fs=fs,output='sos'),raw).astype(np.float32)
 a=round(2.25*fs); n=2*fs; t=y[a:a+n].copy(); t-=t.mean()
 z=y[-30*fs:]; offset=len(y)-len(z)
 c=s.fftconvolve(z,t[::-1],mode='valid')
 zz=np.r_[0,np.cumsum(z.astype(np.float64)**2)]; zs=np.r_[0,np.cumsum(z.astype(np.float64))]; energy=zz[n:]-zz[:-n]-(zs[n:]-zs[:-n])**2/n
 r=c/np.sqrt(np.maximum(energy,1e-30)*np.dot(t,t)); i=int(np.argmax(abs(r))); lag=offset+i-a
 print(channel,'best ending fit corr',float(r[i]),'lag samples',lag,'seconds',lag/fs)
 for start in [0.25,4.25,6.25]:
  b=round(start*fs); u=y[b:b+n]; v=y[b+lag:b+lag+n]
  if len(v)==n: print(' heldout',start,'corr',float(np.corrcoef(u,v)[0,1]))
  else: print(' heldout',start,'unavailable')
