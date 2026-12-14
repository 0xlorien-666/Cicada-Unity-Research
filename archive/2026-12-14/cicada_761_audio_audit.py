#!/usr/bin/env python3
"""Run with python cicada_761_audio_audit.py ORIGINAL.mp3 --out audit_761.
Requires ffmpeg, ffprobe, numpy, scipy, matplotlib. No network access.
Measurements are exploratory; compare matched controls before claiming encoding.
"""
import argparse, hashlib, json, subprocess, pathlib, math
import numpy as np
from scipy import signal
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument('audio');ap.add_argument('--out',default='audit_761');args=ap.parse_args()
    p=pathlib.Path(args.audio); out=pathlib.Path(args.out);out.mkdir(parents=True,exist_ok=True)
    data=p.read_bytes(); meta=json.loads(subprocess.check_output(['ffprobe','-v','error','-show_format','-show_streams','-of','json',str(p)]));
    a=next(s for s in meta['streams'] if s['codec_type']=='audio');fs=int(a['sample_rate']);nc=int(a['channels']);
    pcm=np.frombuffer(subprocess.check_output(['ffmpeg','-v','error','-i',str(p),'-map','0:a:0','-f','f32le','-acodec','pcm_f32le','-']),dtype='<f4').reshape(-1,nc)
    r={'file':p.name,'sha256':hashlib.sha256(data).hexdigest(),'bytes':len(data),'metadata':meta,'decoded_samples_per_channel':len(pcm),'duration_decoded':len(pcm)/fs,'sample_rate':fs,'channels':nc}
    if nc>=2:
        l,rr=pcm[:,0],pcm[:,1];mid=(l+rr)/2;side=(l-rr)/2;r['stereo_correlation']=float(np.corrcoef(l,rr)[0,1]);ch={'left':l,'right':rr,'mid':mid,'side':side}
    else:ch={'mono':pcm[:,0]}
    r['measurements']={};
    for name,x in ch.items():
        nfft=8192; f,w=signal.welch(x,fs=fs,nperseg=nfft); peaks,_=signal.find_peaks(w);peaks=peaks[np.argsort(w[peaks])[-15:][::-1]]; total=np.trapezoid(w,f)
        # Envelope and periodicity independent of sample-rate harmonic content.
        hop=max(1,fs//100); count=len(x)//hop;env=np.sqrt(np.mean(x[:count*hop].reshape(count,hop)**2,axis=1));ef=fs/hop
        if len(env)>32:
            fe,we=signal.welch(env-env.mean(),fs=ef,nperseg=min(4096,len(env)));pe,_=signal.find_peaks(we);pe=pe[(fe[pe]>=.1)&(fe[pe]<=20)];pe=pe[np.argsort(we[pe])[-12:][::-1]]
            env_peaks=[[float(fe[i]),float(we[i])] for i in pe]
        else:env_peaks=[]
        # Three sample-phase energy classes: descriptive only, not a cryptographic test.
        phases=[float(np.mean(x[i::3]**2)) for i in range(3)]
        r['measurements'][name]={'rms':float(np.sqrt(np.mean(x*x))),'peak_abs':float(np.max(np.abs(x))),'three_sample_phase_mean_squares':phases,'spectral_peaks_hz_psd':[[float(f[i]),float(w[i])] for i in peaks],'envelope_peaks_hz_psd':env_peaks,'band_energy_fraction':{f'{lo}-{hi}Hz':float(np.trapezoid(w[(f>=lo)&(f<hi)],f[(f>=lo)&(f<hi)])/max(total,1e-30)) for lo,hi in [(0,500),(500,2000),(2000,10000),(10000,15000),(15000,16100),(16100,18600),(18600,fs/2)] if hi>lo}}
        f2,t,z=signal.stft(x,fs=fs,nperseg=2048,noverlap=1024);db=20*np.log10(np.maximum(abs(z),1e-10));fig,ax=plt.subplots(figsize=(13,5));ax.pcolormesh(t,f2,db,shading='auto',vmin=float(db.max()-85),vmax=float(db.max()));ax.set(title=f'{name} spectrogram (dB relative to digital full scale)',xlabel='seconds',ylabel='Hz');fig.tight_layout();fig.savefig(out/f'{name}_spectrogram.png',dpi=140);plt.close(fig)
    if nc>=2:
        f,coh=signal.coherence(pcm[:,0],pcm[:,1],fs=fs,nperseg=8192);_,cross=signal.csd(pcm[:,0],pcm[:,1],fs=fs,nperseg=8192);np.savetxt(out/'stereo_phase.csv',np.column_stack([f,coh,np.angle(cross)]),delimiter=',',header='frequency_hz,coherence,cross_phase_rad',comments='')
    # Byte signature candidates must be validated before inferring hidden payloads.
    sigs={'JPEG_SOI':b'\xff\xd8\xff','PNG':b'\x89PNG\r\n\x1a\n','ZIP':b'PK\x03\x04','PDF':b'%PDF-','Ogg':b'OggS','ID3':b'ID3'}
    r['signature_candidates']={k:[i for i in range(len(data)) if data.startswith(v,i)][:100] for k,v in sigs.items()}
    if data[:3]==b'ID3' and len(data)>=10:r['id3v2_header_plus_payload_bytes']=10+sum((data[6+i]&127)<<(7*(3-i)) for i in range(4))
    r['limitations']=['Raw byte signatures can occur by chance in compressed audio.','Three-sample phase statistics are descriptive and may reflect ordinary signal/codec behavior.','No conclusion about 761.mp3 can be drawn from a retuned derivative alone.','No MP3 frame side-information or steganography decoder is implemented here; use a separate frame parser.']
    (out/'audit.json').write_text(json.dumps(r,indent=2));print(out/'audit.json')
if __name__=='__main__':main()
