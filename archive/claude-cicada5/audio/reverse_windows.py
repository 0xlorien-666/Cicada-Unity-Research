"""Windowed backmasking check (Whisper 'small', 8-s windows every 4 s, each transcribed independently, so one
hallucination can't snowball). Positive control first: a reversed spoken sentence planted at 60 s at -6/-12/-18 dB
must read back correctly when the track is reversed. Then the real track: forward vs reversed, mid and side."""
import numpy as np, subprocess, whisper, sys
def load(p,ch="mid"):
    x=np.frombuffer(subprocess.run(["ffmpeg","-loglevel","error","-i",p,"-ac","2","-ar","16000","-f","f32le","-"],capture_output=True).stdout,np.float32).reshape(-1,2)
    return ((x[:,0]+x[:,1])/2 if ch=="mid" else (x[:,0]-x[:,1])/2).copy()
M=whisper.load_model("small")
def scan(sig,label,only=None):
    out=[]
    for a in np.arange(0,len(sig)/16000-8,4):
        if only and not(only[0]<=a<=only[1]): continue
        w=sig[int(a*16000):int((a+8)*16000)]; w=w/ (np.abs(w).max()+1e-9)*0.9
        r=M.transcribe(w.astype(np.float32),language="en",temperature=0,condition_on_previous_text=False)
        for s in r["segments"]:
            if s["no_speech_prob"]<0.6 and s["avg_logprob"]>-1.0 and len(s["text"].strip())>3: out.append((round(a,1),round(s["no_speech_prob"],2),round(s["avg_logprob"],2),s["text"].strip()[:70]))
    print(f"== {label}: {len(out)} window hits"); [print("   ",o) for o in out[:25]]
    return out
mus=load("/tmp/761.mp3"); sp=np.frombuffer(subprocess.run(["ffmpeg","-loglevel","error","-i","/tmp/speech.mp3","-ac","1","-ar","16000","-f","f32le","-"],capture_output=True).stdout,np.float32)
rms=np.sqrt((mus[60*16000:70*16000]**2).mean())
for db in ([] if "--real" in sys.argv else (-6,-12,-18)):
    x=mus.copy(); s=sp[::-1]*(rms*10**(db/20)/np.sqrt((sp**2).mean())); x[60*16000:60*16000+len(s)]+=s
    rev=x[::-1].copy(); t0=len(rev)/16000-60-len(s)/16000
    scan(rev,f"CONTROL planted {db} dB (expected near {t0:.0f} s)",only=(t0-8,t0+len(s)/16000))
if "--real" in sys.argv:
    for ch in ("mid","side"):
        v=load("/tmp/761.mp3",ch); scan(v[::-1].copy(),f"{ch} REVERSED"); scan(v,f"{ch} FORWARD")
