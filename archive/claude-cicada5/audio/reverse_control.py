"""Positive control for reverse_speech.py: plant a REVERSED spoken sentence into the music at 60 s (at -6, -12 and
-18 dB relative to the music's RMS), then play the whole track reversed and run the same Whisper settings.
Shows how loud a backmasked phrase must be for this check to catch it."""
import numpy as np, subprocess, whisper
def load(p): return np.frombuffer(subprocess.run(["ffmpeg","-loglevel","error","-i",p,"-ac","1","-ar","16000","-f","f32le","-"],capture_output=True).stdout,np.float32)
mus=load("/tmp/761.mp3").copy(); sp=load("/tmp/speech.mp3")
m=whisper.load_model("base"); rms=np.sqrt((mus[60*16000:70*16000]**2).mean())
for db in (-6,-12,-18,-24):
    x=mus.copy(); s=sp[::-1]*(rms*10**(db/20)/np.sqrt((sp**2).mean())); x[60*16000:60*16000+len(s)]+=s
    r=m.transcribe(x[::-1].copy()/np.abs(x).max()*0.9,language="en",temperature=0,condition_on_previous_text=False)
    keep=[sg for sg in r["segments"] if 90<sg["start"]<112]
    print(f"planted at {db} dB: segments 90-112 s (no filter): "+" | ".join(f"{sg['start']:.0f}s ns={sg['no_speech_prob']:.2f} lp={sg['avg_logprob']:.2f} '{sg['text'].strip()[:60]}'" for sg in keep))
