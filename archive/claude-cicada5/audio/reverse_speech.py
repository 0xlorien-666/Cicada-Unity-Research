"""Backmasking check: run Whisper (base, English, temperature 0, no conditioning on previous text) on 761.mp3
played forward and REVERSED, for mid, side, left and right. Whisper invents words on music ('hallucination'),
so trust only segments with low no-speech probability AND decent log-probability, and compare forward vs reverse
(and a time-shuffled control) - real backmasked speech should appear only in reverse and be stable across channels."""
import numpy as np, subprocess, whisper
pcm=subprocess.run(["ffmpeg","-loglevel","error","-i","/tmp/761.mp3","-ac","2","-ar","16000","-f","f32le","-"],capture_output=True).stdout
x=np.frombuffer(pcm,np.float32).reshape(-1,2)
V={"mid":(x[:,0]+x[:,1])/2,"side":(x[:,0]-x[:,1])/2,"left":x[:,0],"right":x[:,1]}
m=whisper.load_model("base")
rng=np.random.default_rng(0)
def run(sig,label):
    sig=(sig/np.abs(sig).max()*0.9).astype(np.float32)
    r=m.transcribe(sig,language="en",temperature=0,condition_on_previous_text=False,no_speech_threshold=0.6,logprob_threshold=-1.0)
    keep=[s for s in r["segments"] if s["no_speech_prob"]<0.5 and s["avg_logprob"]>-0.8]
    print(f"\n== {label}: {len(r['segments'])} segments, {len(keep)} confident")
    for s in keep: print(f"   {s['start']:6.1f}-{s['end']:6.1f}s  p(no speech)={s['no_speech_prob']:.2f} logp={s['avg_logprob']:.2f}  {s['text'].strip()[:90]}")
for k,v in V.items():
    run(v,f"{k} FORWARD"); run(v[::-1].copy(),f"{k} REVERSED")
blocks=V["mid"][:len(V['mid'])//16000*16000].reshape(-1,16000); run(blocks[rng.permutation(len(blocks))].ravel(),"mid 1-s blocks SHUFFLED (control)")
