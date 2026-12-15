"""Is any part of 761 a musical palindrome (sounds the same reversed) - fitting 761 <-> 167?
Features every 0.25 s: 12-bin chroma (pitch classes, A=435-tuned grid) and onset strength. For each centre c and
half-span k: palindrome score P(c) = mean over k=1..K of similarity(x[c-k], x[c+k]) (K = 40 frames = 10 s).
Compare with the ordinary repetition score at the same distances, and with a circularly-shifted null."""
import numpy as np, subprocess
from scipy.signal import stft
x=np.frombuffer(subprocess.run(["ffmpeg","-loglevel","error","-i","/tmp/761.mp3","-ac","1","-ar","22050","-f","f32le","-"],capture_output=True).stdout,np.float32).astype(np.float64)
sr=22050; hop=int(0.25*sr); f,t,Z=stft(x,sr,nperseg=8192,noverlap=8192-hop); A=np.abs(Z)
m=(f>55)&(f<2000); pc=np.round(12*np.log2(f[m]/434.7)).astype(int)%12
C=np.zeros((12,A.shape[1]))
for i in range(12): C[i]=A[m][pc==i].sum(0)
C=C/(np.linalg.norm(C,axis=0,keepdims=True)+1e-12)
E=np.log(A[(f>100)&(f<8000)].sum(0)+1e-9); onset=np.maximum(0,np.diff(E,prepend=E[0])); on=(onset-onset.mean())/onset.std()
K=40; n=C.shape[1]
def pal(Xsim):
    s=np.full(n,np.nan)
    for c in range(K,n-K): s[c]=np.mean([Xsim(c-k,c+k) for k in range(1,K+1)])
    return s
chroma_sim=lambda a,b:float(C[:,a]@C[:,b])
P=pal(chroma_sim)
Rep=np.full(n,np.nan)
for c in range(K,n-K): Rep[c]=np.mean([chroma_sim(c-k,c+2*K-k) if c+2*K-k<n else np.nan for k in range(1,K+1)])
rng=np.random.default_rng(0); null=[]
for _ in range(200):
    sh=rng.integers(K,n-K); Cs=np.roll(C,sh,1); null.append(np.nanmax([np.mean([float(C[:,c-k]@Cs[:,c+k]) for k in range(1,K+1)]) for c in range(K,n-K,8)]))
c=int(np.nanargmax(P)); print(f"chroma palindrome score: max {np.nanmax(P):.3f} at {t[c]:.1f} s (median {np.nanmedian(P):.3f}); null max (shifted) mean {np.mean(null):.3f} 95% {np.percentile(null,95):.3f}")
Po=pal(lambda a,b:on[a]*on[b]); c2=int(np.nanargmax(Po)); print(f"rhythm (onset) palindrome score: max {np.nanmax(Po):.3f} at {t[c2]:.1f} s (median {np.nanmedian(Po):.3f})")
# whole-track symmetry: correlation of onset envelope with its reverse, at every alignment
xc=np.correlate(on,on[::-1],'full')/len(on); j=int(np.argmax(xc)); print(f"whole-track onset vs reversed: best correlation {xc[j]:.3f} at centre {(j-len(on)+1)/2*0.25+len(on)*0.125:.1f} s")
