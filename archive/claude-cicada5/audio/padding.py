"""Do the MP3 padding bits follow the encoder's deterministic rule (no room for hidden bits) or deviate?
For CBR 192 kb/s at 44.1 kHz the frame is 626.938... bytes; LAME pads to keep the running total exact.
Test every starting phase of the remainder; report mismatches of the best phase."""
import numpy as np
pad=np.array([int(l.split()[1]) for l in open('frames.txt')])
num=144000*192; den=44100   # bytes per frame = num/den
best=None
for r0 in range(den):
    r=r0; exp=[]
    for _ in range(len(pad)):
        r+=num%den
        if r>=den: r-=den; exp.append(1)
        else: exp.append(0)
    mism=int((np.array(exp)!=pad).sum())
    if best is None or mism<best[0]: best=(mism,r0)
    if mism==0: break
print("padding mismatches vs deterministic rule (best phase): %d of %d frames (phase %d)"%(best[0],len(pad),best[1]))
