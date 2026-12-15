"""Picture-driven test: the dot figures show pages flipped left-right / top-bottom.
Maybe a page must be READ flipped (right-to-left, bottom-to-top, or both) before the normal decrypt.
Re-run the stream battery (890 streams) and the 18,835 word keys on every unsolved page in the 3 flipped
reading orders. Positive control: solved page 56 text read normally must still be detected."""
import sys,numpy as np; sys.path.insert(0,'..')
from gp import _eng_to_idx; from fast import qs; from load_pages import pages; from fold_test import orient
from streams import all_streams; from wordfreq import top_n_list
P=pages(); S=all_streams(); K=np.array(list(S.values())); KN=list(S)
words=list(dict.fromkeys("HERMES POIMANDRES NOUS DIVINITY CIRCUMFERENCE INSTAR".split()+[w.upper() for w in top_n_list("en",20000) if w.isalpha() and 3<=len(w)<=12]))
W=160; WK=np.array([[k[i%len(k)] for i in range(W)] for k in (_eng_to_idx(w) for w in words)])
best=(-99,None); hits=[]
for n in range(56):
    for o in (1,2,3):
        c=np.array([x for l in orient(P[n]["lines"],o) for x in l],dtype=int)
        if len(c)<60: continue
        for keys,names,mat in (("stream",KN,K[:,:len(c)]),("word",words,WK[:,:min(W,len(c))])):
            cc=c[:mat.shape[1]]
            for m,Pm in (("c-k",cc-mat),("c+k",cc+mat),("inv-k",28-cc-mat),("inv+k",28-cc+mat)):
                f,w=qs(Pm%29); i=int(w.argmax())
                if w[i]>best[0]: best=(float(w[i]),(n,o,keys,names[i],m))
                hits+= [(n,o,names[j],m,float(w[j])) for j in np.where(w>-6.0)[0]]
print("pages 0-55 x 3 flipped orders; best window score",best,"| hits >-6.0:",len(hits))
