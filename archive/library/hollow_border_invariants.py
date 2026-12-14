from pathlib import Path
from PIL import Image
import numpy as np
from itertools import permutations
R=Path(__file__).parent
im=np.asarray(Image.open(R/'hollow_dot_pair.png').convert('L'),float)
# Manually selected non-overlapping windows around each visible dot; order top, left, right, lower right, lower left.
l0=np.array([[183,73],[124,116],[239,118],[229,188],[150,201]])
r0=np.array([[517,73],[576,116],[461,118],[471,188],[550,201]])
def centers(guess):
 out=[]
 for x,y in guess:
  X,Y=np.meshgrid(np.arange(x-30,x+31),np.arange(y-30,y+31));v=im[Y,X]; w=(255-v)*(v<249);w*=((X-x)**2+(Y-y)**2<=29**2);out.append([(X*w).sum()/w.sum(),(Y*w).sum()/w.sum()])
 return np.array(out)
l=centers(l0);r=centers(r0);s=[1,2,3];h=[0,4];print('left',l.round(2).tolist(),'right',r.round(2).tolist());print('crop resolution',im.shape)
# fit the reflection axis and vertical translation from the three solid pairs; do not use hollow dots to fit.
t=(l[s]-r[s]*[-1,1]).mean(0);pred=r*[-1,1]+t;err=np.linalg.norm(pred-l,axis=1);print('reflection from three filled pairs',t,'solid residual',err[s],'hollow residual',err[h],'relative to dot diameter 48')
# Full affine fit using the same three known points as control; two held-out dots predicted.
X=np.c_[r,np.ones(5)];M=np.linalg.solve(X[s],l[s]);pred2=X@M;print('affine heldout errors',np.linalg.norm(pred2[h]-l[h],axis=1))
# Compare shape with independent p56 measured dot centroids, archived from original scan.
# Similarity and affine on all permutations; relative RMS error as fraction of target RMS radius.
import re,ast
text=(R/'cicada_dot_spatial_results.txt').read_text();q=np.array(ast.literal_eval(re.search(r'p56 actual centroids (\[.*\])',text).group(1)))
def fit_similarity(a,b):
 a=a-a.mean(0);b=b-b.mean(0);u,s,v=np.linalg.svd(a.T@b);m=u@v;scale=s.sum()/np.sum(a*a);return np.sqrt(np.sum((a@ m*scale-b)**2)/np.sum(b*b))
print('best normalized similarity error: border right versus p56',min(fit_similarity(r,q[list(p)]) for p in permutations(range(5))))
print('normalized similarity error border mirror partners',fit_similarity(r,l))
