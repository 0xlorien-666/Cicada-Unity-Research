"""Plot page 7 with its five dots and the unique ellipse through them."""
import sys,glob,numpy as np; sys.path.insert(0,'../fold')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from PIL import Image; from dots import dots
im=Image.open(glob.glob("/home/claude/up/tools/cicada_tools-main/liber_primus/*/7.jpg")[0]).convert('L')
P=dots(7); x,y=P[:,0],P[:,1]; M=np.c_[x*x,x*y,y*y,x,y,np.ones(5)]; A,B,C,D,E,F=np.linalg.svd(M)[2][-1]
X,Y=np.meshgrid(np.arange(0,2400,4),np.arange(2500,3500,4)); Z=A*X*X+B*X*Y+C*Y*Y+D*X+E*Y+F
fig,ax=plt.subplots(figsize=(5,7.5)); ax.imshow(im,cmap='gray'); ax.contour(X,Y,Z,[0],colors='tab:red',linewidths=2)
ax.scatter(x,y,s=30,c='tab:red'); ax.set_axis_off(); ax.set_title("Page 7: the one ellipse through the five dots\n(major axis horizontal, axis ratio ≈ 2.69)",fontsize=10)
plt.tight_layout(); plt.savefig('page7_ellipse.png',dpi=110)
