from PIL import Image
import numpy as np
a=np.array(Image.open('r64/old.jpg').convert('L').resize((1200,729),Image.Resampling.BILINEAR))
b=np.array(Image.open('r56/p55.jpg').convert('L').crop((668,2582,1868,3311)))
y,x=np.where(a<128)
print('ink box relative to resized image',x.min(),x.max(),y.min(),y.max())
print('predicted x1824 y positions',y[x==1156]+2582)
s=np.s_[210:274,1156:1164]
print('differing mask pixels at R62 box',np.count_nonzero((a[s]<128)^(b[s]<128)))
print('intensities 2816..2820',a[234:239,1156],b[234:239,1156])
