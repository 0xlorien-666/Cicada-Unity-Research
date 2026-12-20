# R70 — Two faint rings at the predicted left positions

Run python r70/test.py and python r70/rings.py from research with R56–57 images. [Measurements](r70/log.txt), [rim controls](r70/rings.txt), [geometry](r70/test.py), [controls](r70/rings.py).

R69 counted black components. Revisiting the unthresholded image changes the interpretation. The predicted left spots at (395.5,1476.5) and (379.5,1540) have white cores and very faint rims. Reflect the right across x1199.5, threshold darkness ≥128 within radius 17 and take pixels within two Euclidean pixels of opposite membership. Core radius <5. Darkness = 255 minus grayscale. Mean left core 0.05/0.141, rim 13.275/13.212, exterior over four pixels outside mask within radius 17 0.164/0.220. All four copies agree because this area is repeated.

Page 55 within radius 17, 165/168 and 156/156 pixels darker than 10 relative to white are on predicted rims. Every 30 degree sector contains a rim pixel with darkness >15. Both mirrored contours rank first out of 121 relative shifts ±5 in both directions, comparing mean darkness clipped at 45. This does not require continuous contours. Five right centres approximate a pentagon (RMS error 2.73 px at radius 32.71).

The template preserves five locations each side, differing in fill. Compatible with removal of two filled dots leaving antialiased edges. No proof of editing order or intent. The page 57 parable's circumference language is a thematic comparison only.
