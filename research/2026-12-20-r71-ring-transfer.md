# R71 — Does the edge shading predict the pale rings?

Run python r71/test.py and python r71/scan.py from research with R70 and R56–57 page images. [Fit](r71/test.py), [output](r71/results.txt), [scan](r71/scan.py), [output](r71/scan.txt).

Compare darkness D=255 minus grayscale in radius 17 at each known left ring with reflected solid partner. Fit a scalar multiplying D(1−D/255) on the upper spot, evaluate on the lower. R² .7377 vs .5461 for a Gaussian ring around an area-equivalent circle, .5448 for a Gaussian ring around the binary boundary and −.0415 for a faded solid. Reverse transfer .7181 vs .5809 for circle. The three other dots correlate above .99998 across sides. Both rings already inspected in R70, so this is descriptive. An unscaled erasure model gives about twice the observed integrated darkness. No particular editing command identified.

Separate scan uses no dot coordinates. In outer 570 pixels either side, retain darkness >10 with no pixel of darkness ≥80 within eight pixels in either axis. Group via 5×5 dilation and 8-connectivity, count original pixels. The two largest botanical left clusters are the rings (164 and 136). Next 7. Same for repeated copies. Spiral controls p3–7 max 19. Threshold 15 keeps both clear outliers. This comparison concerns two designs and excludes traces very close to heavy ink.

Interpretation: selective lightening or removal of two fills is plausible. The spots are a stronger visual case for a shared five-position template than for independent three- and five-dot designs. The parable comparison remains interpretive.
