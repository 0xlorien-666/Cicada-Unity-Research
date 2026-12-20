# R65 — How much of the cicada displacement survives rasterization?

[Script](r65/test.py) and [output](r65/log.txt). Run python r65/test.py from research with R64 inputs, Ghostscript 10.05.1, Pillow and NumPy. Zero-based coordinates. Exploratory reconstruction using known positions.

Both originals specify 400 dpi. The R64 fitted image origins differ by (+66,+67). At 400 dpi a 12 pt diagonal step along each axis means 66⅔ px per axis. Nearest rounding allows different pixel displacements. For x the move must lie between 65 and 67 px, and for y between 66 and 68 px. Equal steps can therefore lie between 66 and 67 px (11.88–12.06 pt), assuming independent starting phases.

I placed the archival raster 216 pt wide at (108.30,64.08) pt from bottom left on a 432 × 648 pt sheet, then moved it (+12,−12) pt. The test start was chosen from R64. Grayscale <128 ink bounds match both originals exactly, inclusive (638,2712)–(1758,3103) and (704,2779)–(1824,3170). Both synthetic JPEGs have the same decoded RGB as a second pair using start (108.36,64.08) and move (+11.88,−12.06) pt. Comparing synthetic against original crops gives Pearson .99813 each. JPEG quantization matches, ICC differs. Columns after bounds are correlation, MAE, quantization equality and ICC equality. Small start changes in the log move one edge by a pixel on p55. This is an existence demonstration. Neither the authoring program nor the original coordinates are known.

At gray <210 and <240 the p55 tree centers at x1199.5 and ends at y2449. Even with <250 it ends at 2454. That leaves 60–65 blank rows before the unmoved logo box. No overlap required a move. R62 margin controls and the centered tree favor local placement. The shift's direction and purpose remain unknown.
