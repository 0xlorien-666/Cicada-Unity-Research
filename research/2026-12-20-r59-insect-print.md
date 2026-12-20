# R59 — What is special about the stippled illustration?

Follow-up to R56–58 and historical archive studies. Artwork only. Pinned yo-yo-yo-jbo/cicada_tools 717625c5c742a706149a4aedd4e5e7d4d92fdd71, Liber Primus JPEGs, physical page numbers, same local directories as R57. Git hashes in [grid log](r59/grid.txt). [Initial plan](r59/plan.md). Run grid.py before texture.py and tone.py in the working directory using Python, Pillow, NumPy, SciPy. Generated mask and source images excluded.

## What replicates
[Grid study](r59/grid.py) fixes the p57 transition spacing from R58, fitting a phase per axis per crop. At 0.60 px tolerance, 253/253 distinct horizontal boundary positions and 217/217 vertical positions fit the insect. Ten comparison crops (including p57 printing above it, p26 margin insect and p53/55 cicadas) have 28.0–32.5% per axis. R58 used the insect itself to derive the pitch, so the control distinction is the fresh evidence. Specific to these samples.

## Tight visible ink versus original canvas
The original variable-width reconstruction reproduces every thresholded pixel. Simply nearest-resizing the tight 230×262 image to 958×1092 with Pillow differs at 4037 pixels (0.386%). Exploratory [padding test](r59/bounds.py) searches integer canvas sizes up to 300 additional cells per axis, integer scaled spans near 4.165, round-half-up edge positions and all margin splits. [Log](r59/bounds.txt) gives multiple exact placements on each axis. No unique original dimensions follow.

## Texture and earlier artwork
[Local shuffle](r59/texture.py) uses complete 8×8 or 12×12 blocks, excluding cross-block pairs. See [results](r59/texture.txt). Upper wings outside central stripe have 209 horizontal plus vertical black adjacencies vs 133.64 expected for 8×8 local shuffles. Both axes individually exceed all 5000 draws. Dense strokes create local dependence.

Exploratory [tone control](r59/tone.py) further preserves black count in each class of p26 grayscale darkness within each tile. R57 orientation and map fixed, reused fitted images. Four darkness classes give 181.5 expected, nine give 198.25 (95% shuffle interval 179–218, upper tail .1442). At 12×12 the corresponding fine result is 224 vs 214.27, tail .1914. [Log](r59/tone.txt). The residual depends on how faithfully the control preserves source shading. No unique production method, independent provenance or hidden-message evidence inferred.