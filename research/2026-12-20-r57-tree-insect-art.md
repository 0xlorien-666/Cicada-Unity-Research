# R57 — tree and insect illustration studies

This follows R56 and the earlier hollow_art_review, which already compared normalized trees and favored filling p55. MASTER_HANDOFF also records p53→55 cicada reuse. All tests here concern illustration history. No rune processing, plaintext claim or claim of authorial intent. Page numbers follow LP2 filenames. Scans from yo-yo-yo-jbo/cicada_tools at 717625c5c742a706149a4aedd4e5e7d4d92fdd71, under liber_primus in sections 007,009,011,012,014,015,017. Run Python scripts from a parent directory with r56 and r57 subdirectories (Pillow, SciPy, NumPy). Git blob hashes follow. Actual scans stay outside this record.

- r56/p2.jpg 2936b21db3e1fc3ead8915185d58cab351dcb566
- r56/p14.jpg 2368c574b645782e8ab8f1a5d0f58d0955cb3025
- r56/p27.jpg b2fc14497a1def3bb20b0c4ab88d50ebd3a036ff
- r56/p32.jpg 1a8fa8978bad0efc088e5ae247ceba69b2f29c27
- r56/p55.jpg ee00cd34013fe3a5c6808650abb6d3206b6f1b13
- r56/p57.jpg 4397143b4df5ad729b00cfd740a74994052f46d2
- r57/p23.jpg feee4eed2a4f6d66456ff5a977f43c7ef297f8eb
- r57/p26.jpg a0be92ee2b6ccda6d2bd6bc39b37d6b061edf8bd
- r57/p40.jpg 83f661b6107587c5d153d6dea3f6bf03090a70bc
- r57/p53.jpg 55791b97f20e57e9f0ffb4f28596712d5db2ed68

## Spatial holdout and artist reconstruction
See plan.md and study.py. Six 400×400 native-pixel crown tiles were withheld one at a time, with a 60px guard band, in fixed 1200×1200 crops. Earlier whole images were familiar. This is a spatial cross-check, with no genuinely unseen drawing. Each model fits contrast and Gaussian blur on the rest of the crown. At darkness threshold 15 the filled p55 mask selected 35 native px Gaussian sigma in every fold. Pooled correlation with p32 was .868 and RMSE 23.50 gray levels, compared with .683 and 34.66 for the outline and .755 and 31.14 for a mirrored fill. At threshold 30 the filled result falls to .756 and one central patch scores .107. Broad form strongly corresponds. Exact branch identities and editing direction unresolved.

## Negative space
Across 14 horizontal scans the target had 17 qualifying gaps, including repeated cuts through some of the same openings. The best intensity model located five within 30px. Fixed sigma 35 control with no contrast fit or tile seams matched 4–5/17 across four variants, versus zero for their reflections. Variable-blur controls sometimes predict no gaps. No stable complete correspondence.

## Shared drawing details
Reproduced p53→55 cicada shift (+66,+67). Correlation .999896, high-pass .99693 vs .811–.898 after one-pixel perturbations. This supports reuse including fine linework. No unique drawing defect or chronology established.

## Insect comparison
Visually p14 carries long tail filaments and upright wings consistent with a mayfly, while p55 has the broad body and wings of a cicada. These drawings do not document one literal species life cycle. Descriptive references https://www.dnr.state.mn.us/minnaqua/speciesprofile/mayfly.html and https://ipm.ucanr.edu/home-and-landscape/cicadas/ . No definitive species assignment.

Exploratory after visual inspection, insects.py compares the p26 margin figures and p57 stippled figure. P26 side repeats reach .9916 normalized similarity after translation. Search upper image patches at 25 scales 1.5–2.1, both horizontal orientations and 31×31 translations at 4px spacing, smoothing and downsampling first. Initial vertical shift hit search boundary. recheck.py recenters that search and truncates the lower comparison to avoid the joining region where two insects meet. These adjustments were informed by the first run. Upright scale 1.60 fits upper image at .8973, lower body .9416. Flipped fits .8622 and .8933. Lower body includes a near-straight central stroke. Excluding the middle 124px, wing detail still correlates .808 versus .569 for the fixed horizontal flip. Across increasing source darkness bins, p57 smoothed mean darkness rises .72, 4.51, 16.10, 56.19. Supports a shared insect design rendered at different scale and tone. No exact stippling algorithm established. No unrelated-insect baseline or global significance claimed.
