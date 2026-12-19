# R40 — oversized red caps, original raster registration and operator identifiability
2026-12-19. No new verified plaintext. R17/R18/R24/R39. The prior R17 cross-check matched historical cap offsets to transcription; it explicitly did not verify the original pixel masks. R40 closes that measurement gap for the 25 historical caps, not the general cipher question. 
## Refresh
START_HERE, AGENTS, ledger, master handoff, crosswalk, archive index/recovery checked; R17/R24 red-cap coordinate-control, red_rune_grid, red_cap_pentagon, red_base_centres, red_station, red_column_selector, red_equal_payload, R39 and archive geometry/fold paths reviewed. The archive already tested fitted cap sums, magic-square overlay, candidate checksum, and red-body column models. R40 is original raster morphology, not a repeat of those. 
Advance plans [raster geometry](2026-12-19-r40-plan.md), [layout and context](2026-12-19-r40-layout-context-plan.md), [Hollow holdout](2026-12-19-r40-hollow-plan.md). Later plans deliberately follow observed earlier results; report exploratory tests as such.
## Authentic source input
Retrieved 22 original raster JPEGs, 2400x3600 pixels, all Git blob hashes verified from local raw bytes (SHA1 of Git blob header plus data). LP1 labels are internal rune-bearing plate order, not physical LP2 page. P40 recovered via independent archival path, not the previously missing section014 JSON. No source scans or glyph cutouts committed.
Source A: yo-yo-yo-jbo/cicada_tools pinned 717625c5c742a706149a4aedd4e5e7d4d92fdd71 for all except p40. Source B: krisyotam/cicada3301 pinned ccb069b25cce2cf1aa590ce9bdc88a51715c6a0d for p40.
| local input filename | Git blob SHA1 | pinned source path |
|---|---|---|
| p0.jpg | abab573f7a3786f46fe4fab17d5f2dcf2476136b | liber_primus/007_sign_post_cross/0.jpg |
| p3.jpg | 3a7badc18e859868ef28d5b8b81bfde38e0ebbde | liber_primus/008_spirals/3.jpg |
| p6.jpg | f442a9333c78e39bef3f53487ca24dac0c7942de | liber_primus/008_spirals/6.jpg |
| p8.jpg | 504f0e193c393f67e16643cbe9b6288190b5a4e4 | liber_primus/009_branches/8.jpg |
| p15.jpg | f380a4771461ad74eddf5b4e3e366c28ebc827c5 | liber_primus/010_mobius/15.jpg |
| p23.jpg | feee4eed2a4f6d66456ff5a977f43c7ef297f8eb | liber_primus/011_mayfly/23.jpg |
| p27.jpg | b2fc14497a1def3bb20b0c4ab88d50ebd3a036ff | liber_primus/012_wing_tree/27.jpg |
| p33.jpg | 68d3e28d8c4161fdfe91a542f5bac8e276bc441e | liber_primus/013_cuneiform/33.jpg |
| p39.jpg | 819261c833837cbaa2bd200d210ca299d79031f3 | liber_primus/013_cuneiform/39.jpg |
| p54.jpg | 5658a7f992c06ac7191f275cf32be2ce35b59754 | liber_primus/015_hollow/54.jpg |
| p56.jpg | afa3428764199ddf590baf0c055c8caedc079cb1 | liber_primus/016_an_end/56.jpg |
| p57.jpg | 4397143b4df5ad729b00cfd740a74994052f46d2 | liber_primus/017_parable/57.jpg |
| lp1_1.jpg | 73142da4b986c2679a100ac7be5399619d87843b | liber_primus/000_a_warning/a_warning.jpg |
| lp1_2.jpg | fb390cedd9e26547f0b39563a1ce8998f0def030 | liber_primus/001_welcome/welcome_1.jpg |
| lp1_3.jpg | e6a27cd5b25948d27d3af5ba029e4ba44fbff46f | liber_primus/001_welcome/welcome_2.jpg |
| lp1_5.jpg | 596ae8f80ada7657f77f342d38d05ed0f997cae7 | liber_primus/003_a_koan/a_koan_1.jpg |
| lp1_8.jpg | fa928ae55ac841a795b5c12eead3e14efc8c419b | liber_primus/003_a_koan/a_koan_4.jpg |
| lp1_9.jpg | 369ee0a0eb59b999a5f9c0574d306fb78fa0b9ec | liber_primus/004_the_loss_of_divinity/the_loss_of_divinity_1.jpg |
| lp1_12.jpg | 754a18ce2d0b2f8bcdd03e0a0e458e2bc4912a0a | liber_primus/004_the_loss_of_divinity/the_loss_of_divinity_4.jpg |
| lp1_13.jpg | 28a1ac59a2f1f51d272e4e362c0c35b4be241347 | liber_primus/005_a_koan/a_koan_1.jpg |
| lp1_15.jpg | 6f8059f7e8025bf3f51fceefe20be0cce8ce1e20 | liber_primus/006_an_instruction/an_instruction.jpg |
| p40.jpg | 83f661b6107587c5d153d6dea3f6bf03090a70bc | archives/scream314/assets/2014/liber-primus-complete/57.jpg |
For exact solved section JSON source hashes see R39 and embedded verification in follow-up script; source A path liber_primus/<section directory>/section.json. Hollow source 015_hollow/section.json blob a2faf7d73ba36d1269e164ccd9e762df156ad4a5. 
[Geometry script](r40_geometry.py), [raw results](r40_geometry_results.txt), [follow-up](r40_followup.py), [results](r40_followup_results.txt). Python dependencies NumPy, SciPy, Pillow. Run python r40_geometry.py IMAGE_DIRECTORY > results.txt, then python r40_followup.py IMAGE_DIRECTORY results.txt SOLVED_INPUT.json. SOLVED_INPUT uses section dirs as keys, values {"sha":blob,"data":parsed section.json}, section IDs 000–006,016,017; save separately parsed 015_hollow/section.json as hollow.json inside image directory. No untrusted code run. Both source hashes and figure conventions documented in scripts. 
## 1. Raster authentication
RGB integer mask red R>=80,R−G and R−B>=30; 8-connected components h>=300,w>=15; top-to-bottom ordering per scanned page. All 25 expected caps identified and checked visually against historical inventory; no extra qualifying components on the 22 scanned pages. At color thresholds 20,40 count remains identical on all22; maximum bbox component deviation 2px. Sampling is the historically identified cap-bearing pages, not every LP1/2 scan. No claim of absence of other caps elsewhere.
All caps anchored x599–601; 23 heights 496–500; two exceptions LP1 internal1 R h554 and LP2 p57 P h608. Most small red glyph medians 113.5–116, so ordinary vertical scale roughly 4.3–4.4x. Strict drop-cap indentation calibration passed22/25. Two missing below-cap line detections (LP1 internal8,12) and p57 additional indented line remain nonpasses; do not silently rescue them. 
## 2. Orientation
Normalize bbox max dimension220, center256, preserve aspect, nearest-neighbor. Earliest occurrence in inventory is template; later occurrences held out. 16 unique glyph types, nine repeated cap instances. Untransformed nearest glyph correct9/9, identity within .02 of best D4 overlap9/9. Sigel identity and 180-degree within tolerance; Peorth identity and vertical reflection within tolerance (true shape symmetry/near-symmetry). Nine asymmetric-template 90-degree plants recovered correct orientation with IoU1.0; no arbitrary rotation or subpixel fitting. Strong evidence for ordinary consistent glyph rendering for observed repeats; no variable orientation observed within these instances. This does not rule out operation information inherent in the glyph shape.  
## 3. Height, line span and exceptions
Frozen follow-up after observing height histogram: use p0 margin7px (=cap height minus first three observed central rune bands' span). Accept only first3 bands height100–130, gaps150–300, first within15 of cap y. 22 valid including p0 calibration, 21 held-out, 19 residuals within4px (in fact within2px). Exclude LP1 internal8/internal12 second, p56 for incomplete/ambiguous projection; retain two held-out anomalies. 
| cap | height | first-three-band span | residual vs p0+7 |
|---|---:|---:|---:|
| LP1 internal1 R |554|547|0|
| LP1 internal13 Ac |499|527|−35|
| LP2 p57 P |608|547|+54|
The larger opening R is entirely explained by measured line spacing under this calibration; p57 is not. P at p57 vs p3 P: height ratio 1.22334, width 1.22707, area 1.48340, height-squared corrected area ratio .9912, normalized IoU .96158. Consistent with same glyph scaled roughly 11/9 (retrospective numerical observation, no independent font size metadata). P57 also has additional indented line after cap bottom, so layout remains plausible; no proof of numerical parameter or link to page54.
## 4. Source-defined fold, p8 and p54
Reflect oversized cap about x=capLeft−0.5, no translation/scale fitting; overlap dark mask max RGB<160 to left of margin, also radius5 disk dilation. Compare all valid integer y positions of same reflected component. 
| page | raw cap overlap | shifts >= actual | dilated overlap | shifts >= actual |
|---|---:|---:|---:|---:|
|8 Algiz|4.06%|699/3103|8.92%|680/3103|
|54 Ac|6.87%|236/3104|12.86%|249/3104|
Exact synthetic mirror plant both 100% and correct y; raw/dilated alternatives and two targets exploratory. No compelling exact fold at source text-margin axis. Does not test other axes, registered artwork landmarks, or overlay of nonaffine branches. Do not visually tune on p8 tree to claim solution.
## 5. Operator identity vs parameter role
Known family from pinned source transformers; not independent new solves. LP1 Ac (index24) internal13 uses Vigenere; internal15 identity. Normalized cap IoU .993001, same width149, heights499/497, area ratio .998329. Internal12 Ac also identity. Thus the same cap type and near-identical physical rendition occur in known distinct operation families; a universal deterministic family-selector based only on type or detectable D4 orientation is contradicted. Tiny raster variations remain measured, but no evidence those are encoded distinctions. 
Known 12 cap records, leave entire solved section out. Prefix length1: 9 distinct, Ac conflict; 3 supported rows, only1 unique family prediction, incorrect. Length2 or3: 11 distinct prefixes, no conflicts, only2 held-out supported rows, both correct (the duplicated Ac prefix in two identity sections); cannot validate universal two-channel family mapping from that coverage. Prefix indices recorded in script output rather than solved text. 
Frozen Hollow holdout: raw starts [24,19,21]. Neither len2 nor3 has support in two solved sections (zero matches). Renders almost exactly like both known Ac templates: IoU .992839 vs Vigenere LP1 internal13, .999184 vs identity LP1 internal15. **No operator assigned**, no decipherment. 
## Implications and next priority
The large rune may provide an operand or address, while smaller symbols specify operations, but ordinary drop-cap typesetting accounts for much of size/orientation behavior. R39 marked runes consumed scheduled clock positions in known examples; keep visual and numeric roles separate but don't assume separate streams. R17 physical registration now includes all historical oversized cap scans with precise bounding boxes. Stronger unexplored frontier: test source-defined red numeral/heading boundary instruction sequence with a calibrated known-solved example; require independent address/clock/transform before scoring unsolved text. R03 exact historical constraint ledger still missing; section014 JSON retrieval unresolved despite p40 scan recovery. No new verified plaintext.
