# R56 — original artwork transformation and literal glyph-coordinate audit
2026-12-20. No new verified LP2 plaintext. R17/R18 source-defined coordinates; R40 large caps; R11/R12 Roots; R55 exact prior checksum verification. No upstream art or text copied into repository.

## Prior refresh
Read START_HERE, AGENTS, ledger, master handoff, external crosswalk, archive index/recovery. Historical roots_art_geometry_audit already compared direct/reflected unregistered margin strips on p8–14 and tested 809 with six reading orientations; p8→same-left IoU .74956, odd-side low due to crop origin. Older tree_fixed_audit tested p55 against several page margins, hollow_border_invariants registered five border dots, geometry_register established p7/p23/p56 five-dot reflections. Older mirror grammar and seam tests used stream/record positions; Spirals/Hollow 14×22 data fold and rotations were extensively tested. R40 oversized caps conflict as universal family selectors. R56 adds registered within-page border transformations, original-pixel rune centroids and full ordinary alphabet raster transformation with held-out recognition, not a repetition of numerical mirror tests.

## Source provenance
All 24 original JPEGs fetched from yo-yo-yo-jbo/cicada_tools pinned 717625c5c742a706149a4aedd4e5e7d4d92fdd71 (paths liber_primus/007_sign_post_cross/0..2.jpg, 008_spirals/3..7.jpg, 009_branches/8..14.jpg, 012_wing_tree/27..32.jpg, 015_hollow/54..55.jpg, 017_parable/57.jpg). Each returned Git blob SHA verified by local git hash-object; scripts embed used geometry image hashes. Text source pinned as R55, section JSON stored as mobius/unsolved.json. Pages 27–32 and 57 inspected visually but no claim of new operation there. All coordinates are zero-based native pixels, 2400x3600, artwork and rune indices separate.

## 1. Exact margin rule
Outer24% mask grayscale<100, bbox alignment (no scale fit). Left tree reference p10, right p9. p10,12,14 all identical grayscale native left strip, p9,11,13 all identical grayscale native right strip (2,073,600 pixels each). Between left and right the artwork retains its orientation, moves exactly +1784px x, 0 y; native aligned IoU .967157, H .060131, V .037177, R180 .037262. Same measured shift at thresholds80 and130 with IoU .962359 and .970650. p8 is a different raster rendering of same shape (same side IoU .749562; not identical). Transformed synthetic control selects H exactly. This corrects the assumption that changing sides means a physical mirror. Prior direct unregistered masks missed cross-side identity due to offset.
 
Frozen visual hypotheses from contact sheets verified by native masks (no bbox fit, no shift tuning):
| pages | physical operation | native axis | IoU at t100 |
|---|---|---|---|
|0–2 Cross|half-turn| (2399-x,3599-y) | .985549–.985843 |
|3–7 Spirals|horizontal reflection| (2399-x,y) | .998643–.998820 |
|8–14 Roots|translation only| (x+1784,y) left-to-right | .967157 (p10→p9) |
|54–55 Hollow|horizontal reflection| (2399-x,y) | .980559–.980576 |
All other fitted-orientation alternatives substantially worse. p55 full bbox corrupted by a few pixels from wing entering side strip; native-axis test resolves without adjustment. Source side-art known general symmetries are older; exact source pixel transforms and measured separation are the fresh registration.

## 2. Literal native rune-coordinate transfer
The artwork can be measured but is not automatically an identical symbol operation. Freeze axes above; no fitted text center. Root text still occupies the same center rectangle, so successive pages map native text x,y unchanged rather than translating it into the margin. Non-drop-cap pages selected from each module. Center x598..1801, grayscale<140, row projection>10, bands height100..130, column projection>2, full-height glyph span>=80; require glyph count exactly equal to pinned row transcription, exclude digit row and all unmatched rows. Initial width>=20 detector missed narrow runes (R56-C log retained; first run ended at empty Hollow registration), repaired using vertical span, following physical height calibration; no change to axis or scoring. The seven-word end line of p14 and last line p55 have wide terminal punctuation and were excluded, p7 has extra red footer band not matched by detector. Mutual nearest glyph centroids within Chebyshev20px, no same-glyph match. Planted H transform recovers all261/261 locations. Null 20k label permutations independently within registered printed rows; test fixed numeric identity, modular negation, Atbash and max standardized family.

Cross p1 and p2: 0 eligible glyph pairs under exact native half-turn. p1 regular first/last text-center midpoint y1765.25 vs art axis1799.5 (row mismatch 68.5px); a literal centered artwork fold does not align actual text. The tested coordinate tolerance is 20 px, rather than silently refitting fold axis.
Spirals p4,p5: 192 pairs, identity/negation/Atbash [8,8,5], null [6.362,6.725,6.400], family p=.56902. Roots p9→10, p11→12,p13→14: 401 pairs, [13,8,13] vs [13.576,14.375,14.499], p=.93255. Hollow p55: 19 pairs, [2,1,1] vs [.791,.649,.574], p=.37343. Incomplete registration and small Hollow sample limit coverage. These are negative for tested literal coordinate/symbol rules, not all artwork-derived permutations.
 
## 3. Real glyph alphabet action
Train 29 upright rune templates from p1/p4 registered ordinary glyph masks, preserve aspect, glyph height100 on128 canvas, per-label median; holdout p5/p11/p55 all604/604 recognized by max IoU (263+273+68); independent template set p5/p11. Require transformed nearest upright glyph IoU>=.85, margin>=.05, both template sets agree and qualify, involution reciprocal for H/V/R180. Exact tested physical action yields ONLY same-label invariants, NO distinct-label transforms:
H 7 indices [10,11,18,19,23,27,28]
V 7 indices [6,10,11,13,17,21,27]
R180 5 indices [9,10,11,15,27]
R90 0.
These counts depend on strict measurable similarity cutoff and font; near-miss scores retained. Some intuitively symmetric glyphs are below cutoff because of stroke/registration asymmetry; do not call these complete intrinsic geometric sets. The key robust observation: no distinct letter qualifies as another upright letter after these actual rigid transforms. A literal reflection/rotation is therefore not a closed 29-symbol substitution. No claim against abstract symbolic operation or anisotropic redrawing.
Fixed H mapping held-out p5: 2 matches of99 pairs, 26 eligible left glyphs, null mean .5231, p=.09080. p55:1 of19,8 eligible,null .2853,p=.25874. No convincing transfer.
 
## Decision
Separate three levels: artwork is definitely transformed; native text axis often does not align; physical glyph rotation does not map whole alphabet. Source-defined literal geometry is now sharply constrained. Seek an independently specified address/clock mapping through motif relationships, not literal raster folding or refitted numeric symmetry. No new plaintext. R03 remains blocked.
