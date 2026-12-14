# Cicada 3301 / Liber Primus — research save point
**6 December 2026 | Working research handoff, not a claimed solution**

## Executive summary
Working hypothesis: Liber Primus contains its own instructions, encoded not only in runes but also in artwork, page ordering, number systems, symmetry and possibly audio. Two complementary routes may exist: a direct mathematical extraction (shortcut) and a longer visual/folding route. Seek independent convergence rather than treating numerical coincidences as proof. The latest lead is a 12/17 partition of the 29 Gematria Primus primes under p → 110−p, linked to the composite and prime centres of two reconstructed LP1 squares.

## 1. Research method and provenance
This handoff consolidates the conversation history, including earlier experiments reported in it. Arithmetic in the companion script is reproducible; historical image/audio experiments are reported results, not newly replicated here. Original scans and original audio should be independently authenticated. Page numbers are zero-based within LP1 or LP2. Do not confuse the two. LP1 has 17 pages; LP2 has 58, of which 56 are conventionally unsolved. Treat intentionality as a working hypothesis, not a demonstrated conclusion. Factor all candidate values, check prime indices, compare binary/octal/decimal/hex/base60, and use fixed transformations and negative controls. Do not tune geometry to a desired sum.

## 2. Prime and base-number foundations
- Gematria Primus (GP): 29 runes assigned the first 29 primes, 2 through 109.
- Prime ladder: p29=109, p174=1033, p319=2113, p464=3301. Indices are 29×(1,6,11,16), separated by 145=5×29. p290=1889=0x761.
- 3301 and 1033 are decimal reversals, each prime with a lower twin (3299 and 1031).
- 3301 interpreted as octal is 1729=7×13×19; 1033 decimal=0x409=2011 octal; 1103 decimal=0x44F, not 0x409. 3301 decimal=0xCE5. 41 decimal=0x29=51 octal.
- 8^1+8^0+8^3+8^3=1033. This works for permutations of those same exponents, not arbitrary digit permutations.
- Pythagorean triples: (1015,192,1033), (1501,2940,3301); 1015 and 1501 are digit anagrams. 1015=5×7×29, 1501=19×79.
- Two-digit GP emirp switches: 13↔31, 17↔71, 37↔73, 79↔97. Prior base60 modular experiments reported residues 23,41,47,29; recover original script before interpreting.
- Earlier PGP key arithmetic: 0x7A35090F=3301×621113+2×1033. Historical key provenance and statistical significance require independent verification.

## 3. LP1 artwork and candidate routing
Two arrangements of pages 2–16: 1–2–1–4–4–1–2 and 4–4–4–3. The latter has rows [2,3,4,5], [6,7,8,9], [10,11,12,13], [14,15,16]. Page 2 ornate border; 3–4 tree motifs; 5 winged insect and numerical square; 6–9 single figure; 10–13 paired figures; 14–16 reclining figure; 15 paired insects; 16 insect and numerical square. Artwork labels are working descriptions.
User-proposed arrangement:
```
            2
         3     4
10 11 12 13 5 9 6 7 8
            16
            15
            14
```
Page 5 and 15 rotated 180° in that experiment. Page 5 may be a selector, single insects transfer/advance, paired insects synchronize/merge. Single/double figures may represent unary/binary operations. These are hypotheses. Male cicada calls and female timed wing responses in some species motivate a call/response analogy, not a proven cipher.

## 4. Numerical squares (reconstructed inputs)
A (LP1 p5):
```
272 138 341 131 151
366 199 130 320  18
226 245  91 245 226
 18 320 130 199 366
151 131 341 138 272
```
B (LP1 p16):
```
434 1311 312 278 966
204 812 934 280 1071
626 620 809 620 626
1071 280 934 812 204
966 278 312 1311 434
```
All rows, columns and main diagonals sum to 1033 and 3301 respectively; both are invariant under 180° rotation. A was reconstructed using constraints; uniqueness and original rune substitutions are NOT established. Do not treat it as an independently authenticated transcription.

### Cross extraction (latest major step)
Keep central row and column (9 cells, 5 independent values under symmetry); complementary quadrants contain 16 cells, 8 independent values before magic constraints.
- A cross: vertical 341,130,91,130,341; horizontal 226,245,91,245,226.
- B cross: vertical 312,934,809,934,312; horizontal 626,620,809,620,626.
- Cross sums A=1975=5²×79, B=5793=3×1931. Quadrants A=3190=2×5×11×29, B=10712=2³×13×103.
- A quadrant sums 975 and 620, B 2761 and 2595 (opposite quadrants equal). 620 also appears in B cross.
- 341 XOR 312=109; 312−341=−29. Same positions yield GP alphabet maximum and size.
- 1311 XOR 278=1311−278=1033 (B reflected quadrants).
- 1975 XOR 5793=4374=2×3⁷=6×729. 729 is the previously recorded LP2 cross-section rune count; verify that count independently.
- Ring sums (outer, inner excluding centre): A 3286,1788; B 10404,5292. B outer=102²=36×17²; inner=36×147. 102=2×51=6×17.
- Centres 91=7×13 and 809=p140. Sum 900=30²=2²×3²×5²; difference 718=2×359; XOR 882=2×3²×7²; product 73619=7×13×809. 140=2²×5×7. Factor composites then index primes, or index primes then factor: candidate complementary routes.

## 5. 110, emirps and the Klein four-group
110=2×55=109+1=54+56. Reflection around 55 fixes 55 and pairs 54/56. Distinguish this from reflection n→55−n on pages 0–55.
GP prime pairs summing to 110: (3,107),(7,103),(13,97),(31,79),(37,73),(43,67). Twelve paired primes sum to 660; 17 unpaired sum to 820; reduced ratio 33:41. Unpaired: 2,5,11,17,19,23,29,41,47,53,59,61,71,83,89,101,109. The 17 matches LP1 page count; a mapping is not yet established. Other boundaries can produce as many or more pairs; use controls.
On {13,31,79,97}, digit reversal and 110-complement commute and are involutions. Starting 13, binary states 00,01,10,11 yield 13,31,97,79. On {37,73} the two switches coincide. 7↔103 has prime indices 4↔27; 13↔97 has indices 6↔25; both sum to 31.
Geometric analogue: horizontal and vertical reflections commute, both together give 180° rotation. Page analogue on 0–55: R(n)=55−n, T(n)=(n+28) mod56. Both involutions commute. Four-page stacks (n,55−n,27−n,28+n), n=0..13, partition all 56 pages. Examples: 55/0/27/28, 53/2/25/30, 32/23/4/51. Walsh–Hadamard transform of (55,0,27,28) gives (110,0,54,56); these are structural consequences of indexing, not independent clues. A fixed central reference plus four moving states is a candidate interpretation of five dots.

## 6. LP2 sections and artwork
Previously recorded section inventory (overlapping boundary pages; counts not freshly transcribed):
| Section | Pages | Runes |
|---|---|---:|
| Crosses | 0–2 | 729 |
| Sprouts | 3–7 | 1145 |
| Roots | 8–14 | 1729 |
| Numerical square | 15 | 9 |
| Möbius | 15–22 | 1894 |
| Mayfly | 23–26 | 1021 |
| Wing/tree | 27–33 | 1524 |
| Cuneiform | 33–39 | 1589 |
| Flowering plants | 40–55 | 3316 |
| An End | 56 | 85 |
| Parable | 57 | 95 |
First nine counts sum to 12956. First three sections span 3+5+7=15 pages, potentially corresponding to LP1 pages 2–16. Their counts factor as 3⁶,5×229,7×13×19. The implied average widths 243,229,247 are not verified individual page lengths. 3316=3301+15. User's visual hypothesis: crosses split toward sprouts, roots connect to tree and flowers; paired sides may be complementary. Page55 may be an origin analogous to LP1 p5; page56 may supply a registration endpoint.

## 7. Earlier folding work and negative results
Recovered research artifacts by name: Liber_Primus_Fold_Lab.html, Liber_Primus_Fold_Lab_v2.html, LP_full_folding_atlas.html (58 embedded scans), folding_readme.txt, section_cumulative_results.json, tree_handoff_test.py, mind_reality_transform.py, instar_key_test.py, four_flap_experiment.py, boolean_fold_test.py, operator_state_map.png, branches_boolean_check.png. These are not bundled in this export. Recover originals from the researcher's library if available.
Prior candidate registrations: five-dot pages 7,23,56 (missing fourth orientation); tree pages 8/14; insect placement 7/55; pages 53/55; oversized rune subtraction; four-flap Boolean operations. Fold Lab presets include 7/23 horizontal; 7/56 vertical+175; 23/56 half turn−144; 23/56 no fold+203; 23/56 vertical flip−530; 8/14 angle90.09; 7/23 angle125.4; 0/22 angle135. Shifts in 1000×1500 reference pixels. These were exploratory presets, not confirmed solutions.
Earlier LP1 branch overlays reportedly gave low IoU (~0.086–0.095) for 6/10 through 9/13, and high (~0.804,0.842) for 14/15 and 15/16, plausibly due to repeated art. Whole-page LP2 reflection tests were reported as weak for dot pairs and proposed stacks; raw results not independently recovered for this export. Do not rely on previous precise overlap counts without rerunning. Use actual dot centroids, insect landmarks and tree junctions; compare against randomized or matched-art controls. Preserve separate left/right branches until a merge is justified.

## 8. Audio and hash threads
Two derivative files previously analyzed: primes_as_phone_tones.wav (synthetic) and 761_retuned_A440.mp3 (retuned derivative). Synthetic DTMF groups: 3301,1033,29,41,1025,509,503; 22 pulses, group lengths 4–4–2–2–4–3–3, 180ms tone, 80ms within-group gap, 780ms between groups. Joining 29/41 gives 4–4–4–4–3–3, not automatically 4–4–4–3. First two numbers are 1 mod6; remaining five are 5 mod6; 1025=5²×41. Differences −2268,−1004,+12,+984,−516,−6. Not all differences divisible by six. Synthetic audio is not independent evidence of an original clue.
Retuned MP3: 44.1kHz stereo, ~166.012s. Earlier analysis found a spectral/RMS shift around 110s and stereo correlation declining near 150s (~0.868). Original audio was not successfully downloaded/byte-verified. Next compare authenticated original and derivative, mid/side spectra, lagged correlation, onset timing and musical harmonics; do not assume stereo divergence encodes a response. Prior 159/951, 761/1889, tempo and tuning leads remain open.
Offline hash experiments: 25×9+25×11+12=512 bits (A, B, 12-bit constant). Earlier 2560 distinct packed candidates and 1600 additional serializations tested against a recorded LP2 fingerprint; no direct match or match under SHA-512, SHA3-512 or BLAKE2b (12480 hash trials). Row-major unsigned 16-bit big-endian A followed by B SHA-512: 08858d5cc13ba889a1e9a6ca57d8772fb44662d9e9bc1f4a984507416cc627a9819077425110c2a8354014346e769d4ca487e2f7bda791e393105915474941a6. Packing choices are hypotheses. Keep work offline; no need to access unknown destinations.

## 9. Next research steps (prioritized)
1. Independently transcribe both squares and solve A symbolically; determine degrees of freedom and whether 1033 is specified or assumed.
2. Test 17/12 partition against actual LP1/LP2 rune distributions, positions and art classes, with neighboring complement boundaries as controls. Do not force a page mapping.
3. Recover exact earlier artwork registration coordinates. Test 55/0/27/28 and 53/2/25/30 with fixed Klein orientations, landmark registration, and matched/random controls. Compare AND/XOR/Hadamard masks, then read surviving rune positions only if alignment is meaningful.
4. Follow cross and quadrant routes independently. Factor, prime-index and base-convert each output; predefine reduction rules and compare whether routes converge on the same independently verifiable result.
5. Recount LP2 sections and test the 15-page correspondence in forward/reverse orientations. Check known solved pages as controls.
6. Compare original audio to derivatives if authenticated original is supplied. Keep synthetic experiments separate.

## 10. Handoff instruction for another researcher or AI
Continue the investigation rather than simply restating the plan. Use the supplied companion script to reproduce arithmetic. Recover source artifacts where possible. Record exact inputs, transformations, outputs, failures, and controls. Distinguish direct observations, derived arithmetic, and conjectures. When stuck, return to imagery and internal instructions. Preserve both complementary paths and test whether they converge. No solved plaintext is claimed at this save point.
