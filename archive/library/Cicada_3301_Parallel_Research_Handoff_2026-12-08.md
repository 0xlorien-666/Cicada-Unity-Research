# CICADA 3301 / LIBER PRIMUS — full parallel research save point
**8 December 2026 | Handoff to Claude | Working investigation, not a claimed solution**

## 0. Instructions to Claude

Continue this research in parallel, rather than merely summarizing it. The researcher's working idea is that the book contains its own instructions, including the artwork, mathematical numbers, page geometry, and possibly the audio. The proposed historical shortcut is Babylon → Fibonacci → Euler → Gauss → Fourier → Galois → Feynman. Treat it as a hypothesis, not an established sequence of clues. The most productive recent methodological development is **checksum-constrained key recovery**, and the most focused unsolved target is **LP2 page 13, Roots/Branches**. Start by reproducing the positive control, then seek independent plaintext targets and test previously untested transformations on the actual source data.

Use these evidence labels throughout:
- **Rechecked**: arithmetic or source extraction performed again during preparation of this handoff.
- **Recorded**: available script/output from a previous experiment; independently rerun before relying on it. Earlier conversational assertions are not evidence by themselves.
- **Hypothesis**: conjecture or retrospective numerical relationship; do not confuse with a cipher solution.

Do not invent runs, outputs, exact significance, source provenance or a plaintext. Prefer a small actual experiment over a long proposed search. Keep old results in a ledger so they are not repeatedly rediscovered. When a new result looks good, freeze parameters, test withheld data, and correct for the whole selection process. Give concise ELIAPE summaries and maintain technical details in a reproducible file. No confirmed new plaintext as of this save point.

## 1. Source data and reproducibility

The research archive was available locally as `cicada_tools-main.zip` (repository: `github.com/yo-yo-yo-jbo/cicada_tools`), containing `liber_primus/NNN_section/section.json` plus original-style page images. Archive is a community transcription, not independently authenticated original scans. Section JSON stores text, filenames, page numbers and known transformer settings. LP1 physical image numbering must be verified separately; 15 catalogued text images do not map mechanically to the 17 release images. LP2 pages are numbered 0–57; page 50 has no transcribed runes. LP1 and LP2 page 13 are different objects.

Input fingerprints (SHA-256, calculated at handoff):

| Input | Size (bytes) | SHA-256 |
|---|---:|---|
| cicada_tools-main.zip | 43517713 | e4197198ff4edcdcd58f52d3710873584515e9d5d0a2041e7ff0768d7a63b104 |
| 761_retuned_A440.mp3 | 3986319 | 4a1a59d374b996c1b2f87c6723e72ba2822ffd4d00fe9996eb405acdfe98a448 |
| primes_as_phone_tones.wav | 936714 | fa2963e24562195bcb19eda1facc3d793739b95cd5d629a2f330e135ae9d4c6b |
| statements_only.tar.gz | 69913 | 8320c39d8c43ba74d4ba5d3b2e3bb87a6340764d1c2e5d923d3f99f848636796 |

The companion research ZIP includes experiment code, recorded outputs and the prior 6 December save point. It does not duplicate the original source media/archives; supply the four inputs separately if needed. For most scripts place `cicada_tools-main.zip` in the same directory as the script. Some older geometry scripts expect additional relative paths; inspect headers before running. Python dependencies commonly include NumPy, SymPy, SciPy, Pillow, and occasionally scikit-image, mutagen. The `checksum_key_recovery.py` script needs NumPy and SymPy only, plus the archive. It was rerun at handoff and stdout matched the saved results byte-for-byte. Other recorded experiments have not all been rerun this turn. Never assume archive section order from filenames without checking.

Alphabet order (indices 0–28): `ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ`. GP values are the first 29 primes, 2 through 109. Preserve delimiters, headings, line and page boundaries; keep both rune index and prime-value representations. Rune-only counts ignore other characters. F is index 0, value 2; not every F is an interruption. Report coordinates in explicit zero- or one-based conventions.

## 2. Established ciphers: use as positive controls

Rechecked archive transformer settings:

| Archive section | Runes | Cipher |
|---|---:|---|
| 000 A Warning | 184 | Atbash: P=28−C mod29 |
| 001 Welcome | 515 | Vigenère, DIVINITY, subtraction |
| 002 Some Wisdom | 157 | Direct transliteration |
| 003 A Koan | 778 | Atbash then +3: P=2−C mod29 |
| 004 The Loss of Divinity | 755 | Direct transliteration |
| 005 A Koan | 319 | Vigenère, CIRCUMFERENCE, subtraction |
| 006 An Instruction | 89 | Direct transliteration |
| 016 An End (LP2 p56) | 85 | Subtract sequential prime totients, skip one F |
| 017 Parable (LP2 p57) | 95 | Direct transliteration |

Welcome key indices `[23,10,1,10,9,10,16,26]`; zero-based interrupts `[48,74,84,132,159,160,250,421,443,465,514]`. CIRCUMFERENCE indices `[0,10,4,0,1,19,0,18,4,18,9,0,18]` (archive's rune spelling); interrupts `[49,58]`. At skipped positions preserve F and do not advance key. p56 interrupt index 56. For p56 check the implementation details of sequential primes against source; do not silently change heading handling. Key lengths 8 and 13 are Fibonacci neighbors, but Fibonacci cipher is not established. Reflection, translation, repeating keys, selective exceptions and Euler totients ARE established in the archive.

## 3. LP2 entire-book inventory (rechecked directly)

| Section | Pages | Rune count | Raw GP sum | F count |
|---|---|---:|---:|---:|
| Cross | 0–2 | 729 | 36781 | 34 |
| Spirals | 3–7 | 1145 | 60675 | 26 |
| Roots/Branches | 8–14 | 1729 | 88311 | 66 |
| Möbius | 15–22 | 1903 | 97607 | 72 |
| Mayfly | 23–26 | 1021 | 52024 | 37 |
| Wing tree | 27–32 | 1433 | 74431 | 52 |
| Cuneiform | 33–39 | 1680 | 86896 | 40 |
| Spiral branches | 40–53 | 3008 | 155581 | 125 |
| Hollow | 54–55 | 308 | 15876 | 6 |
| **Unsolved total** | 0–55 | **12956** | | **458** |
| An End | 56 | 85 | 4184 (ciphertext) | 5 |
| Parable | 57 | 95 | 3968 | 3 |

12956=4×41×79. 458=2×229=13²+17². Roots 1729=7×13×19=octal 3301=1³+12³=9³+10³. Spirals raw sum 60675=75×809 (809 is the B-square center). Wing sum 74431=7⁴×31. Hollow raw sum 15876=126²; the square property vanishes when excluding its heading. These are observed counts and arithmetic, not automatically intended clues. Earlier save point has overlapping section boundaries; the table above supersedes that inventory.

## 4. Authentic checksum model: the Parable and 761 metadata

Rechecked derivative MP3 ID3: v2.4.0, tag size 244 bytes, TIT2 The Instar Emergence, TPE1 3301, TSSE Lavf60.16.100, custom TXXX name `Parable 1,595,277,641`. The encoder and derivative filename mean this is NOT authenticated original 2013 file. Obtain original from a reputable public puzzle archive, compare cryptographic digests, metadata and file structure; work locally. No need to visit unknown clue destinations.

The number factors as `1259 × 1031 × 1229 = 1595277641`. Prime indices 205,173,201. 1031 is twin of 1033. Mod60 residues 59,11,29; product remainder 41. Page57 heading 7 runes, sum449; body 88 runes, sum3519, three clauses of lengths 30,30,28 with respective GP sums 1259,1031,1229 (recorded and available for replication in `geometry_recursive_checks.py`). This is an independent checksum precedent if original metadata provenance is verified. The checksum is not the key needed to decrypt p57: p57 is direct transliteration. The checksum's factorization specifies expected sums, and its sum can be used to recover boundaries by prefix-sum matching.

## 5. Highest-priority local target: LP2 page 13 (Roots/Branches)

Rechecked directly by checksum recovery script. Define contiguous spans on the rune-only page, 1-based inclusive:

| Fragment | Positions | Runes n | Raw GP sum S | Index sum | S−n |
|---|---|---:|---:|---:|---:|
| A | 18–38 | 21 | 1033 | 278 | 1012 |
| B | 39–45 | 7 | 279 | 80 | 272 |
| C | 46–68 | 23 | 1229 | 332 | 1206 |
| A+B | 18–45 | 28 | 1312 | 358 | 1284 |
| B+C | 39–68 | 30 | 1508 | 412 | 1478 |
| A+C | disjoint | 44 | 2262 | 610 | 2218 |
| A+B+C | 18–68 | 51 | 2541 | 690 | 2490 |

A is punctuation-delimited; C is the third printed line, with word lengths 3–4–6–2–5–3. Local F positions 6,16 (global page 51,61); B has no F. B GP values `[11,7,47,7,79,61,67]`. B's second and fourth symbols are identical. B has six distinct symbols; constrain any monoalphabetic model accordingly. A and C are nonoverlapping. B is the gap selected because A and C were discovered, not a pre-specified independent clue.

Derived arithmetic: 1229−1033=196=14², sqrt/2=7. 2262=2×3×13×29, half=1131. B=9×31; 279−7=272=16×17=φ(17²); 17 is p7. (279+1)/7=40=φ(41). Subtracting n from a prime sum gives sum of individual Euler totients, not the totient of the sum. 1312=32×41; 1508=4×13×29; 2541=3×7×11². S residues mod29 are 18,18,11; unique cube roots 14,14,15 (−14). This last relationship follows from the residues, so do not count it as independent evidence. AB length28 permits 4×7 NTT; ABC length51=3×17. B+C sum multiple29, as is A+C. 272 also appears in reconstructed magic square A. That square is not independently authenticated.

Recorded localization experiments (`lp1_branches_followup.py`, `branches_checksum_validation.py`): natural 23-rune fragments with sum1229: one in LP2 unsolved, zero in LP1 raw/solved and LP2 solved. Sliding 23-rune windows: LP1 raw 8, LP1 solved 7, LP2 unsolved30. 5000 shuffle books: 27.84% have at least one natural match under the script's line-or-period definition. 10000 each ordinary/fixed-F shuffles: exact A,C lengths and targets on any same page 17/10000 and 23/10000; ANY two disjoint target hits from nine-number list on a page 1922/10000 and1869/10000. Nine numbers: 1031,1033,1229,1259,3301,3299,809,421,2113. Broad test is the more relevant caution; narrow pair selected retrospectively. Solved LP1 Welcome has 48-rune punctuation span sum2113 and 23-rune line sum1033; first Koan has 26-rune punctuation span sum1229. None proves plaintext target status on p13.

Recorded `branches23_focus.py`: 412 models with local F masks, best prime offset174, subtraction, interrupt first local F, sum1228, fails on following 23 runes; 952/1999 shuffles match or exceed. Only identity candidate preserves 1229 in that battery. Recorded affine position permutations all 506 on 23 positions, joint rule j=(2i+9) mod23 across three lines with 23 runes (sums1229,1142,1212). 336/5000 joint controls match/exceed; post hoc. Fixed point14, two cycles of11 (order of2 mod23=11). Halving/rotation variants: 4222/10000 joint controls; transfer 9/14 other Roots lines improve, 68/128 other unsolved, 0/21 solved; no actual plaintext. Weaving A/B/C 32 arrangements: 9589/10000 controls match/exceed. Avoid repeating those exact tests unless replicating.

Recorded second natural B-like 7-rune sum279 on Cuneiform page35, central value7 in both. `rune_sum_count_audit.py` should be rerun to extract exact p35 span and determine its GP values; previous report claims `[13,53,97,7,17,19,73]`. Seven-rune sum279 common enough that ~55% of shuffled books have a natural hit; central value condition is retrospective and not yet independently tested.

## 6. The major advance: checksum-constrained key recovery (rechecked)

This implements the user's idea of using pairs (rune count, prime sum) to solve for unknown rune assignments. With a substitution mapping q, each fragment produces a weighted equation `sum_r frequency(fragment,r)*GP[q(r)] = target`. With Vigenère, group by key phase and use `A[j,k,t]=sum_{i in fragment j, phase k} GP[(c_i−t) mod29]`; solve `sum_k A[j,k,key_k] = target_j − fixed_interrupt_sum_j`. Multiple independently specified targets sharply reduce keys. Raw ciphertext-derived sums do NOT supply independent plaintext information; the identity is guaranteed to satisfy them. Counts are known from boundaries, not extra equations unless boundaries themselves are unknown.

The experiment `checksum_key_recovery.py` was rerun and its exact saved output confirmed. It generates the plaintext targets from known solved LP1 ciphers solely for a positive control. **This is not a blind discovery of the keys, nor proof that those checksums are provided by the original puzzle.** Search is conditional on assumed cipher family, key length and known interrupt locations. Full exact match then checked across each section.

- Warning: 812 affine mappings; 21-rune target912 leaves one, `(a,b)=(28,28)`; exact.
- First Koan: target1048 length18 leaves two; target1045 length19 leaves one, `(28,2)`; exact.
- Welcome: period8, 29^8=500246412961 possible keys. Split 4+4, 29^4=707281 each, enumerate exact line sum tuples via carry-free base4096 integer encoding for initial equations; match complementary tuples. Five actual plaintext line targets yield:

| Line length | Target | Surviving keys |
|---:|---:|---:|
| 17 | 781 | 1354115098 |
| 15 | 511 | 2147481 |
| 17 | 758 | 12673 |
| 22 | 1184 | 23 |
| 24 | 808 | 1 |

Exact recovered DIVINITY key; 515/515 runes correct. Fourth and fifth equations filter the small surviving set; no need to enumerate all 500 billion keys. Validate integer packing and carry/overflow assumptions if extending.

- Second Koan: 29^13=10260628712958602189 keys. Phase-bucket totals (artificial oracle targets generated from plaintext, not ordinary printed-line sums) reduce each of thirteen shifts to one or two possible values. Only phase8 (zero-based) has two shifts4/6. Extra contiguous first-line checksum1097 length21 selects unique key; 319/319 exact. Do NOT describe thirteen phase sums as thirteen naturally supplied puzzle clues.

Previous 3-fragment affine test on page13 reports identity only. Since targets are computed from original ciphertext, that's unsurprising. Unrestricted substitution is heavily underdetermined; previous count claims 78,404,060 length-seven prime arrangements and 1,681,800 respecting repeat pattern, and at least 57,600 mapping symmetries; these were not rerun here and need exact definitions. Do not rely on them. General finite-domain CP/SAT or integer constraint solving with all-different shifts/mappings could quantify feasible assignments. For unrestricted substitution, test rank of occurrence matrix plus all-different constraint. Use actual ciphertext and independent targets, not self-derived ones unless specifically testing checksum-preserving transposition.

## 7. Roots, logarithmic derivatives, Newton identities, Fourier and Galois

User proposes literal roots, exponent division, branches. Arithmetic mod29 permits reversible cube map because gcd(3,28)=1: inverse exponent19. Square roots generally two/zero, cube roots unique. Simple alternating cube/root substitutions negative (recorded `roots_power_test.py`). 1729 taxicab and octal link useful hypothesis, not cipher proof.

Log derivative `L=xA'/A` for A=1+c1*x+... in F29[[x]], expansion to degree28. Coefficient recursion `L_n = n*c_n − sum_{k=1}^{n−1}c_k*L_{n−k}`; inverse divides by n, valid n=1..28. At n=29 division fails. With `A=prod(1−r_j*x)`, `L_n=−sum r_j^n`; Newton identities equivalent. Product becomes sum of log derivatives, useful for decomposition of branches. Do not mistake unordered multiset of roots for an ordering-sensitive encoding.

Recorded `log_derivative_experiment.py`, `log_derivative_followup.py`: all280 roundtrips lengths1–28 exact; 8 variants, Branches 1/199 nulls match/exceed (empirical 1% with +1), Möbius10/199; encrypted LP1 second Koan also has 5/199 with no correct solution. Leave-one-page-out Roots aggregate improvement .038168, 157/999 controls; p13 actually worsens −.0355. One p13 C variant yields sum1259, another Parable factor; 193/10000 controls yield this, 678/10000 any nine targets. Not validated. Retain mathematical framework, not speculative solution.

Recorded `roots_polynomial_audit.py`: build monic polynomials from ordered rune indices (experimental choice); A factor degrees2,3,6,10; C2,3,18; B3,4 in F29. No common polynomial factors. 6/499 shuffled pairs share degree2 and3 pattern; retrospective. Linear roots in F29 none; in F41 A36, C21/31, B14; in F23 B8/10. Reversing coefficients did not establish common factors. Whole Roots root counts mod29 78 vs random74.304; mod41 71 vs78.078. No distinctive pattern. Use saved results for exact Newton power sums and factor definitions.

Roots of unity NTT: choose fields with n | (p−1). A n21→F43 root9; B n7→F29 root16; C n23→F47 root25; ABC n51→F103 root25. Common field F967 accommodates 21,7,23, not 51. Recorded `roots_unity_test.py`: A index spectrum zero k5, GP spectrum zero k12 (order7); ABC GP zero k36 (order17); B,C no zeros. Specific three zero events occur together6/19999 in saved output (important: not merely pair); broader any GP harmonic in A and ABC occurs2879/19999. Nulls for exact retrospectively chosen harmonics aren't confirmatory. Cuneiform GP cancellations40 vs random28.88, Wing indices unusual; not compelling after whole-book selection. No common zero in chosen common-field 7-harmonic spectra. NTT on AB length28 in F29 index zero k22 only, GP no zero. 25 reversible component filters negative, 18335/19999 controls >= best (91.68%). DC preserves sum modulo field, not necessarily exact GP sum after nonlinear index→prime conversion.

Recorded `roots_consolidated_audit.py`: resultant factors A43×2591×5385437; B2^6×337×8587321; AB13²×33377×569423; ABC103×290861318517371595965925089952527603. Tested pairwise GCDs1. Different cyclotomic resultants are field-specific and do not rule out all possible common roots. Recheck which cyclotomic polynomial is used before drawing conclusions. No new plaintext.

## 8. Prime ladder, geometry and earlier broad research

The appended previous 6 December save point contains the LP1 arrangements, squares, XOR, V4 page stacks, geometry presets and audio details. This section updates it.

Prime ladder p29=109, p174=1033, p319=2113, p464=3301; step145=5×29. p290=1889=0x761. 3301 and1033 decimal reversals, lower twin primes3299/1031. 3301 octal=1729. 8^1+8^0+8^3+8^3=1033. p13=41; p(2p13)=p82=421; 41²−1=1680=4×420. p17=59, p41=179. GP complement110 pairs 12 primes, 17 unpaired. Pythagorean triples (1015,192,1033), (1501,2940,3301). 110, 55, 54/56 recur in page indexing; distinguish arithmetic consequences from evidence. Magic A center91=7×13, B center809=p140; sum900, difference718, XOR882. Both squares are centrosymmetric with magic constants1033/3301, but A was reconstructed under assumptions. See older save point for full matrices and arrangement. Independently transcribe before treating any magic entry as target.

Cuneiform (p33–39): 1680 runes, 40 F; cuneiform numeral interpretation base60 17,13 and55,1 (1033,3301). Prior seven wedge groups [10,7,10,3,50,5,1], counts [1,7,1,3,5,5,1], positional [600,420,10,3,3000,300,1]. Check artwork to verify group boundaries. 4-point NTT F29 of [17,13,55,1] root12 gives [28,19,0,21]. 1680=60×28=40×42, φ(1680)=384. F41² multiplicative group order1680, F421 group order420. Earlier cross-field FFTs, mixed radix, prime-index traversal and random controls negative; scripts bundled where available. Not all previous claims rerun. Using F41² extension u²=3 is mathematically feasible; verify primitive elements rather than assume. Geometry candidate Cuneiform and Möbius especially worth follow-up with exact glyph coordinates.

Hollow p54/55: 232/76 runes; GP sums12225/3651 total15876. F global one-based positions42,66,196,248,258,274. Prime-offset models all64 masks tested in earlier scripts, no clear result. Heading exclusion breaks perfect square. Recurrence model f(x)=(p_(x+1)−1) mod29 (zero-based x): exactly fixed point13 and cycle 1→2→4→10→1. Basin fixed13 and25, remaining27 enter cycle. Starting x12 sequence `[12,11,7,18,8,22,24,9,28,21,20,14,17,2,4,10,1]` then2; this corrects earlier impossible path containing29. NTT [17,17,22,6] for [1,2,4,10], root12. FFT magnitude [17,sqrt73,7,sqrt73]. Basic recursion is effectively repeating key after transient, not an exotic long keystream.

Fibonacci modulo29 period14 for ordinary Fibonacci; all841 pairs fall into cycles with lengths1,7,14. Recorded exhaustive Fibonacci subtraction and phase feedback tests failed; those conversational totals need rerun if no corresponding script. Elliptic curve report `EC_RESULTS.md` describes ~42.7M negative trials using point coordinates and anomalous curves; source scripts referenced there not all available. Distinguish ellipse from elliptic curve. 812 nonsingular short Weierstrass curves over F29, 28 anomalous order29 (previous enumeration). Do not rerun huge unconstrained EC search absent new clues.

Five-dot geometry: previous measured p7 centroids in 2400×3600 page: (1296.931,2866.789),(1527.153,2936.153),(796.941,3105.773),(1479.265,3127.5),(992.5,3166.637). p23 reflection y→3674.0184−y, reported RMS .036802px; p56 x→2400.6268−x, y→y−419.3576, RMS .245999px. Ellipse axes ~432.375,160.865, center (1158.106,3018.636), ratio2.6878, nearly horizontal. Five points uniquely define conic in general position; fitted ellipse itself not unusual enough without controls. p14 predicted fourth orientation not confirmed. Four rotations 0/45/90/135 degrees give24 intersections, radii172.087,213.218,312.729; analytic reciprocal-square relation r'=(2/r_middle²−1/r²)^−1/2. Ordinary inversion different. Previously compared decagon phase-gap [36,72,72,36,144] retrospectively; do not treat as confirmed.

Recorded all-book geometry `all_sections_geometry.py`: band centroid proxies (NOT actual rune coordinates), 99 page-shuffled F-preserving controls: Möbius0/99, Cuneiform4/99, Branches14/99, Spiral branches34/99, Hollow48/99, Mayfly68/99, Wing75/99, Spirals81/99, Cross94/99. Selection across nine sections reduces significance; no known LP1 cipher recovered by geometry model. Möbius winner reported start17/41, vertical centroid selector, shared counter, addition. Exact geometry registration and independently chosen switching rules outstanding. Actual page 13 tree skeleton endpoint counts vary35–84 with threshold; no stable count. See artwork in original zip or supplied atlas. Page 8–14 alternating left/right tree, final insect: hypothesis of paired inverse operations, not proof. First and last roots/branches of each artwork should be measured separately.

## 9. Audio and historical research status

Rechecked MP3 raw ID3 occurrences offsets0 and574626, JPEG-like signatures1494778 and3199625. Recorded secondary ID3 bytes `49 44 33 9A 69 58 47 86 E2 25` invalid tag; both JPEG candidates invalid, inside compressed audio (verify packet boundary scan independently). Offsets factor2×41×18229 and5³×11×13×179; difference1704847 prime. Incidental signatures are weak evidence. Spectrogram mid/side/low-frequency no recognizable image; opening 5–8kHz feature needs independent check. Derivative stereo ~166.012s, 44.1kHz; earlier shift around110s; reported 59.22 Hz and seven-term stereo recurrence are preliminary. Recurrence selected on same validation set, so split into independent train/validation/test before claiming predictive improvement. User-provided `statements_only.tar.gz` math archive may include Lean Skolem material; inspect actual files before using. Synthetic tones WAV generated from candidate numbers, not an original clue; 22 DTMF digits grouped 3301,1033,29,41,1025,509,503. Prior user noted 2018 suspected q.wav image and CTF 3301.wav spectrogram, which are not authenticated 761 clues. Do not conflate.

## 10. Claude's parallel work queue (prioritized, concrete tests)

**Track A — highest priority: independent checksums and key recovery.**
1. Run `checksum_key_recovery.py`; compare output with saved results. Reimplement independently rather than relying solely on the same code. Use public archive transformer config and confirm key advancement across skips. Verify p56 positive control too.
2. Create robust solver for unknown period and selective F skips: start with solved LP1, supply only a small set of generated plaintext line sums as an oracle, hide key length and interrupt positions. Start small periods1–13, keep candidate limits, track exact constraints. Evaluate number of checksums needed and uniqueness across cipher families, use withheld full plaintext for scoring only. Allow skip choice only at actual F; do not assume all F are skips. For 13-phase key, try finite-domain solver with table constraints and branch-and-bound instead of 29^13 brute force. Compare phase-bucket oracle with truly contiguous targets.
3. Seek *independent* numeric checksum sources: authenticated metadata, printed annotations, original LP1 magic squares, verified artwork counts or independently justified folded page correspondence. Keep candidates frozen before looking at plaintext. Test actual p13 A,B,C using only targets obtained from independent source; identity and non-identity counts explicitly separated. If using self-derived sums, call it a checksum-preserving transposition hypothesis, not reverse plaintext recovery. Analyze shared rune frequency matrix and solver rank; compute ambiguities precisely. Try conditional checksum intervals if no exact target, but quantify false positives.
4. Test cross-page transfer from p13 to p35 7-rune candidate; verify actual natural boundaries and central symbol first. Does a fixed, independently derived transformation predict additional checksum pairs on withheld pages? Avoid selecting targets after inspecting outputs. Compute expected frequency across all eligible spans and all searched lengths.

**Track B — exact visual geometry.**
5. Use actual page images; segment rune glyph positions with printed line matching (no uniform bands). Produce a register of per-rune bounding boxes, punctuation markers and art landmarks; verify manually on a small sample. Separate tree from text. Measure endpoints and junctions across all seven Roots trees with threshold persistence and mirrored alignment; report coordinate uncertainty. Compare p13 A,B,C boundaries to independent trunk/branch/root landmarks. Repeat in Möbius and Cuneiform; test predetermined reflection and reversal maps. Use known LP1 solutions as controls, and matched-art alternative pages to prevent repeated artwork from falsely validating a fold.
6. Examine p7/23/56 five dots; independently reconstruct transformations and fourth predicted placement. Test ellipse intersection crossings with registered rune centers; fixed tolerance from glyph dimensions; shuffled and shifted ellipse controls. Do not tune circle radii to desired sums. Test V4 page groups and LP1 arrangement only after registration. Seek independent selection rules for operator ordering.

**Track C — mathematical model selection.**
7. For log derivative, repeat leave-one-page-out and leave-one-section-out with language model trained only on independent solved sections. Check line resets, key phases, heading effects, and field limits. Use held-out text and predefine target. Newton sums are equivalent to log derivative; avoid counting as independent success. Test one root-based composition that genuinely differs: e.g. artwork-derived ordered roots and coefficient reconstruction, only if parameters measured first.
8. Fourier: replicate fixed NTT and resultant computations; distinguish order, field, sign convention and exact-vs-modular checksum. Do not simply add more roots/prime offsets; select spectral filters from artwork independently. Try fixed inverse transform on LP1/p56 as a sanity check. For recurrence graph, use corrected cycles above. Use Fourier as analytical tool rather than automatically as cipher. Test any novel model on withheld pages before interpreting cancellation.
9. Prime indexing and magic squares: verify both squares against independent scans, calculate uniqueness and degrees of freedom, then test their numbers as constraints only if authentic. Check source provenance for PGP arithmetic and old audio numbers. Compare nearby complement boundaries and randomly selected primes to account for multiple patterns.

**Track D — audio (parallel, separate input provenance).**
10. Authenticate original 761 MP3, compare ID3 and byte offsets to derivative, validate file structure, original-only embedded data and image signatures. Spectrogram mid/side channels, independent recurrence test, tempo/harmonic controls; no need to access unknown URLs or treat synthetic DTMF as genuine. Check original metadata checksum against p57. Keep 2018 and CTF examples separate.

**Required return format from Claude:** a short synopsis with strongest new result, exact input hashes and script path, hypotheses tested and parameters, positive/negative controls, what is ruled out, blockers and next distinct experiment. Append detailed results and reproducible code. Report no solution if none. Prioritize genuine new data or independent validation; do not repeatedly apply arbitrary key variants.

## 11. Companion file guide

- `checksum_key_recovery.py`, `checksum_key_recovery_results.txt`, `checksum_key_recovery_rerun.txt`: main positive-control evidence.
- `lp1_branches_followup.py`, `branches23_focus.py`, `branches_checksum_validation.py`, `branches_halving_test.py`, `rune_sum_count_audit.py`: p13 localization, LP1 controls, shuffle tests, transpositions, count/sum arithmetic.
- `log_derivative_experiment.py`, `log_derivative_followup.py`, `roots_power_test.py`, `roots_polynomial_audit.py`, `roots_unity_test.py`, `roots_consolidated_audit.py`: mathematical model experiments, paired recorded text outputs where available.
- `all_sections_geometry.py`, `geometry_recursive_checks.py`, `branch_prime_test.py`, `prime_offset_test.py`, `prime_traversal_test.py`, `branches_audit.py`: geometry proxy and keystream searches.
- `cuneiform_fourier_test.py`, `cuneiform_crossfield.py`, `cuneiform_41_extension.py`, `Cicada_verify.py`, `EC_RESULTS.md`, `files/*_test.py`, `files/four_flap_experiment.py`: older tracks and arithmetic controls. Some earlier scripts expect local geometry/artwork assets not in bundle.
- `Cicada_3301_Save_Point.md`: previous full checkpoint, preserved verbatim as history; superseded where inconsistent with this handoff.
- `HANDOFF_MANIFEST.txt`: hashes and sizes for included files.

### Final status
The main new methodological result is confirmed controlled recovery of known LP1 keys from plaintext checksum equations. Page13 A/B/C is an excellent small experimental target, but has only raw ciphertext sums so far. The strongest next move is to acquire independent constraints, not infer plaintext from a checksum computed from the same ciphertext. Exact glyph registration is the other major gap. No authenticated original MP3 has been compared. No new solved LP2 page is claimed.
