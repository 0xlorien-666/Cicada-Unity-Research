# Claude cicada5 workspace → Unity ledger crosswalk (2026-12-15)
Code and notes mirrored in archive/claude-cicada5/ (text only; see its README). Each item: ledger ID, status, where.

## Independently reproduced claims
- R01 (repeat deficit) — consistent: anti-repeat rule acts on the continuous rune stream (inside words 0.71 %, across '-' 0.88 %, across sentence marks 1.09 %, χ² p .55) and on runes, not Latin letters (single-letter 0.22×, multi-letter 0.21×, letter-collision pairs 1.10×). Hollow has it (3/306 vs 10.6), p56 does not (2/84 vs 2.9). synth/SYNTHESIS_2026-12-10.md.
- R25 NEW (ESTABLISHED, reproduced from the supplied LP2 report): cipher form c_u = c_{u−1} + GP(p_u) + X_u (mod 29). In U15 (Möbius) a blind scan of 60 lags × 29 shifts under that form ranks (lag 28, shift 24) first of 1,740; under letter-index Vigenère it ranks 1,482. Frame phase u ≡ 8 (mod 80) recovered exactly. diffgp/DIFFGP.md, verify_u15.py.
- R26 NEW (EXPLORATORY, replicated): lag-11 "+15" page parity — (c_i − c_{i−11}) ≡ 15 within pages: even 193/6,193, odd 285/6,158 (identical to the 12 Dec report). Rank 1 of 1,160 lag×shift cells (lags 1–40); page-label permutation null for the max: p = 0.018. Present in 7/9 sections; flat in Spirals and Möbius; ciphertext-level only (same scan on d_i: p .83); scattered singles. Word-parity lag-5 echo replicated: even index-sum words 75 vs 43.4 expected, odd 29 vs 35.4. machine/MACHINE_2026-12-12.md.

## Corrections / framing for existing rows
- R03: the "exact target prefix totals → 4 candidates" step leaks the answer. Consecutive prefix totals differ by one rune, and a rune's index (or GP) identifies it, so prefix totals for lengths 2–7 ARE runes 3–7; the length-2 total leaves the pairs (11,26),(13,24),(24,13),(26,11). All 214 seven-rune LP2 words behave this way (2–12 candidates). Any 131040→1 narrowing that used target-derived prefixes is not a prediction. h1214/prefix_leak.py.
- R08: automatic. Units mod 729 are cyclic; every order-243 unit generates the same subgroup, so 1033^55 ≡ 3301 and the identical cycle inventory follow from both having order 243. Order 243 ⇔ u ≡ 1 (mod 3), u ≢ 1 (mod 9). 1033 and 3301 are anagrams → digit sum 7 → both ≡ 7 (mod 9). x→7x has the same inventory. h1214/exact_checks.py.
- R06: see research/2026-12-15-r06-frozen-transfer.md (global p ≈ 0.011; frozen transfer negative).
- R15: magic-square fold claims verified but structural (true of every 180°-symmetric magic square of that size); odd 2×2 blocks of the 3301 and 91-centre squares have linear orders 28 and 14; no shared fixed point / no AGL(1,29) in the natural construction; 7×7 odd block order 280, not Singer; random-square controls: 88/150 menus give 28&14, 134/150 give a Singer cycle; Singer difference-set and √29 Fourier properties are theorems. squares/SQUARES.md.

## Negative batteries (NEGATIVE; extend R19)
Under the R25 form with re-draw and zero-key handling (decoder diffgp/ddecode.py, planted controls z 18–19):
- 12,042 seeded streams (32 generators, key mod 29 and 30-folded; seeds = 54 Cicada PGP signature times, Jan-4/5 midnights, ~110 book numbers/Gematria sums/hash prefixes, 43 book strings) — no signal. Extends the report's seeds 0–999,999 to large seeds.
- 18,441 formula streams (φ(p) family incl. φ², φ³, σ, λ, primitive roots, p_(p_n), gaps, GP cycle; Fibonacci/Lucas/π/e/√5/φ digits base 29; all 841 linear keys) — no signal; linear keys are inflated by the decoder itself (shuffled-page control).
- Earlier index-Vigenère batteries in the workspace (seeds/, ladder/, p54_57/, streams) tested the wrong equation; their negatives do not carry over to R25.

## Other workspace results (reference)
- R22/R17 context: 761.mp3 FFT, reversal, 15,646 Hz tone (audio/AUDIO_761.md); glyph map 10,665 boxes (geom/); red drop caps GP 1440 / index 384 (red/RED_CAPS.md).
- 2013 ISO (no Unity row; candidate R27): /tmp/wisdom and /tmp/folly are separate identical 3,368-byte files, mtimes 2013-01-03 01:23:42 and 01:25:10 UTC, the last Cicada files on the image (message.txt.asc 00:08:46). Passphrase (584 + 154 boot-metadata strings), XOR, lag and LP2 p49–51 256-byte-block-as-key (3,006 constructions) attacks all negative with positive controls. wisdom/WISDOM_FOLLY.md, machine/block_vs_wisdom.py.
- Fan site "Cicada Clock" reviewed: not a Cicada source; its PGP block is an Ed25519 key created 2026-12-10 (clocksite/CLOCKSITE.md).
