# R17/R12/R07 — chapter labels, cuneiform placement, p15 grid rule, and two frozen key tests

Experiment ID: CL-2026-12-14 (layout pass done 2026-12-12 to 2026-12-14). Author: Claude, working for the repository owner. No new verified plaintext.

## Prior ledger IDs
R17 (physical layout, OPEN), R12 (p15 grid invariants, NEGATIVE), R07 (gravity sweeps, NEGATIVE), R15, R19, R21 (page map), CUNEIFORM_SEXAGESIMAL_REGISTER (pixel reading and recurrence count listed as still needed), red-cap audit (2026-12-14-red-cap-coordinate-control.md).

What is new here: a pixel-level placement check of the cuneiform header, a frame-and-label map of every LP2 page image, a full-stop dot-block census, the exact generating rule and reading order of the p15 grid, and two frozen key tests drawn from that artwork. Items marked REPRODUCED were already in the repo or the handoffs and are only confirmed.

## Source, hashes, page convention
- Page images: the standard 75-image Liber Primus scan set, numbered 00–74. Image = physical page + 17 (data/LP2_PAGE_MAP.csv `unified_image_number`). Images below are given as "image N (pK)".
- Transcription: local copy with the rtkd-style delimiter header, `data/claude_layout_2026-12-14/lp.txt`, sha256 e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004. Cross-check against the pinned map: LP2 = 12,956 runes; my section boundaries land on the pinned global0 offsets 0, 729, 1874, 3603, 3612, 5506, 6527, 8051, 9640, 12956, 13041; p0–2 = 262+266+201 = 729.
- "Section" below means a red-initial chapter of my transcription. Section 14 = global0 8051–9640 (1,589 runes). The register's U33B (8051–9519, 1,468 runes) is its first paragraph; the second paragraph (121 runes) starts at the red cap 9519 on p39.

## Findings

### 1. Cuneiform header placement (new pixel check; reading REPRODUCED)
- Reading: top row (17,13)₆₀ = 1033, bottom row (55,1)₆₀ = 3301. My wedge count agrees with the community reading (FlareZ123/liber-primus issue 2024). Crop: `header_image53.png`.
- Recurrence: template match of the header against all 75 images. Normalised correlation 1.0 on images 51–56, 0.948 on image 50, below 0.31 on every other image.
- Placement: image 50 (p33) carries it at the foot of the page, images 51–56 (p34–39) at the head. So it runs exactly over U33B: from the page where 8051 opens to the head of p39, where the red cap at 9519 begins the next paragraph. It is the only top-of-page label in the book.
- Offsets of 1033, 3301, 1032 and 3300 from six origins (book start, LP2 start/end, section 14 start/end): 1 of 20 lands on a full stop. Chance level. NEGATIVE as a pointer.

### 2. Frame and label map (new, from contact sheets `s1.png`, `s2.png`; visual, not a pixel audit)
| Images | Physical pages | Side frame / label |
|---|---|---|
| 17–19 | p0–2 | crosses |
| 20–24 | p3–7 | scrolls |
| 25–31 | p8–14 | trees |
| 32–39 | p15–22 | none (number grid on p15) |
| 40–43 | p23–26 | dragonflies on 41–43 |
| 44–49 | p27–32 | none (wing on 44) |
| 50–56 | p33–39 | cuneiform top label 1033/3301 |
| 57–72 | p40–55 | vines (includes number pages p49–51 and Hollow p54–55) |
| 73 | p56 | hash page |
| 74 | p57 | dotted insect |

Observation: every frame change falls on a page that carries a red cap in the red-cap audit table (p3, p8, p15, p23, p27, p33, p40). The converse fails: caps at p6 (local 72), p39 (local 120) and p54 sit inside a frame block. So frames mark chapters, but not every red cap starts a frame. Interpretation (speculative): frames group the chapters into seven visual blocks.

### 3. Full-stop dot blocks (new census; script `marks2.py`, output `marks2.json`)
- Black 4-dot diamonds: 188 found. Red dot blocks come in three sizes: 11 dots (3-5-3, LP1 only), 13 dots (4-5-4, LP2 only), 10 dots (3-4-3, both).
- 62 of 73 pages match the transcription's full-stop count exactly. 5-dot black clusters on images 57–72 belong to the vine frames; the 23-dot cluster on image 74 is the insect.
- The 10-dot (3-4-3) blocks fence short spans: the 9-rune red title on p15, the numbered list on p36–38 (below), and the lead-in before both the section 15 numbers and the p56 hash.

### 4. Numbered list p36–38 (lengths REPRODUCED; layout new)
Item starts global0 8805, 8944, 9035, 9133, 9229; closing passage 9358. Lengths 139, 91, 98, 96, 129, the same as the register. New: each item opens a line with a red numeral, and small 3-4-3 red blocks fence the list, the same layout as LP1 section 4's "THREE BEHAVIOURS" list (CONSUMPTION / PRESERVATION / ADHERENCE). The paragraph marks do not split the items. No keys tested here; register already reports timing/selection tests negative.

### 5. p15 (image 32) number grid: generating rule and reading order (rule REPRODUCED by name, details new)
- All 16 cells equal |p − 3301| for p = prime(F+1), F = 0, 1, 2, 3, 5, 8, …, 987 (Fibonacci, one 1 dropped). Primes: 2 3 5 7 13 23 43 79 149 263 463 829 1481 2593 4507 7817.
- Order: a spiral that starts at the red cell 3299 (p=2), runs through rows 1–3, then row 4 right to left (4516, 1206, 708, 1820 = 7817−3301, 4507−3301, 3301−2593, 3301−1481).
- The red title above the grid is a 9-rune section fenced by 3-4-3 blocks; the grid heads the 1,894-rune section that runs to p23.
- Earlier handoffs call it a "Fibonacci-index prime grid"; R12 tested its invariants against Roots orbits (negative). This note adds the exact index rule, the spiral order and the bottom-row reversal.

### 6. Coincidence (speculative)
Section 14 is 1,589 runes long. The MASTER_HANDOFF span 354–383 (FIND/FOLLOW YOUR TRUTH) has GP total 1,589. One number matching among many available; no test made.

## Frozen test A — p15 grid as a key on the section it heads (NEGATIVE)
- Hypothesis (frozen before decoding): the grid's 16 values, in spiral or row order, used as a repeating shift, decode the section the grid heads.
- Axes: order {spiral, rows} × values {cell, prime, phi(prime)} × sign {+, −} × F handling {skip, no skip} = 24 configs. One run, no retuning.
- Score: bigram log-likelihood per rune (`solved_methods.sc`), against random 16-term keys (mean −4.958, sd 0.057).
- Positive control: `solved_methods.py` re-decodes the known LP1 sections on import (e.g. the phi(prime) section reads AN END WITHIN THE DEEP WEB), which checks the transcription and alphabet. The scorer was not separately calibrated on planted keys.
- Result: best z = 3.2 of 24. A best-of-24 near 2 is expected by chance (rough, configs are correlated); outputs read as noise. Not English. Script `fibgrid.py`.
- Not covered: Vigenère over word positions only, autokey, grid read as a schedule of addresses.

## Frozen test B — Fibonacci-index primes as an address-and-symbol rule (NEGATIVE, extends R07)
- Hypothesis (schedule chosen from the artwork before looking at runes): for a multiplier m, r[m·a mod 729] = m·r[a] mod 29 holds above chance on p0–2 (729 runes; script asserts index sum 10101).
- Search: the 16 grid primes singly, and their running products. Products divisible by 3 are not invertible mod 729, so a second variant treats 3 as the digit rotation 3(a mod 243) + a//243.
- Null: 16 random multipliers coprime to 729, max per set, many sets. Positive control: the rule planted at 220 addresses gives 205 matches.
- Result: singles 17–31 matches (best p=43 and p=829, 31 each; chance about 25.1). Null max averages 36.1; p(max ≥ 31) = 0.944. The rotation variant gives 17–31 at every step. Output `fibsched_results.txt`, script `fibsched.py`.
- Not covered: other symbol maps (affine, totient), other page windows, Hollow.

## Reproduction
Scripts in `scripts/claude_layout/`, data in `data/claude_layout_2026-12-14/`. Scripts were written in a scratch workspace and read `lp.txt`/`logbi.npy` from `/home/user/cic`; copy both data files and `lp.py` into one folder and change that path. `marks2.py` expects the 75 scan JPEGs named `00.jpg`…`74.jpg`. `an.py` reads `p66.txt`–`p68.txt` (my reading of the section 15 number pages, 80+104+72 = 256 values; 7 tokens differ from the rtkd/iddqd transcription, all I/l/L/i/s-S glyph questions).

## Verdict
Layout: the cuneiform header labels U33B exactly, frames change only on red-cap pages, and the p15 grid has an exact Fibonacci-prime rule with a spiral order. Keys: both artwork-derived tests are at chance. No plaintext.

## Reopen condition
A source that says how a chapter's label (frame, cuneiform, grid) is to be applied to that chapter's runes, or a schedule that a known LP1 section confirms first.

## Next task
Pixel-level audit of where each frame block starts relative to the red cap's line; test whether the seven frame blocks predict any per-block statistic (F count, repeat rate) on held-out blocks before using them as keys.
