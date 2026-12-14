# Liber Primus: section-by-section reference (as of 9 Dec 2026)

**Sources:**
- Transcription and section split: cicada_tools (yo-yo-yo-jbo).
- Art: read from the page scans.
- Statistics: computed here (`explore/`, `ledger/`, `art/`, `geom/`).

**Labels:** **D** documented (verified here) · **P** plausible · **S** speculative.

**Glossary:**
- **IoC:** letter-frequency score. English is about 1.7–1.9; perfectly mixed text is 1.0.
- **Doubles:** share of adjacent identical runes. Chance gives 3.45%.
- **Prime sentences:** how many sentences have a Gematria Primus sum that is prime.

---
## PART 1: the solved front matter (LP1, 15 images in cicada_tools order)

| # | Section | Images | Runes / words / sentences | Cipher (solved) | Art frame | Notes |
|---|---|---|---|---|---|---|
| 0 | **A Warning** | 1 | 184 / 50 / 10 | Atbash (reverse the alphabet) | vine border with insects | **9 of 10 sentences sum to primes** (D). Says not to change the book, "the words or their numbers". |
| 1 | **Welcome** | 2 | 515 / 140 / 14 | Vigenère, key **DIVINITY** (rune spelling DIUINITY), 11 skipped F's | tree-roots frame | 7 of 14 prime sentences (D). Key length 8 recovered blind from 5 line sums (D). |
| 2 | **Some Wisdom** | 1 | 157 / 34 / 10 | plain runes | blank page + cicada + **1033 magic square** (words and numbers) | States that the primes and the totient function are sacred (D, checked in the decoded text). |
| 3 | **A Koan** (+ short "An Instruction" after the cicada) | 4 | 778 / 231 / 22 | Atbash + 3 | bearded figure on a stone tablet | A new heading after the cicada keeps the same method (D). |
| 4 | **The Loss of Divinity** (+ "An Instruction") | 4 | 755 / 197 / 29 | plain runes | robed women | 12 of 29 prime sentences (D). Numbered paragraphs 1–2. |
| 5 | **A Koan** (2nd) | 2 (repo page numbers 107, 167) | 319 / 96 / 8 | Vigenère, key **CIRCUMFERENCE** (rune spelling), 2 skips | lying corpse | Its 13-letter key shows up in the period scan (D). |
| 6 | **An Instruction** | 1 (repo number 229) | 89 / 19 / 6 | plain runes | lying corpse + cicada + **3301 magic square** | 5 of 6 prime sentences (D). |

**Rule seen in LP1 (D):** every change of art frame is a change of cipher method (5 of 5; chance about 0.003). Cicada drawings mark a new heading, not a new method.

---
## PART 2: the unsolved book (LP2, pages 0–57)

Shared by **all** unsolved sections (D):
- IoC about 1.00: fully mixed.
- **Doubled runes about 0.66%** instead of 3.45%: a "no repeat" rule that fires about 81% of the time.
- Word breaks are real English word breaks.
- The key ignores word structure.
- No repeating key up to period about 40.
- No English or book running key, and no key computed from the previous rune.

### 2.1 Sign-post Cross: pages 0–2
- **Text:** 729 runes, 180 words, 9 sentences. GP sum 36,781. F count 34 (**4.7%, high**).
- **Art:** two heavy black **crosses with two crossbars** in the margins on all three pages; **∞-like marks** above and below the text (p0, p1); an **insect** drawing at the bottom of p2. Red drop cap on p0.
- **Stats:** IoC 0.988, doubles 0.55%.
- **Notes:** the cross turns up again **lying sideways** on p22 above a lying body (D, by eye). A high F rate fits many skipped F's (P).

### 2.2 Spirals: pages 3–7
- **Text:** 1,145 runes, 287 words, 17 sentences. GP sum 60,675 (= 75 × 809; 809 is the centre of the 3301 square). F count 26 (**2.3%, low**).
- **Art:** curling **spiral borders** on both sides; red drop caps on p3, p6; a **red line** at the bottom of p7, then the **five-dot figure**.
- **Stats:** IoC 1.004, doubles 0.52%.
- **Notes:**
  - **Page 7 has only 1 F in 208 runes** (D, p = 0.006). That makes it the cleanest page in LP2 for key work.
  - The **five dots on p7, p23 and p56 are one figure, flipped** (D): 23 = 7 flipped top-to-bottom, 56 = 7 flipped left-to-right. They also sit on a **level ellipse** (P, about 1 in 258 by chance).
  - As a stencil, the ellipse gives gibberish (D).

### 2.3 Roots / Branches: pages 8–14
- **Text:** 1,729 runes (= 7 × 13 × 19 = 1³ + 12³ = 9³ + 10³, the "taxicab" number; also 3301 written in octal). 430 words, 28 sentences. GP sum 88,311. F count 66 (3.8%).
- **Art:** a bare **tree on alternating sides** (left on 8, 10, 12, 14; right on 9, 11, 13), roots and branch tips visible; a small mark on the trunk; a **mayfly** on p14. Red drop cap on p8.
- **Stats:** IoC 0.999, doubles 0.52%.
- **Notes:**
  - **p13 fragments** A, B, C sum to 1033, 279 and 1229 in the *ciphertext*. They can't be plaintext checksums: the fragments aren't English-like (D).
  - A two-dot margin mark sits at line 5 on p9 and p14.

### 2.4 Möbius: pages 15–22
- **Text:** 1,903 runes, 491 words, 21 sentences. GP sum 97,607. F count 72 (3.8%).
- **Art, page 15:** red heading, a **4×4 number square** (3299 printed in red; per cicada_tools notes, the numbers spiral from 3299 and may follow |3301 − prime(Fib(i))|), a **∞ / Möbius loop**, red drop cap.
- **Art, pages 16–21:** plain text, no art.
- **Art, page 22:** a short text block, a **sideways cross**, and a **lying corpse** at the bottom.
- **Stats:** IoC 1.001, doubles 0.53%.
- **Notes:** the p15 square is a printed number set, tested as a key and negative (D).

### 2.5 Mayfly: pages 23–26
- **Text:** 1,021 runes, 257 words, 9 sentences. GP sum 52,024. F count 37 (3.6%).
- **Art:** **five dots** at the top of p23 (the flipped copy of p7); red drop cap on p23; **pairs of mayflies, mirrored top/bottom and left/right**, on the edges of p24–26.
- **Stats:** IoC 0.994, doubles 1.08% (highest, but within chance).
- **Notes:** best section-level key in the prime-sentence test (z = 6.3), but p = 0.03 before correction and it produced no English. Noise (D).

### 2.6 Wing Tree: pages 27–32
- **Text:** 1,433 runes, 365 words, 23 sentences. GP sum 74,431 (= 7⁴ × 31). F count 52 (3.6%).
- **Art:** a **cicada wing** at the top of p27 (red drop cap); p28–31 plain; a **blurred dark tree** under the short text of p32.
- **Stats:** IoC 0.991, doubles 0.91%.
- **Notes:** two borderline oddities (P, neither significant after correction):
  - 7 of 23 raw sentence sums are prime (p = 0.005 → about 0.045 corrected);
  - F's sit slightly more often in "OF/IF" slots (p = 0.06).

### 2.7 Cuneiform: pages 33–39
- **Text:** 1,680 runes (= 60 × 28), 436 words, 21 sentences. GP sum 86,896. F count 40 (**2.4%, low**).
- **Art:**
  - the **same two-line cuneiform header** on 34–39, at the top and bottom of 33;
  - **two red drop caps** on p33 and one on p39, each section break marked with **three dots**;
  - **red paragraph numbers 1–5** (1 on p36; 2, 3, 4 on p37; 5 on p38).
- **Stats:** IoC 0.996, doubles 0.71%.
- **Notes:**
  - The header mixes number-like wedges with full signs. The reading is unverified (S).
  - The cicada_tools community reads it as base-60 17,13 / 55,1 = 1033, 3301. Not re-verified here.

### 2.8 Spiral Branches: pages 40–53
- **Text:** 3,008 runes, 762 words, 43 sentences. GP sum 155,581. F count 125 (**4.2%, high**).
- **Art:**
  - **Vine frame on both sides, identical on every page** (a single template, D);
  - beside each spiral, a **ring of five dots**: right ring ●●●●●, left ring ●○●●○ with two faint hollow circles (D, constant on all frame pages);
  - red drop cap on p40;
  - **base-60 number grids** on p49 (bottom), **p50 (whole page, no runes)** and p51 (top): 256 two-symbol numbers;
  - p53: the last lines are **in red**, followed by a **cicada**.
- **Stats:** IoC 1.002, doubles 0.60%.
- **Notes:** the base-60 grid as a key, in all orderings, with skips and re-roll: negative (D).

### 2.9 Hollow: pages 54–55
- **Text:** 308 runes, 76 words, 2 sentences. GP sum 15,876 (= 126²; not a square once the heading is excluded). F count 6 (**1.9%, low**).
- **Art:** **the same vine frame as 40–53** (so by art, this section continues Spiral Branches, D); red drop cap on p54; a **faded grey tree** and a **cicada** on p55.
- **Stats:** IoC 0.981, doubles 0.98%.
- **Notes:** too short for strong statistics.

### 2.10 An End: page 56 (SOLVED)
- **Text:** 85 runes, 4 sentences.
- **Cipher:** subtract φ(prime) for consecutive primes, with one skipped F (rune 56) (D).
- **Art:** red drop cap; a **512-bit hex hash** (the "deep web" hash, target never found); the **five-dot figure** (p7 flipped left-to-right).
- **Notes:** the interrupt F looks exactly like every other F (no glyph variant, D).

### 2.11 Parable: page 57 (SOLVED, plain runes)
- **Text:** 95 runes, 3 sentences + heading. Sentence sums **1259, 1031, 1229**, all prime. Their product, **1,595,277,641**, is the number in the ID3 tag of the 2013 song 761.mp3, where it labels this very text (D).
- **Art:** red drop cap; a **stippled (dotted) insect**.

---
## Cross-cutting facts and leads
- **Art-group F rates differ** (p = 0.007): low in Spirals, Cuneiform and Hollow; high in Cross and Spiral Branches. Page by page, though, this isn't significant, so it's suggestive (P).
- **Prime sentences in solved plaintext:** 47 of 107 vs 21 expected (D). It can be used as a filter on candidate keys (about 450×).
- **Line starts favour wide runes:** that's a layout effect, not a cipher clue (D).
- **Verified rune-position map:** 10,665 boxes, 99.95% shape-consistent (`geom/glyph_map.csv`).
- **2013 material:**
  - the telnet "primes" list = the boot program's 10-per-row table with **rows 3–20 removed** (D);
  - wisdom/folly = 3,368 bytes, which fits an 8-byte block cipher; no password found (D).
- **761.mp3:** 167.02 s (761 reversed); tuned to A ≈ 435; a cicada-like opening; no hidden image, speech or modulated tone (D). An OpenPuff payload is untested (Windows-only).
