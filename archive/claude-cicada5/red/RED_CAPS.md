# The 25 red drop-cap runes (9 Dec 2026)

Scripts: `redcaps.py` (detection and identification), `verify_caps.py` (cross-check and chance). Data: `redcaps.json`.

## Method (independent of the ChatGPT map)
- **Detection:** red pixels on every page image (LP1 section images + LP2 pages 0–57). Keep connected red shapes that are at least 200 px tall: the drop caps.
- **Identification:** each cap is matched against the verified rune templates built from the glyph map.
- **Cross-check:** every cap must be one of the runes that **opens a text block** on its page in the transcription. **25 of 25 pass.** Where the cap opens the page, it equals the page's first transcribed rune in every case.

## The caps, in book order (D)
`R U B W W TH S A A A | S L P A X L U M D NG IA F A AE P`
- **LP1:** A Warning (R), Welcome (U, B), Koan (W, W), Loss of Divinity (TH, S, A), Koan 2 (A), An Instruction (A).
- **LP2:** page 0 (S); page 3 (L, P); page 6 (A); page 8 (X); page 15 (L); page 23 (U); page 27 (M); page 33 (D, NG); page 39 (IA); page 40 (F); page 54 (A); page 56 (AE); page 57 (P).

## The claims, checked (D)
| claim | result |
|---|---|
| 25 oversized red runes | **25** ✓ |
| sum of prime values = 1440 | **1440** ✓ (= 2⁵·3²·5) |
| sum of zero-based indices = 384 = φ(1440) | **384** ✓, and φ(1440) = 384 ✓ |
| one-based index sum = 409; read as hex, 0x409 = 1033 | **409** ✓, 0x409 = **1033** ✓ |

## How surprising is it? (`verify_caps.py`, 200,000 random draws of 25 runes)
- **Index sum equal to φ(prime sum):** P ≈ **0.0007** (about 1 in 1,400).
- **One-based sum equal to 409:** P ≈ 0.0067.
- **Both together:** P ≈ **0.00013** (about 1 in 7,700).
- **Caveat:** these relations were found by looking for links after seeing the data, which lowers the real significance. But "the totient function is sacred" is Cicada's own stated principle (Some Wisdom), and 1033 is one of its two key numbers, so these two tests are natural ones to make, not a long fishing list.
- **Verdict: plausible deliberate design.** It's the strongest "hidden number" result so far that survives a chance test.

## What it implies
- **The caps are ciphertext runes** in the encrypted sections: A Warning, Welcome, the Koans, An End, and the unsolved LP2 caps. So if the relation is deliberate, Cicada built a numeric structure **at the ciphertext level, across the whole book**, including the unsolved pages.
- **Sharper hypothesis:** this revises the earlier view that "raw ciphertext sums carry nothing". Cicada may also have designed some ciphertext-level totals. Raw-sum hits such as page 13's 1033/1229 still aren't plaintext checksums. But they could be deliberate ciphertext-level marks, and that is now worth testing *with chance controls*.
- **Nothing readable:** the cap sequence itself shows no message under any shift or Atbash.

## Next tests this suggests
1. **Do other red elements (red headings and lines, e.g. p7 bottom, p15 heading, p53 last lines) carry the same kind of relation?** They need extracting from the scans; same method.
2. **Do LP2 caps alone, or per section, hit φ, 1033 or 3301 relations,** under the same random-draw control?
3. **Constraint use:** if Cicada tuned the cipher so that ciphertext caps satisfy a global identity, the LP2 caps (S, L, P, A, X, L, U, M, D, NG, IA, F, A) are *fixed outputs* of the unknown key. Each pins one key value at a known position (the first rune of a block), given the plaintext's first letter. That's a crib source if paragraph openings can be guessed.

## Part 2: all red text (headings and red passages) (`redtext.py`, `headings.py`)
- **Source:** the transcription marks red text with `<…>`. Colour measurement on the scans agrees (red share 0.80–1.0 inside those runes).
- **Count:** 36 red blocks in the whole book, 414 runes, total GP **19,949**. The total is prime, which chance gives about 20% of the time, so it's not notable.
- **The page-53 red passage (51 runes, the closing red lines) sums to 2262 = 1033 + 1229.** That is the same total as page 13's fragments A + C, and the same factors (2 × 3 × 13 × 29) (D).
  - **Chance:** about 1 in 2,200 that a 51-rune stretch sums to exactly 2262. About 1.4% that it hits *any* Cicada number or pairwise sum of them.
  - 2262 was itself defined from page 13 after the fact, so: **an intriguing echo, plausible but weak.**
- **Prime red blocks:** 12 of 36 vs about 6 expected (p ≈ 0.015). The LP1 headings are plaintext, so this overlaps the known "prime sentences" habit. LP2 alone: 6 of 17 (137, 661, 1109, 379, 173, 449) vs about 2.9 expected, p ≈ 0.06. **Suggestive.**
- **Page 13 re-test:** the handoff's own controls already settle it. 27.8% of shuffled books contain a natural 1229 hit, and 19% have two disjoint hits from the nine-number list on one page. **Not significant** on its own. The page-53 echo is the only new link, and it is weak.
