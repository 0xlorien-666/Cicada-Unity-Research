# Cicada 3301 / Liber Primus — Claude parallel ledger, 8 Dec 2026

Working investigation. **No new plaintext. No LP2 page solved.**

## Inputs (SHA-256 checked against the handoff)
| input | SHA-256 | status |
|---|---|---|
| cicada_tools-main.zip | e4197198…b104 | matches |
| statements_only.tar.gz | 8320c39d…6796 | matches |
| 761_retuned_A440.mp3, primes_as_phone_tones.wav | — | **not supplied**, so Track D (audio) is blocked |

Code: `ledger/` in the research zip. It uses its own loader (`lp.py`) and none of the handoff's helper code. Every script prints its own output; the commands and their results are below.

## 1. Reproduced (handoff claims checked)
- `checksum_key_recovery.py`: rerun after installing sympy. Its stdout is **byte-identical** to `checksum_key_recovery_results.txt` (`diff` shows nothing).
- `verify_handoff.py`:
  - The LP2 section inventory matches the handoff exactly: rune counts, GP sums, F counts, total 12,956 runes and 458 F.
  - p13 A/B/C give n = 21/7/23 and sums 1033/279/1229. B's GP values are [11,7,47,7,79,61,67].
  - 1595277641 = 1031 × 1229 × 1259.
- `parable_check.py`: the three p57 sentences have 30/30/28 runes and sum to 1259/1031/1229, all prime. The heading has 7 runes and sums to 449. p56 uses TotientPrimeTransformer with interrupt [56].

## 2. Corrections to the handoff
1. **p13 fragment A contains two F runes**, at page positions 31 and 37 (1-based). The handoff lists only C's F runes (51 and 61). Any F-skip model for A has to handle them.
2. **The raw p13 sums cannot be plaintext checksums under any cipher that keeps the letters and only reorders them** (`transposition_test.py`).
   - Reordering keeps letter frequencies, so the fragment would still look like English letter-for-letter.
   - p13's letter-frequency score (IoC) is 0.969. English text scores 1.61–2.0 in 230-rune blocks; every unsolved page scores between 0.825 and 1.099.
   - English-likeness of the fragments, ranked against all same-length windows of solved plaintext: **A and C rank at the 0th percentile; B at the 1.2th.** C is among the least English stretches in the book (8.9th percentile even among unsolved ciphertext).
   - So the 1033 and 1229 sums belong to the ciphertext. They carry plaintext information only if Cicada deliberately designed ciphertext sums, and that is unsupported (see 3d).
3. On the five-dot ellipse, the handoff says it is "not unusual enough without controls". The control has now been run (`ec/ellipse_null.py`): five random dots in the same box give an ellipse this level only **1 time in 258**. That still doesn't make it a cipher instruction.

## 3. New results

### 3a. Verified: Cicada's solved plaintext sentences add up to primes far more often than chance (`prime_habit.py`, `prime_habit2.py`)
I split every solved section into sentences at "." (keeping sentences of 5 or more runes), took each sentence's Gematria sum, and counted primes.

**The control:** shuffle the non-F runes 4,000 times. F runes stay in place, so every sentence keeps the parity (odd or even) of its sum.

| section | prime sentences | expected (null) | p |
|---|---|---|---|
| A Warning | **9/10** | 2.69 | < 0.0003 |
| Welcome | **7/14** | 2.80 | 0.005 |
| The Loss of Divinity | **12/29** | 4.95 | 0.0008 |
| An Instruction | **5/6** | 1.59 | 0.003 |
| Parable | **4/4** (heading included) | 1.15 | 0.008 |
| Some Wisdom / Koan / Koan 2 / An End | 4/10, 3/22, 2/8, 1/4 | ≈ chance | — |
| **All solved** | **47/107** | **21.2** | — |

- **Ordinary English control:** the GPL-3, Apache-2.0 and MPL-2.0 licence texts, put into runes with the same rules, show **no** excess (ratios 0.93, 0.38, 1.06).
- **Lines vs sentences:** line sums are **not** enriched (18/152 vs 22.8 expected). The effect lives at sentence level.
- **Documented:** for at least 5 of the 9 solved sections, sentence sums were built to be prime. The Parable's ID3 number (1031 × 1229 × 1259) is one example of a wider habit.
- **Novelty:** I haven't checked whether the community has published this. Treat it as verified, but not necessarily new.

### 3b. The "prime sentence" test as a key filter (`prime_oracle.py`)
For each section I scored every key in a family of 4,372 (812 affine maps plus 890 key streams × 4 modes) by how many sentences decrypt to prime sums.

- **Positive control:** the true key comes out on top for **A Warning (beats 99.9% of the family) and Welcome (100%)**. It doesn't for the two Koans or An End, whose plaintext isn't prime-designed.
- **Unsolved sections:** the best keys reach z = 3–6. Their English scores are all noise (−6.9 to −7.5; known solves score about −5.5).
- **Shuffle control on the maximum** (`oracle_null.py`):
  - Branches p = 0.20, Cuneiform p = 0.17, Mayfly p = 0.03.
  - Mayfly doesn't survive correction for 9 sections, and none of these keys produces English.
  - **Result: negative** for this family.
- **How strong is the filter?** Random keys give a prime sentence about 15% of the time; true keys about 44%. For a 14-sentence section, about 0.22% of random keys still reach 7 or more primes (binomial calculation). It's a **~450× filter, not an identifier**. Use it alongside exact or English constraints.

### 3c. Blind key length: line sums identify the period (`blind_period.py`)
I gave the search Welcome's first 5 plaintext line sums, but **not** the key length, and tried every period from 1 to 10 by meet-in-the-middle (exact, no carry: 13-bit digits, sums ≤ 2,616).

| period | keys fitting all 5 sums |
|---|---|
| 1–7, 9 | **0** |
| 8 | **1 = DIUINITY** (DIVINITY written in runes) |
| 10 | 3 false fits |

So 5 line sums are enough to find the key length up to period 9. At period 10 they no longer are: a 6th sum is needed. That fits a simple capacity estimate, where each exact sum removes roughly log₂(sum range) ≈ 10 bits.

### 3d. The raw ciphertext of unsolved pages doesn't share the prime habit (`unsolved_raw_primes.py`)
- Overall it's 26/173 prime sentences against 21.7 expected (ratio 1.20). This fits a cipher that doesn't preserve sums. Raw-sum "hits" such as p13 A = 1033 are what chance predicts.
- **One lead:** Wing tree (pages 27–32) has **7/23, p = 0.005**. After correcting for 9 sections, that's about 0.045. Prime sentence sums there: 1109, 9227, 587, 1637, 2203, 2029, 3571. **Plausible, not established.** Worth a dedicated look for a sum-preserving cipher in that section only.

### 3e. Five-dot ellipse vs the text on the same page (`glyph_register.py`, `glyph_register_p7_23_56.csv`)
- I mapped about 185–197 glyph-like ink blobs on each of pages 7, 23 and 56. On every page, the dot ellipse touches only its own 5 dots: **no rune glyph is crossed or enclosed.**
- That rules out the ellipse working as a stencil on its own page. A cross-page stencil (ellipse moved onto facing or grouped pages) is still untested.
- The glyph list is approximate (connected blobs, not checked against the transcription) and still needs to be checked by hand against a sample.

## 4. Ruled out / not to repeat
- Raw p13 sums as plaintext targets under any reordering cipher (2).
- The prime-sentence filter with affine or linear-stream keys on all unsolved sections (3b).
- The ellipse as a same-page stencil (3e).
- From earlier in this session: the number-5 families, flipped reading, EC point streams and EC alphabets, elliptic point counts, and conductors 1033/3301 (no such curves exist, per LMFDB).

## 5. Blockers
- No authenticated 761.mp3 and no supplied audio, so Track D is untouched.
- The glyph list isn't aligned to transcription indices yet. That's the prerequisite for any geometry stencil test.
- There are still no independent numeric targets for p13.

## 6. Next distinct experiments (ranked)
1. **Combined constraint search on the Wing tree.** Look for a key whose decryption keeps the sentence sums prime and scores as English. Start with ciphers that preserve sums locally: transposition inside a sentence, or substitutions that keep each rune's prime value but are keyed by position.
2. **Prime-sentence constraint plus hill-climbing** for period-p Vigenère on each unsolved section, with interrupts allowed only at F. Use the prime count as a hard filter (≥ 40% of sentences) and English quadgrams to rank. First check it recovers Welcome blind.
3. **Align the glyph list to the transcription.** Then test a cross-page ellipse stencil for the page groups {7,23,56}, with shuffled and shifted-ellipse controls.
