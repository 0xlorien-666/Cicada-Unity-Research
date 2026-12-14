# Cicada 3301 / Liber Primus --- Research Handoff

**Portable research brief for continuing with another AI model**\
**Prepared:** 30 November 2026\
**Scope:** Research and hypotheses discussed across the recent Cicada
3301 conversations, including Gematria Primus, the parable, page 15,
primes/emirps, audio leads, base-60 tables, totients, and cipher models.

------------------------------------------------------------------------

## 0. Instructions for the next researcher

Continue this as an open research investigation. Be curious and
experimental, but distinguish rigorously between:

-   **Verified arithmetic / direct observations** --- reproducible from
    stated inputs.
-   **Source-reported findings** --- reported by a repository, paper, or
    prior analysis but not independently reproduced in the current
    session.
-   **Hypotheses** --- plausible interpretations that need tests.
-   **Coincidences / exploratory signals** --- patterns found after
    trying many transformations; do not present them as proof.

Do not claim to have inspected audio or page images unless the actual
files/images have been loaded and examined. Do not treat prior AI
statements as ground truth. Recompute important numerical claims from
source data and preserve scripts, input hashes, and exact reading order.

The user's working intuitions: 1. The answer or at least instructions
for approaching the answer may be **inside the book itself**. 2. The
parable may be a guide to the method, not merely decoration. 3. Runes
may function simultaneously as letters, phonetic units, numbers, and
possibly ideas. 4. Audio and phonetic clues may matter. 5. Look for
relationships between the 29-rune prime alphabet, emirps, totients, base
60, and the book's own wording. 6. Prefer meaningful, independently
reproducible progress over accumulating attractive coincidences.

The user likes an accessible "Eliape" explanation alongside technical
detail.

------------------------------------------------------------------------

## 1. Core object: Gematria Primus

Liber Primus uses a 29-symbol rune alphabet, commonly called Gematria
Primus (GP). Its symbols are assigned the first 29 prime numbers, from 2
through 109.

    GP index Rune/transliteration     Prime
  ---------- ---------------------- -------
           0 F                            2
           1 U                            3
           2 TH                           5
           3 O                            7
           4 R                           11
           5 C/K                         13
           6 G                           17
           7 W                           19
           8 H                           23
           9 N                           29
          10 I                           31
          11 J                           37
          12 EO                          41
          13 P                           43
          14 X                           47
          15 S/Z                         53
          16 T                           59
          17 B                           61
          18 E                           67
          19 M                           71
          20 L                           73
          21 NG                          79
          22 OE                          83
          23 D                           89
          24 A                           97
          25 AE                         101
          26 Y                          103
          27 IA/IO                      107
          28 EA                         109

The alphabet transliterations begin **F-U-TH-O-R-C**, suggesting
"Futhorc," the historical Anglo-Saxon runic alphabet name. That is a
notable self-referential clue, although it does not by itself decode
anything.

### Important distinction

GP rune index, GP prime value, Latin transliteration, and base-60 digit
value are different systems. For example: - GP F has index 0 and prime
value 2. - Base-60 uppercase `F` has digit value 15. - Base-60 lowercase
`f` has digit value 41. - GP EO has prime value 41.

Never conflate uppercase F with lowercase base-60 `f`.

------------------------------------------------------------------------

## 2. The parable and its possible instructions

The parable plaintext was previously transcribed approximately as:

> "LIKE THE INSTAR ... SHED OUR OWN CIRCUMFERENCES ... FIND THE DIVINITY
> WITHIN AND EMERGE"

The exact full transcription and punctuation should be checked against a
reliable page image before quoting it as canonical.

A central user hypothesis is that the parable is methodological
guidance. The wording "shed our own circumferences" is especially
interesting because another solved passage uses a key derived from
**CIRCUMFERENCE**.

### CIRCUMFERENCE → FIRFUMFERENFE

A solved-page key was reported as:

`FIRFUMFERENFE`

This is exactly `CIRCUMFERENCE` with every C replaced by F.

Verified at the level of the reported solved-key transcription;
independently recheck against the ciphertext and decryption if using it
as a foundation.

Facts: - CIRCUMFERENCE has 13 letters. - It contains three C
characters. - In the ordinary Latin alphabet, C→F is a Caesar shift of
+3. - In GP, C/K is index 5 and F is index 0, so the corresponding index
shift is −5 ≡ 24 (mod 29). - The key is reported to use F-skip behavior:
plaintext F is left unenciphered and does not consume a key position.

Do not assume the Latin +3 shift is the same as a GP shift. They are
different operations.

### Why circumference might matter

The conventional circle formula is (C=2`\pi `{=tex}r). The word may
point to: - geometry or circles; - (`\pi`{=tex}) as an infinite running
sequence; - the idea of "shedding" or removing a circular boundary; - a
literal C→F substitution; - or simply the key itself.

These are hypotheses, not settled interpretations. A (`\pi`{=tex})-based
keystream should be tested only with predeclared rules for conversion,
alignment, and F-skip.

------------------------------------------------------------------------

## 3. Primes, totients, and the four emirp pairs

### Four GP emirp pairs

The 29 GP primes contain four pairs whose decimal reversals are also
primes:

  Pair     Prime values   GP indices Rune pairs     Index difference
  ------ -------------- ------------ ------------ ------------------
  1             13 ↔ 31       5 ↔ 10 C/K ↔ I                       5
  2             17 ↔ 71       6 ↔ 19 G ↔ M                        13
  3             37 ↔ 73      11 ↔ 20 J ↔ L                         9
  4             79 ↔ 97      21 ↔ 24 NG ↔ A                        3

Each pair can be treated as a binary switch. Four switches yield
(2\^4=16) configurations. This is a natural finite model to test against
rune ordering, page structures, and numerical sequences.

A previous statistical test of the corresponding transition differences
found no convincing enrichment after including both directions (reported
observed 3,741 vs expected about 3,677; z≈1.25, p≈0.105). A fixed
substitution preserves repeat patterns and frequencies, so it cannot by
itself explain the very low adjacent-repeat rate reported for the
unsolved corpus.

### Totient facts

For prime p, Euler's totient is (`\varphi`{=tex}(p)=p-1). The 29 GP
primes therefore have totients 1, 2, 4, 6, 10, 12, ..., 108.

The known AN END running-key construction was reported to use a
prime-based stream of the form:

\[ (p\_{j+1}-1)`\bmod 29`{=tex} \]

with plaintext F acting as an interrupter: plaintext F is not enciphered
and consumes no prime position. This is an important precedent for an
aperiodic, book-native key stream. Verify the exact prime indexing and
direction from the solved-page source before reimplementation.

### Four emirp ratios modulo 60 --- exact arithmetic

For each emirp pair, compute the second prime divided by the first in
the multiplicative group modulo 60, i.e. multiply by the modular
inverse:

  Switch     Ratio modulo 60
  -------- -----------------
  13→31                    7
  17→71                   43
  37→73                   49
  79→97                   43

These are powers of 7 modulo 60:

-   (7\^1`\equiv7`{=tex})
-   (7\^2`\equiv49`{=tex})
-   (7\^3`\equiv43`{=tex})
-   (7\^4`\equiv1`{=tex}) (mod 60)

Thus 7 has order four modulo 60, and all four switch ratios belong to
the cyclic subgroup it generates.

The product of the four first primes is:

\[
13`\cdot17`{=tex}`\cdot37`{=tex}`\cdot79`{=tex}`\equiv23`{=tex}`\pmod{60}`{=tex}.
\]

Switching choices multiplies this baseline by powers of 7. The resulting
product residue is always one of:

\[ 23,;41,;47,;29 `\pmod{60}`{=tex}. \]

Each occurs in four of the 16 configurations. All four values are GP
primes: - 23 = H - 29 = N - 41 = EO - 47 = X

This is exact arithmetic and an interesting cross-system structure. It
is not yet evidence that Cicada intended this construction. The four
switch ratios are not independent generators; they collapse to four
possible product residues.

### Other prime relationships reported in earlier chats

These should be rechecked computationally before publication:

-   3301 is the 464th prime; 1033 is the 174th prime.
-   Their prime-index difference is 290.
-   3301 and 1033 are digit reversals and both prime.
-   3301 − 1033 = 2268 = 78×29.
-   3301 = 30² + 49².
-   1033 = 3² + 32².
-   Pythagorean representations reported: 3301 = 1501² + 2940²; 1033 =
    192² + 1015².
-   3301 = 1729 in base 8 was previously mentioned; verify conversion
    before reuse (3301 decimal is 6345 in octal, so the prior "1729 =
    3301₈" phrasing may refer to a different identity and must not be
    repeated without checking).
-   3301 and 1033 are related to page-15 values and prime indices, but
    interpretation remains open.

### Claude-derived / externally supplied leads from earlier discussion

A prior Claude research document reportedly identified 29 qualifying
four-digit emirp pairs and highlighted 1033↔3301 as pair 3. It also
reported: - anagram odd Pythagorean legs 1015 and 1501; - factors 5, 7,
19, 29, 79 mapped to GP values TH, O, W, N, NG; - parable metadata
product (1,595,277,641=1031`\times1229`{=tex}`\times1259`{=tex}); - 1031
is twin to 1033; - page-15 center 3299 is twin to 3301.

These are leads from a prior analysis, not independently verified in
this handoff. Ask for / inspect the original Claude PDF or notes if
available.

------------------------------------------------------------------------

## 4. Page 15 and Fibonacci / prime-index pattern

A prior analysis reconstructed the page-15 4×4 numerical square using:

\[ S_n=`\left`{=tex}\|3301-p(F_n)`\right`{=tex}\| \]

where (F_n) are Fibonacci numbers at selected indices and (p(k)) is the
prime at zero-based index k.

Reported selected Fibonacci indices:

`0, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144, 233, 377, 610, 987`

Reported sequence:

`3299, 3298, 3296, 3294, 3288, 3278, 3258, 3222, 3152, 3038, 2838, 2472, 1820, 708, 1206, 4516`

The reconstruction was described as exact in a prior session, but the
last values and prime-index convention need independent reproduction. In
particular, the sequence changes behavior when (p(F_n)\>3301), so
absolute value is part of the stated construction. Verify every term
with code and compare against the page image.

Other page-15 explorations included: - concentric/magic-square rings; -
possible (`\varphi`{=tex}(91)=72) relationship; - numerical spirals and
grid arrangements.

No verified decryption of unsolved text resulted from these
explorations.

------------------------------------------------------------------------

## 5. Base 60 / sexagesimal table on pages 49--51

### Historical context

Base 60 (sexagesimal) has a long history in Mesopotamian mathematics.
Sumerian and Babylonian traditions used sexagesimal arithmetic;
Babylonian astronomers used it extensively; Greek astronomers such as
Ptolemy transmitted and developed sexagesimal astronomical notation;
medieval Islamic astronomers also preserved and developed these methods.

The historical origin is not fully settled. Theon of Alexandria later
suggested 60 was chosen because of its many divisors, but this is a
historical explanation, not a proven account of the original choice.

60 factors as (2\^2`\times3`{=tex}`\times5`{=tex}), has 12 divisors,
and:

\[ `\varphi`{=tex}(60)=16. \]

The 16 residues coprime to 60 are:
`1, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 49, 53, 59`.

### Reported table layout

  Page      Rows   Columns   Tokens
  ------- ------ --------- --------
  49          10         8       80
  50          13         8      104
  51           9         8       72
  Total       32         8      256

The first two pages contain (80+104=184) tokens. The full three-page
table contains 256. This likely resolves a previous apparent discrepancy
between an "184-byte grid" report and a "256-byte payload" report: they
may refer to the first two pages versus all three pages. Still verify
the scan and exact token transcription before treating the counts as
canonical.

### Base-60 alphabet / conversion

Reported digit mapping:

-   `0–9` → 0--9
-   `A–Z` → 10--35
-   `a–x` → 36--59

A two-character token (d_1d_2) represents (60d_1+d_2), with the
characters interpreted as digit values.

Examples: - `3N`: 3×60 + 23 = 203 - `3p`: 3×60 + 41 = 221 - `2l`: 2×60 +
47 = 167

The 256-token stream is interpreted as byte values 0--255. The maximum
leading digit is 4; for values ≤255, a leading 4 permits only
second-digit values ≤15. The reported observed tokens fit this. Base 61
or 62 would impose stricter remainder limits and reportedly fail for
observed values. This supports base 60 over nearby bases, subject to
checking the original token transcription.

### The missing lowercase `f`

Lowercase `f` has base-60 digit value 41. It is reported as the only one
of the 60 possible second-digit/remainder values that never occurs in
the 256-token payload. Corresponding missing byte values would be 41,
101, 161, and 221.

A previous calculation estimated: - probability that a particular
preselected remainder is absent in 256 uniform bytes:
((252/256)\^{256}`\approx1.77`{=tex}%); - probability that at least one
of 60 possible remainders is absent: about 56.9%.

Therefore the absence of `f` is suggestive only if the value 41 was
predicted independently in advance. It is not proof of an F-skip
mechanism.

Important symbol distinction: - GP F = prime 2, index 0. - Base-60
lowercase f = digit value 41. - GP EO = prime 41. The missing base-60
`f` numerically corresponds to GP EO, not GP F.

### Reported payload statistics (must reproduce from exact bytes)

A previous Python analysis of a corrected 256-byte hex stream
reported: - 256 bytes; - 161 distinct values; - Shannon entropy ≈7.16965
bits/byte; - 49.4% one bits; - byte sum 33,006; - sum mod 29 = 4; - sum
mod 60 = 6; - XOR = 148; - 102 or 103 printable ASCII bytes depending on
transcription version; - longest printable run 5; - first base-60 digit
quotient counts: 0:60, 1:58, 2:65, 3:56, 4:17; - expected counts for a
uniform 0--255 byte stream: 60, 60, 60, 60, 16; - chi-square ≈0.8125 for
those quotient counts; - no horizontal adjacent equal bytes; 3 vertical
equalities in one 32×8 layout.

These statistics are source-version dependent. The exact corrected hex
stream and cell-by-cell source are needed. Three cell corrections were
mentioned at indices 45, 50, and 246 (zero-based): 0x6b, 0x2f, 0xc6. Do
not assume these are canonical until independently checked.

### Eight columns / four pairs

The 256 values can be arranged as 32 rows × 8 columns. A proposed next
experiment is to pair columns: - (0,1) - (2,3) - (4,5) - (6,7)

Test whether these four pairs correspond to the four emirp switches.
Candidate operations: - pairwise XOR; - modular addition/subtraction; -
interleaving; - reversing one or both columns; - row-major versus
column-major readout; - treating columns as selectors or indices, not
key values.

Use shuffled/randomized controls and correct for multiple testing. Do
not claim a match merely because one of many transformations produces a
suggestive number.

### Reported previous elimination tests

A research ledger reportedly tested: - 337,944 configurations using
payload-derived keys (payload mod 29, both variants, forward/reverse,
additive signs, Beaufort, Atbash, offsets over 55 pages and corpus):
best score −6.385, no convincing English. - 4×64 digest hypotheses; - AN
END hash; - XOR with P.S. digits; - alternative bases 59/61/62/64 as
keys; - 32-byte-block SHA-256, SHA3, Blake2s preimage tests using 37
Cicada-related strings × 3 algorithms × 16 blocks: zero hits; - common
container signatures (PGP, gzip, zip, PNG, DER, base64); - repeating-key
XOR; - hidden image/QR interpretations.

These are reported eliminations, not independently rerun here. Ask for
the elimination ledger and exact scripts/data before relying on them.

------------------------------------------------------------------------

## 6. Modulo-29 exploratory test

A previous assistant reported chi-square tests of byte residues modulo
29, because GP has 29 symbols:

  Portion          Bytes   Reported chi-square   Reported approximate p
  -------------- ------- --------------------- ------------------------
  Page 49             80                 42.80                    0.036
  Page 50            104                 34.74                    0.178
  Pages 49--50       184                 51.23                   0.0047
  Page 51             72                 22.02                    0.780
  All pages          256                 54.35                   0.0020

**Critical warning:** these statistics were not accompanied by the full
raw byte stream, code, or degrees-of-freedom details in the
conversation. They are provisional and must be independently reproduced.
Also, many transformations were tested, so ordinary p-values do not
account for multiple comparisons. A residue imbalance may be real but
not necessarily intentional or decodable.

The apparent difference between the 184-byte portion and 72-byte tail is
a promising question: are pages 49--50 one object and page 51 another,
or is this a sampling fluctuation?

------------------------------------------------------------------------

## 7. π in base 60

The sexagesimal expansion of π begins:

\[ `\pi=3`{=tex};8,29,44,0,47,25,53,7,24,57,`\ldots`{=tex} \]

This means: - integer part 3; - fractional sexagesimal digits 8, 29, 44,
0, 47, 25, etc.

A prior test reduced fractional digits modulo 29 and reported this
initial GP-index sequence:

`8, 0, 15, 15, 18, 25, 24, 7, 24, 28, 7, 17, 14, 4, 0, 7, 10, 3, 12, 17...`

Interpreted as GP indices:
`H F S S E AE A W A EA W B X R F W I O EO B...`

A simple direct comparison of π digits / byte constructions against the
payload did not yield a convincing alignment. This does not eliminate
more structured π-derived keys, but future tests must predefine: - use
of integer part or fractional digits; - digit grouping; - modulo 29,
modulo 256, or another mapping; - start offset; - direction; - F-skip
handling; - whether digits are consumed for skipped F runes.

Do not search arbitrary offsets and mappings without a multiple-testing
control.

------------------------------------------------------------------------

## 8. Audio investigations

Two audio leads have appeared.

### INTERCONNECTEDNESS

Reported metadata: - duration 277.159183673469 seconds; - sample rate
44.1 kHz; - 12,222,720 samples; - repeated waveform delay reported as
11,559,607 samples = 262.1226 seconds; - factorization of delay:
1723×6709, both reported prime.

The title "INTERCONNECTEDNESS" reportedly has GP value 772, whose
reversal is 277. The duration is approximately 277.159 seconds.

These are interesting numerical coincidences, but the current assistant
did not directly load the audio file. The waveform measurements came
from prior research/reporting and should be verified from the actual
file.

### 761.mp3 --- "The Instar Emergence"

Reported metadata: - duration 167 seconds; - 44.1 kHz; - 192 kbps; -
joint stereo.

Prior unverified reports mentioned high-frequency content around
15.4--16.1 kHz, notches below 500 Hz near 1:56, and possible tempo
changes 135→145→125 BPM. These are not confirmed by direct analysis in
this session.

### 290th prime / 761 connection

The 290th prime was calculated as 1889. A prior note observed
(1889\_{10}=761\_{16}) (hexadecimal). The audio filename 761 and title
"The Instar Emergence" were associated with this lead. Verify the
intended indexing and any metadata context.

**Important:** the user previously could not upload the audio due to
file-size limits. Do not claim to have listened to either audio file. If
accessible through an archive, download the exact original, record its
hash, and analyze it.

------------------------------------------------------------------------

## 9. Cipher statistics and known constraints

A previous research report described the unsolved rune corpus as 12,956
runes. It reported: - 29 rune frequencies approximately uniform; - only
86 adjacent identical rune pairs out of 12,955, versus roughly 446.7
expected under an independent uniform model; - adjacent-repeat rate
≈0.664%; - no convincing short key period from 2--150; - repeat rates at
lags 2--87 reportedly within 3 standard deviations of chance; - ordinary
additive Vigenère with an independent key reportedly excluded under a
particular English-language model, with assumptions caveated; -
arbitrary per-position permutations remain a broad surviving class; -
OTP-class behavior cannot distinguish a true external one-time pad from
a short-seed-derived keystream.

A separate earlier conversation mentioned a lag-5 correlation z≈3.75 and
p≈0.0086, but a later research source said lag repeat rates 2--87 were
within 3 SD. This discrepancy may reflect different definitions (e.g.,
within-word versus corpus-wide) or a previous error. Do not reuse the
lag-5 result until reconciled.

A solved-page F-interrupter rule reportedly requires plaintext F, not
ciphertext F, to trigger the skip; otherwise the known key fails. This
is important when testing new key streams.

------------------------------------------------------------------------

## 10. Parable line sums and other prime observations

Earlier work reported: - Three parable line sums: 1259, 1031, 1229; all
primes and all decimal emirps. - Their product: 1,595,277,641, reported
as prime. - Reversal: 1,467,725,951, also reported prime.

These need direct recomputation from the exact plaintext transcription
and line boundaries.

A WARNING page was reported to have nine line sums, all prime; two were
identified as emirps (1009 and 769), and two as palindromic primes (757
and 353). Verify from the page and exact rune values.

SOME WISDOM line sums reportedly included 853↔358 (not a prime
reversal), 1039↔9301, 1237↔7321, and 157↔751. Some are emirp
relationships; some are not. Recompute all rather than relying on
memory.

------------------------------------------------------------------------

## 11. Historical / semantic rune angle

The user is interested in runes as more than numeric substitutions:
phonetic values, letter names, historical rune meanings, and ideas may
all matter.

Potential research directions: - Anglo-Saxon Futhorc rune names and
historical semantic fields; - phonetic values of digraphs such as TH,
EO, NG, OE, AE, IA/IO; - whether the transliteration sequence
F-U-TH-O-R-C is a deliberate self-reference; - whether semantic meanings
map to the parable's "instar," "shedding," "circumference," "divinity
within," and "emerge" language.

Keep historical rune scholarship separate from modern esoteric
correspondences. Do not assign a rune meaning solely because it fits a
desired theory.

------------------------------------------------------------------------

## 12. What has not been solved

As of this handoff: - No verified plaintext solution for the remaining
unsolved Liber Primus pages has been produced in these conversations. -
No direct successful decryption has been established from the 184/256
base-60 table. - No convincing direct π-derived key alignment has been
established. - No base-60 payload hash/digest/container interpretation
has been confirmed. - The four-emirp/base-60 subgroup is exact
arithmetic but its relevance to Cicada is unproven. - The missing
base-60 `f` is an intriguing omission, not a demonstrated F-skip
instruction. - Audio measurements and waveform interpretations need
direct reproduction.

------------------------------------------------------------------------

## 13. Recommended next experiments

### Priority 1 --- Establish canonical source data

1.  Obtain high-resolution scans of pages 49--51.
2.  Transcribe every two-character token independently.
3.  Record page, row, column, token, decoded value, and confidence.
4.  Compare at least two independent transcriptions.
5.  Publish the exact 256-byte hex string and SHA-256 hash.
6.  Also publish the 184-byte prefix and its hash.
7.  Confirm whether page 51 is structurally part of the same table or a
    separate continuation.

### Priority 2 --- Reproduce modulo-29 statistics

1.  Recompute byte mod 29 frequencies from canonical bytes.
2.  Report chi-square, degrees of freedom, expected counts, and exact
    p-value.
3.  Test page-level, row-level, and column-level partitions.
4.  Use permutation/randomization tests that preserve the relevant
    structural constraints.
5.  Correct for multiple comparisons.
6.  Compare against simulated uniform bytes and against random
    permutations of the same byte multiset.

### Priority 3 --- Four emirp switches

1.  Enumerate all 16 configurations.
2.  Verify the modulo-60 ratio group and product residues.
3.  Test whether the four resulting GP primes (23, 29, 41, 47) appear in
    predicted positions or frequencies, not just somewhere in the
    payload.
4.  Compare four paired columns of the 32×8 table to the four switches.
5.  Try XOR, addition, subtraction, interleaving, and reversals only as
    a predeclared finite test family.
6.  Compare results to shuffled controls.

### Priority 4 --- π / circumference

1.  Reconstruct the solved CIRCUMFERENCE key from source.
2.  Verify the exact F-skip semantics.
3.  Test π digits as a key with a small, predeclared set of mappings and
    offsets.
4.  Compare performance to random digit streams and other irrational
    constants.
5.  Check whether "shed our own circumferences" suggests removing C
    runes, replacing C with F, or removing circular boundaries in a
    grid.

### Priority 5 --- Page 15 and parable

1.  Recompute the Fibonacci-index/prime sequence exactly.
2.  Verify the 4×4 page-15 grid orientation.
3.  Recompute line sums from exact parable text.
4.  Test whether the parable gives an algorithm that predicts any
    independent page feature.
5.  Do not keep only the matches; record failed predictions too.

### Priority 6 --- Audio

1.  Retrieve exact original files from archive/source.
2.  Hash the files and preserve metadata.
3.  Inspect waveform, spectrogram, channels, repeated sections, and
    sample-accurate delays.
4.  Test phonetic hypotheses only after establishing the signal's actual
    content.
5.  Keep reported metadata distinct from directly measured values.

------------------------------------------------------------------------

## 14. Source and provenance notes

Previous chat responses referenced these source IDs. They are
conversation-local citation handles and may not resolve in another
model/session. Use them as a retrieval checklist, not as permanent
citations:

-   `turn998124view0`, `turn998124view1`, `turn998124view2`: Campaign
    VII base-60 payload report and corrected byte stream.
-   `turn410418view0`, `turn410418view1`: elimination ledger for base-60
    payload tests.
-   `turn929852search1`: master tracker.
-   `turn929852search10`, `turn993240view2`, `turn947244view0`: base-60
    / rune-cipher statistical article and F-interrupter discussion.
-   `turn993240view1`: OTP-class interpretation and corpus notes.
-   `turn929852search4`: grid inspector for pages 49--51.
-   `turn929852search5`: per-page statistics.
-   `turn929852search6`: elimination ledger.
-   `turn886711view1`, `turn886711view2`: circumference key and base-60
    source material from earlier assistant citations.
-   `turn105499search1`, `turn105499search0`, `turn105499search4`:
    historical/base-60 and circumference-key citations from earlier
    assistant answer.
-   `turn306895view1`, `turn306895view2`, `turn306895view4`: payload,
    modulo-29, and F/C-related claims from later assistant answer.
-   `turn507265view0`, `turn507265view1`, `turn507265view2`: historical
    base-60 and table-layout references.
-   `turn341988search0`, `turn341988search7`, `turn341988search2`,
    `turn341988search11`: discussion of 184 versus 256 token scope.

When continuing, recover actual repository URLs, paper titles, archive
links, and source documents. Avoid citing these opaque handles in a
final public report.

------------------------------------------------------------------------

## 15. Suggested opening prompt for another AI model

You are continuing an independent research investigation into Cicada
3301 and Liber Primus. Read this handoff fully. Your job is to reproduce
and extend the work, not merely summarize it.

Start by: 1. identifying which claims in this handoff are directly
verifiable from the supplied arithmetic and which require source files;
2. independently checking the GP prime table, emirp pairs, modulo-60
ratios, and four resulting product residues; 3. retrieving or requesting
the exact page 49--51 scans and canonical token transcription; 4.
reproducing the claimed modulo-29 statistics from the exact bytes; 5.
investigating whether the 184-byte prefix and 72-byte tail have
different structures; 6. testing the four emirp switches against the
eight table columns with controls; 7. revisiting the
CIRCUMFERENCE→FIRFUMFERENFE key and plaintext-F skip rule; 8. treating
the parable as a possible instruction set, while distinguishing evidence
from interpretation.

Do not claim to have accessed files, listened to audio, or reproduced
tests unless you actually have. Provide code, exact inputs, and
reproducible outputs for every new numerical claim. Keep an explicit
ledger of tested models and null results. The goal is independently
verifiable progress toward a solution.
