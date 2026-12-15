# Crowley's Liber AL vel Legis and the Liber Primus (9 Dec 2026)

**Source text:** the O.T.O. library edition of Liber AL vel Legis (lib.oto-usa.org/libri/liber0220.html). It was used here only for counting and key tests. Short phrases are quoted below; the text itself is not reproduced. Scripts are in this folder.

## 1. Does the Liber Primus quote Liber AL? (`al_overlap.py`)
- **Overlap:** the solved LP text (818 words) shares **no 4-word phrase** with AL (5,895 words). Its 3-word overlaps are generic ("it is the", "the end of", "this is the"), apart from one: **"change this book"**.
- **Theme:** LP's *A Warning* forbids changing the book, "either the words or their numbers". That echoes AL I:54, "Change not as much as the style of a letter".
- **Documented:** the LP doesn't quote AL directly. **Plausible:** it borrows AL's idea of a sacred, unalterable text.

## 2. AL verses that read like instructions for a cipher book (thematic, not tested as proof)
| verse | gist (paraphrased) | possible LP link |
|---|---|---|
| II:55 | obtain the *order and value* of the English alphabet; find new symbols for it | Gematria Primus does exactly this: English letters in a fixed **order**, given prime **values** and new **symbols** (runes). Strongest thematic match. |
| III:47 | mysteries lie in the chance shape of the letters and their position to one another; a drawn line and a "circle squared in its failure" are keys | artwork and layout as part of the key (your art hypothesis) |
| III:73 | "Paste the sheets from right to left and from top to bottom: then behold!" | a page-arrangement instruction, tested below |
| I:46 | 61, 8, 80, 418 (Abrahadabra) | numbers tested as a key |
| II:76 | an unsolved string of letters and numbers ("4 6 3 8 A B K 2 4 A L G M O R 3 Y X 24 89 …") | AL's own unsolved cipher, tested as a key |

## 3. Tests
| test | method | control | result |
|---|---|---|---|
| **"Paste the sheets"** (`paste_sheets.py`) | each art group's pages laid side by side, right-to-left or left-to-right, read across all sheets line by line (and with each line reversed). Then 1,519 key streams (913 formula streams + φ(prime) and prime from starts 0–299 + DIVINITY), through the skip-and-re-roll decoder | Welcome's plaintext encrypted with DIVINITY in pasted order is recovered: **−2.85** | best −4.60 to −4.72 in all 9 groups: **negative** |
| **Liber AL as the key** (`al_keys.py`) | AL as runes (21,626), started at the book start and at every chapter and verse start (221 points), alone and stacked with φ(prime)/prime (±); plus the AL II:76 string and the AL I:46 numbers | English + AL (verse 40) + φ with interrupts is recovered: **−2.85** | best −4.63 to −4.74 for every section and page 7: **negative** |
| **AL verse Gematria Primus sums** (`al_gematria.py`) | all 221 verses through Cicada's rune values; looked for 3301, 1033, 1229, 1031, 1259, 761, 167, 109 | — | **0 hits** (chance predicts 0.25) |

- Background (`deep/runningkey_ioc_test.py`): any English text, AL included, used as a running key on its own is already ruled out by the letter-frequency test.

## Verdict
- **The link is thematic.** AL II:55, "the order and value of the English alphabet" with new symbols, describes the Gematria Primus almost literally. Together with the shared "do not change this book" idea, that is the real Crowley connection.
- **Not the key:** Liber AL's text, its unsolved II:76 string, its key numbers, and its "paste the sheets" page arrangement don't decrypt LP2 under any of the tested models.
- **Still open:** III:47 points at letter *shapes and positions*: in AL's manuscript, the grid page with a line and a crossed circle. That would need a layout and geometry test against the glyph map of the LP pages. The glyph map isn't aligned to the transcription yet.
