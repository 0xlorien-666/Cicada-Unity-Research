# "Think differently": attacks that don't need the key (9 Dec 2026)

**The idea:** every decoder so far guessed a key and scored the output as English. But some information **survives any encryption**: the dots between words are real word breaks, so the **sequence of word lengths** of each unsolved section is exactly the plaintext's. That allows two key-free tests.

## 1. What language is the hidden text? (`diff/language.py`)
- **Method:** compare the LP2 word-length profile (in runes) with LP1's solved English and with 25 languages (frequency-weighted vocabularies put into runes with Cicada's rules).
- **Closest:** **LP1 English** (KL 0.020), then Norwegian 0.023, general English 0.035, Icelandic 0.035, Danish 0.041… The furthest are Finnish and Vietnamese. (KL measures how different two distributions are; 0 means identical.)
- **Verdict (D):** the profile is English-like and closest to Cicada's own English. A foreign-language plaintext isn't supported, so scoring decodes as English was the right choice.

## 2. Does LP2 quote a known text? (`wordlen/wl_search.py`)
- **Fidelity check:** our letter-to-rune rules reproduce Cicada's word lengths for **818 of 818** solved words, so word lengths can be predicted from any English source exactly.
- **Positive control:** a planted 30-word quote from Self-Reliance is found at full length (30).
- **The search:** every unsolved section against 12 texts:
  - LP1 itself;
  - Liber AL;
  - Emerson's *Essays* (including Self-Reliance);
  - Blake's *Marriage of Heaven and Hell*;
  - the KJV Bible;
  - *The Mabinogion*;
  - the *Tao Te Ching*;
  - five unrelated books as controls.

  That's about 1.79 million words of source text.
- **Result:** the longest exact run is 8–12 words in every case. Shuffled-LP2 controls give 8–13. **Nothing beyond chance.**
- **Verdict (D):** LP2 doesn't reuse any long passage (about 15 words or more) from these texts, including LP1 itself.

## 3. Where this leaves things
- **Language:** the plaintext is English, written in Cicada's own style, not quoted.
- **Faster triage for books:** this test checks a candidate source in seconds without the key. Any book Cicada might have drawn on can be tried immediately: Agrippa, Thelema texts, Gibran, Nietzsche, Gödel/Escher/Bach, Jung, and so on.
- **Key-free cribs:** the same word-length channel gives cribs. Every 1-rune word is almost surely A or I, and 2–3-rune words come from a small set (THE = ᚦᛖ, OF, TO, IS…). Those pin down key values at hundreds of known positions without knowing the key family. That's the next "different" route: **recover the key stream itself from word cribs**, then look at what kind of sequence it is.
