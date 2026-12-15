# 761.mp3 "The Instar Emergence": full analysis (9 Dec 2026)

**Input:** `AUDIO/761.MP3` taken from the 2013 Cicada OS ISO (ISO MD5 74062dee…, matches the archive's expected hash).
- File SHA-256 83008217…a460, identical to the rtkd/iddqd copy.
- This is the **2013 copy**, not the "retuned" derivative in the ChatGPT pack (that one is ID3 v2.4/Lavf and 166 s).

Scripts: `frames.py`, `padding.py`, `spectro.py`, `lines.py`, `tone15646.py`, `spectro2.py`, `tuning.py`. Figures are the PNGs in this folder.

## 1. Container and metadata
- **Tags:** ID3 **v2.3**, 206 bytes.
  - `TIT2` The Instar Emergence; `TPE1` 3301.
  - `TXXX` description **"Parable 1,595,277,641"**, whose value is the full Parable text ("Like the instar, tunneling to the surface / We must shed our own circumferences; / Find the divinity within and emerge.").
  - So in the original file, the factored number *labels* the Parable text. That fits the finding that the three Parable sentences sum to 1259, 1031 and 1229.
- **Encoding:** LAME 3.98, CBR 192 kb/s, 44.1 kHz, joint stereo. 6,397 frames; 7,365,632 samples = **167.02 s**.
- **Container steganography: none found.**
  - No bytes outside frames (0 junk bytes, nothing after the last frame).
  - Private, copyright, original and emphasis bits are constant in every frame.
  - The padding bits follow LAME's deterministic rule exactly. The only exception is frame 0, which is the LAME "Info" header frame, as expected. So no data is hidden in header bits.
- **Number note (documented, meaning speculative):** the title number **761 reversed is 167**, the length in whole seconds. Both are prime: an emirp pair like 3301/1033.

## 2. Spectrum (FFT / STFT)
| feature | measurement | reading |
|---|---|---|
| Music band | almost all energy below ~6 kHz; sparse transients up to the 16 kHz cut-off | the music was produced or band-limited to about 6 kHz |
| **Steady tone at 15,646.15 Hz** | 62 dB above its neighbours, about −96 dBFS in the **left** channel (−107 right); present for the whole track | see §3 |
| Faint tone at 7,779.8 Hz | 32 dB above neighbours, part of the track | not a harmonic of 15,646 (ratio 2.011) |
| **Opening burst 0.55–4.05 s** | band-limited noise centred ~6 kHz (4.5–7.5 kHz) plus a tone near 1.3 kHz | an insect-like buzz (cicada calls sit around 5–7 kHz); whitened view shows **no image or text** |
| Drone | harmonic series with f₀ = **68.68 Hz** (137, 206, 274, 343 Hz…) | C♯2 played flat |
| Gap 107–115 s | everything above ~1 kHz cut | a musical filter sweep |
| Whitened side channel, sub-bass, log-frequency views | — | **no hidden pictures, text or tone patterns** |

## 3. The 15,646 Hz tone: a carrier or an artefact?
- **Sidebands:** a single sharp line with no sidebands, so it isn't keyed with data.
- **Demodulation:** at 100 samples/s there are no phase jumps (the largest is 1.1 rad in 10 ms, which is noise). The amplitude just follows the music's level, which looks like MP3 quantisation noise on top.
- **Frequency drift:** smooth, 15,646.20 → 15,646.10 Hz over the track, with a parabolic phase curve. That's how an **analogue oscillator** behaves (equipment whine, mostly in the left channel). A digitally added tone wouldn't drift.
- **Not a TV line frequency:** PAL 15,625 Hz and NTSC 15,734 Hz are crystal-locked, and 15,646 matches neither.
- **Plausible:** a recording-chain artefact that hints the piece passed through analogue hardware. **Not a message.**

## 4. Tuning (`tuning.py`)
- **Measurement:** 28,860 spectral peaks sit on average **−21 cents** from the A = 440 grid (Rayleigh test z = 789, so the offset is real, though the spread is wide).
- **Implied reference:** A4 ≈ **434.7 Hz**. That's close to the historical French standard A = 435 ("diapason normal", 1859). The drone at 68.68 Hz agrees (C♯2 at A = 435 is 68.5 Hz).
- **Documented:** the track is tuned about a fifth of a semitone flat, which explains why the ChatGPT pack made a "retuned to A440" copy.
- **Speculative:** whether "435" (= 3 × 5 × 29) is meant as a clue.

## 5. What was not possible here
- **OpenPuff:** Cicada hid a file in an MP3 with **OpenPuff 4.0** in 2014 (`interconnected.mp3` → `magicsquares.txt`, password 33011103, per the iBotPeaches archive). OpenPuff is closed-source Windows software and can't run in this workspace.
- **MP3Stego:** also needs a password and the matching tool.
- **So:** a hidden payload of that kind in 761.mp3 **cannot be ruled out** here. Testing it needs a Windows machine with OpenPuff 4.0 and candidate passwords: 1595277641, 3301, 1033, 761, 167, and the Parable words.

## Verdict
FFT and spectrogram analysis of the authentic file show **no hidden image, text, tone code or modulated carrier**.

What it does show:
1. The ID3 number labels the Parable text.
2. The 761 ↔ 167 s emirp pair.
3. A deliberate-looking flat tuning (A ≈ 435).
4. An insect-like opening.
5. An analogue whine at 15.6 kHz.

The remaining open channel is password-protected MP3 steganography (OpenPuff/MP3Stego), which these tools can't test.

## 6. Reverse playback (backmasking) check (`reverse_speech.py`, `reverse_control.py`, `reverse_windows.py`, `palindrome.py`)
- **Speech recognition, forward and reversed:** OpenAI Whisper "small", run on 8-second windows every 4 s, each window transcribed on its own. Run on the mid (L+R) and side (L−R) channels.
  - **Positive control:** a spoken sentence was reversed, mixed into the music, and the whole track played backwards. Whisper read it back: "The primes are sacred, the to[tient] function is sacred, all things should be encrypted." It worked at **−6 dB** and **−12 dB** below the music. It missed at −18 dB.
  - **Real track:** **0 speech detections** forward and reversed, on both channels.
  - **Documented:** no backmasked or hidden speech louder than about −12 dB relative to the music. Fainter speech can't be excluded with this method.
  - A first full-track pass with Whisper "base" only produced looping hallucinations ("I'm going to go to the other side"), even on the planted control. That is a known failure on long music, so that pass was discarded, and the windowed method above replaces it.
- **Is the music a palindrome?** (Fitting 761 ↔ 167.)
  - **Pitch content (chroma, 10-s half-spans):** the best score is 0.947 at 147 s. That equals the 95th percentile of a shifted-null. **Not significant.**
  - **Rhythm:** the highest score is 0.86 around 10 s. That's the steady pulse at the start, which reads the same backwards because any regular beat does. **Not meaningful.**
  - **Whole track vs its reverse:** correlation 0.16. **No.**
- **Playing it backwards** just moves the cicada-like buzz from the start to the end. The spectrogram of the reversed track is the same picture mirrored. Reversal reveals nothing that the forward analysis doesn't.
