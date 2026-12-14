# 761.MP3 continuation — 2026-12-14
Original input SHA256 83008217439110c3b824898af73b99cb2cf0657dda88cb363c3aa34a4ec0a460. User provided original 761.MP3 in chat; retain this hash. Archive authentication still outstanding. Do not substitute the retuned audio or synthetic DTMF file.

## Prior work not to repeat
Review README.md in Cicada_761_Original_Audio_Analysis.zip and master handoffs dated Dec12/14. Original metadata parable product = 1259*1031*1229. Already measured basic stereo/FFT/spectrogram, carrier frequency/drift/amplitude, sample mod3, frame header mod3, MP3 reservoir gaps and common signatures, beat/tempo proxies and 30:30:28 segmentation. Earlier magic-square/Fourier and rune-reflection experiments are separate; no independent bridge identified. Synthetic reconstructions are not plaintext discoveries.

## New work
- 80 alternating seconds of left carrier train, 80 held out. Phase polynomial degree 1/2/3/4 coherence left .123/.913/.947/.987; right .134/.908/.942/.987. Coherence is amplitude-weighted phase concentration, not percent of variance explained. Quartic residual left RMS .150 rad. Interleaved validation tests interpolation, not long-term forecasting; right shares source. Phase drift smooth; ordinary interference plausible, not proved. Aliased harmonics 2–5 not convincingly coherent versus nearby offset controls. Exploratory periodic residual fits did not establish an encoded period; 88s spans fewer than two cycles and is confounded by low-order drift.
- Parsed 15 side-information fields for each of four MPEG-1 granule/channel slots per audio frame. Original 6,396 frames, 25,584 slots. Control: same audio decoded and re-encoded by current libmp3lame 192 kbps, 6,395 frames. Not identical to original LAME version. Six parity fields tested jointly, train first half/hold second half, seven fixed periods 3,7,13,26,29,53,88 frames. All held-out Brier gains negative; control closely similar. No predictive frame-phase parity patterns. These are header/side-information fields, NOT decoded Huffman spectral coefficients.

## Next genuinely different tests
1. Authenticate raw audio against independently acquired archived hash. Compare other contemporaneous ORIGINAL files for same coherent drifting oscillator; avoid retuned/synthetic data. 
2. Decode actual quantized Huffman spectral coefficients and scalefactors using a tested MPEG Layer III parser, verify against a reference decoder; examine coefficient parity conditioning on band, magnitude, and encoder behavior. Current work did not decode those coefficients.
3. Compare independently extracted numerical audio features with manuscript patterns using a predeclared mapping and held-out sections; avoid arbitrary frequency-to-number rounding. No new plaintext.

## Reproduce
Requires Python numpy/scipy/matplotlib, ffmpeg with libmp3lame; original 761.MP3 next to scripts; audit_761/carrier_complex_100hz.csv from prior audit next to outputs. Run phase_frontier and codec_frontier scripts. This addendum omits the original audio. Previous archive has base inputs for phase work.
