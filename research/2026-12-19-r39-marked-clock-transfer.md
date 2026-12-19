# R39 — source-state transitions and marked-clock calibration
2026-12-19. Follow R38; no new verified LP2 plaintext. Use R01 established repeat avoidance, R17/R18 source-defined operations and R29 known p56 control. Preserve R03 missing original ordered constraints. 
## Refresh and scope
Read START_HERE, AGENTS, ledger, master handoff, external crosswalk, archive index and recovery, R38 results, archive doublet_clock, doublet_deep_followup, doublet_exception, red_stream_clock, prime_offset_test, and R29 calibration/transfer. Checked live Dukotah pickup blob df1667b7d0b2ccc0c2ca3f282115e1f4f191c236: Round44 B3/T7 nonstationarity already reported; current anti-repeat mechanism not identified. Prior archive already counted punctuation, F proximity, symbol dependence and page-conditioned phase/gap tests. R39 asks a different question: state-conditioned nonzero differences learned in held-out sections. 
Advance specifications [conditional study](2026-12-19-r39-plan.md) and [clock calibration](2026-12-19-r39-clock-plan.md). 
## Source and reproduction
Pinned yo-yo-yo-jbo/cicada_tools commit 717625c5c742a706149a4aedd4e5e7d4d92fdd71, paths liber_primus/<directory>/section.json. GitHub-returned blob IDs:
| directory | blob |
|---|---|
| 000_a_warning | 56dd239e9b97477d662a29098f0c3d751ac637b4 |
| 001_welcome | 51c53bdd4370ac769c8861321fa613d19e475028 |
| 002_some_wisdom | c895e63c9ada3fac2929e328b7917538f3e6bc08 |
| 003_a_koan | 51734b79fd793318ee94a9102d912c77adaa9edc |
| 004_the_loss_of_divinity | dae2011219c76023326c62e8404ebcb89e618d2e |
| 005_a_koan | 20b0c1086adbe5758af1dc7b8af04b0b410fc7f0 |
| 006_an_instruction | a503d60ebf39540d09bda439cfead92b5ed45e35 |
| 007_sign_post_cross | 4f4df09248f83d14687da828e802b5767146ac97 |
| 008_spirals | 01741407ad8999c80798a3bf245d817d7e9617c5 |
| 009_branches | cbdf9c111c9c2ddeee536f34f9fd679607eaab8d |
| 010_mobius | 7f1c54d7b55f7f7043a250f86f3225d7cf571b1a |
| 011_mayfly | fd6f4cdbe53ac01640a0a170e4290eabe4ce2d27 |
| 012_wing_tree | fb1cf7bcb309bc6dcb951869be68560f7262f173 |
| 013_cuneiform | 4577ffffa5783bd3671b15237afc0e7efa2e71c3 |
| 015_hollow | a2faf7d73ba36d1269e164ccd9e762df156ad4a5 |
| 016_an_end | 0a4ce6b2688360ca6b6a58a47488edf13987963f |
| 017_parable | 8d198f9407c29647ea9a789850c910037377a82c |
Section 014 pages 40–53 unavailable by known path this pass; eight unsolved sections available, 42 pages (0–39 and 54–55), 9,948 runes. Do not extrapolate to omitted section. No source artifact duplicated in this branch. Reproduce by building JSON object keyed by directory name, each value { "blob": "source blob", "data": parsed section.json }. Both scripts verify full canonical JSON SHA-256 for each section. Run Python with NumPy:
- [conditional test](r39_conditional.py) and [results](r39_conditional_results.txt): python r39_conditional.py INPUT_BUNDLE.json
- [clock test](r39_clock.py) and [results](r39_clock_results.txt): python r39_clock.py INPUT_BUNDLE.json
Use zero-based rune indices, F=0, alphabet order explicit in scripts. Angle markup is a transcription proxy, not independently authenticated large-red glyph size/color. Parser ignores non-rune digits while retaining relevant punctuation/newline flags; pairs never cross pages, F parity and elapsed state continue within each section.
## 1. Conditional nonrepeat state transfer
9,183 adjacent pairs after excluding equal pairs and F endpoints; 68 repeat pairs already known among available sections, not new discovery. Train on seven sections, evaluate eighth, rotate through eight. Dirichlet-style 112 baseline pseudo-counts for each state, Jeffreys .5 per base bin. All six models have negative gain vs pooled nonzero-difference distribution. 500 within-page permutations of joint state vectors, exact page-local category marginals retained.
| state | eligible category counts | log gain/pair | section wins | max-null >= observed / 500 |
|---|---|---:|---:|---:|
| F parity | 4446,4737 | -0.0021064 | 1/8 | 500 |
| F elapsed (1–7,8–28,29+/none) | 1961,3712,3510 | -0.0028542 | 2/8 | 500 |
| markup membership | 9035,148 | -0.0005675 | 2/8 | 309 |
| punctuation | 7142,2041 | -0.0017234 | 2/8 | 500 |
| line | 8798,385 | -0.0008367 | 1/8 | 449 |
| last closing markup (0–7,8–28,29+/none) | 159,362,8662 | -0.0010284 | 1/8 | 482 |
Maximum null 95th percentile +.0001726, actual best -.0005675. Planted pair-table parity mixture (25% observations reassigned to one of two difference bins) gain +.115044, wins 8/8, 0/500 max-null exceed. Plant is not a valid contiguous ciphertext and is a strong effect, so does not establish power for arbitrary tiny effects or sparse large rune marks. Reject predictive portability of these six **static marginal difference models**, not Feoh or red markers as operations. 
Known-solved descriptive controls recorded separately; original first run's final descriptive stage stopped because LP1 pages lack 'number'; fixed fallback to filename and reran without changing unsolved outcomes. 
## 2. Known clock treatment of marked runes
Reference derived from pinned known solution transforms, not independently fetched solved text in this pass; p56 mechanism independently calibrated in R29. Keep known interruption lists fixed. Compare skip/hold/reset policies against reference. Counts exact rune agreement, not semantic or independent evidence of a new decode.
| policy | Welcome (515) | second Koan (319) | p56 (85) |
|---|---:|---:|---:|
| known continuous | 515 | 319 | 85 |
| first marked rune does not advance | 34 | 3 | 2 |
| all marked runes do not advance | 17 | 76 | 2 |
| first marked rune omitted | 32 | 3 | 1 |
| all marked runes omitted | 11 | 76 | 1 |
| reset after rune-bearing marked group | 18 | 79 | 6 |
| reset after any closing markup | 18 | 79 | 8 |
| reset at every page start | 320 | 248 | 85 |
| reset at every line start | 158 | 67 | 23 |
The reset after any angle closure was the initially implemented reset, including punctuation-only marked groups; after inspection added literal originally planned rune-bearing-reset variant and retained both. Page reset tie p56 is trivial single-page case. Marked runes consume scheduled positions in all three known examples, except explicitly supplied F skips, and even non-marked body agreement collapses under the alternatives. This bears on R18: visual role may coexist with ordinary ciphertext/clock participation. Does not show all large red runes are data-only, nor prove red semantics. 
## 3. Hollow continuation clock
Prior prime_offset_test sweeps several starts, all F masks, signs, page resets; this frozen test targets specific p56 consumption 85−1=84 and reverse whole-stream order. Fit LP1-only trigram with 8-count backoff and 1-count unigram smoothing, count across pages within section but not across sections. 4 families (start zero or 84, forward or backward), six F ->64 masks/family =256. 307 nonzero cyclic rotations, re-optimize all 256 each; preserves cyclic adjacency/repeats, not page positions. 
| first prime index (0-based) | direction | best score | per-family rotations >= real |
|---:|---|---:|---:|
| 0 | forward | -4.966442 | 132 |
| 84 | forward | -4.912811 | 86 |
| 0 | reverse | -4.884202 | 53 |
| 84 | reverse | -4.894356 | 61 |
Raw score -5.077920. All-family rotation max median -4.879034; 164/307 >= actual best. No evidence of continued clock. 
Important calibration limitation: p56 known mask8 is included exactly 85/85, score -2.486444; current pinned LP1 trainer instead ranks mask4 first (-2.481447, 79/85). Earlier R29 trainer used a different reference corpus and ranked correct mask8 first. Do not suppress this failure or retune against p56. Initial assertion expecting best mask8 stopped run; retained scoring unchanged, reported exact ranking/known candidate and reran diagnostic target test. No fresh independent solved-reference file was retrieved. Synthetic encryption of 308 known LP1 runes at index84 with two actual F interruptions, eight F in ciphertext, exact 308/308 retrieved as top under 4×256 candidates, score -1.654115. Plant is from training corpus, so independent out-of-sample power not established. p56 real ranking uncertainty is consequential. Hollow remains a negative narrow diagnostic, not exclusion of broader clock family.
## Priority
R39 supports treating red artwork as a parallel instruction channel rather than simply deleting its rune stream or resetting the clock at each markup. R01 repeat suppression remains primary statistical control; conditional first-order models did not yield new transferable constraint. Next R17 should authenticate oversized rune distinction and physical glyph coordinates separately from markup, then freeze an operator/address prediction with independent known-solution controls and one untouched target. Recover section014 path and original R03 ledger if possible. No new plaintext.
