# R41 — restored Spiral Branches, full section transfer and 158 correspondence
2026-12-19. R01/R03/R17/R18/R21/R38–R40. No new verified plaintext.
## Continuity and source recovery
Reviewed checkpoint, AGENTS, master handoff, ledger, crosswalk, archive index/recovery, earlier red stream and clock tests, word-boundary reconstruction, R21 tag alignment, R32 line group counts, R38–40 tests. The public GitHub [directory listing](https://github.com/yo-yo-yo-jbo/cicada_tools/tree/main/liber_primus) exposes the missing path 014_spiral_branches. Retrieved pinned source version, not latest unverified transcription. All 18 sections present; 58 physical LP2 pages from 007–017 have exact canonical JSON SHA256 afe8aa27c5fcd366a90ea0fd437828624d6dc8459887f241aa706a4d2ebc3b1d, matching R37. Section014 alone hash fcf622f82d7a8bf3f8732349c465b03e87e2ec31d9edd06c19332f3f56c32a34. This restores a pass-local missing dependency, not a new discovery of that section.
Pinned repo yo-yo-yo-jbo/cicada_tools commit 717625c5c742a706149a4aedd4e5e7d4d92fdd71; path liber_primus/<dir>/section.json. All Git blob IDs:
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
| 014_spiral_branches | 53dd43f27ca66bf859928b48b3166dd06e4aeeda |
| 015_hollow | a2faf7d73ba36d1269e164ccd9e762df156ad4a5 |
| 016_an_end | 0a4ce6b2688360ca6b6a58a47488edf13987963f |
| 017_parable | 8d198f9407c29647ea9a789850c910037377a82c |
Reproduction: construct JSON object keyed by section dirs, each value {"sha":blob,"data":parsed section.json}. All scripts check canonical hashes; run Python/NumPy with bundle file as sole argument. No raw source corpus committed.
Advance plans [restoration and transfer](2026-12-19-r41-plan.md), [small-heading exact controls](2026-12-19-r41-small-heading-control-plan.md), [158 alignment](2026-12-19-r41-tag-158-plan.md). Third hypothesis is retrospective count observation followed by frozen test; not an independent discovery of number significance.
## A. Held-out recovered section and all-nine transfer
Source014 p40..53 counts [231,273,272,274,273,270,270,274,271,66,0,92,263,179]=3008. P50 is numeric-only. R39 script changed only EXPECTED to add recovered hash; same feature categories, smoothing, 500 within-page joint feature permutations and planted effect. [Script](r41_conditional.py), [results](r41_conditional_results.txt). R39 9,183 eligible transitions + 2,730 new to this pass =11,913. Full nine-section cross-validation; 014 is actual holdout relative to R39 (though historical broader research has used it).
| R39 state model | 014 gain / pair | pooled all-nine gain | section wins |
|---|---:|---:|---:|
| F parity | -.001046 | -.0015336 |0/9|
| F elapsed | -.004207 | -.0025363 |2/9|
| markup member | -.000363 | -.0004403 |1/9|
| separator | -.000599 | -.0011523 |1/9|
| line | -.001225 | -.0008497 |1/9|
| markup close elapsed | -.000674 | -.0008738 |1/9|
Actual best -0.00044034; max-null95 +0.00000920. Planted pair-table mixture gain .1223344, 9/9 wins, 0/500 max-null exceed. No portability of these static conditional marginal models. 
R38 exact models, pooled training other eight for each held-out section [script](r41_transfer.py), [results](r41_transfer_results.txt). Within-page full corpus 12,901 adjacent pairs,86 repeat (R01 count previously known). For 014: train 9,906, test 2,995 pairs (18 repeats), diagonal downweight .194418, log gain D-M+.0183294; within word +.0183001 (14/2328 repeats), across+.0184315 (4/667). Full row and shrunk row relative D -.0343408 and -.0352651, only1/13 nonempty pages improved by shrunk row. Signed difference, sum, both gains -.0006825,-.0024361,-.0031166. All nine holdout sections benefit from diagonal-only vs marginal; full models lose all nine section aggregates. Most simple modular models fail, some local gains (Hollow etc) not global predictive evidence. This reinforces R01 as a transferable control, not a mechanism identification. 
## B. Cap operand and smaller red rune operation sequence
[Heading script](r41_heading.py), [results](r41_heading_results.txt). Four known clock-bearing controls: Welcome two cap headings, second Koan first, p56 first. Marked lengths 7,6,5,5; each next29 body runes, one interrupted in Welcome second sample. Reference pinned known schedule, no new independent plaintext. Freeze index/GP cap seed, smaller index/GP steps, direct cyclic offsets or cumulative add/subtract/multiply with zero/index/GP seed; 20 model labels, 19 distinct pooled vectors. Noninterrupt targets total115. No exact sample vector; maximum10/115 from degenerate zero-seeded multiplicative model (all zero). Header-order-shuffled maximum >=actual 5,000/5,000, median10, max14. Positive cumulative-add index-seeded plant exactly115/115, sole perfect model. Cannot infer cap-only or this small-rune numeric recurrence as universal clock generator. No unknown text tested under failed gate. 
## C. Exact 158 count correspondence: opening groups vs tag-side runes
[Script](r41_tag158.py), [results](r41_tag158_results.txt). Physical p49/50/51 rune counts 66/0/92 ->158. Continuously split opening p0–2 at literal hyphen/period, ignore newlines and angle markup/non-runes ->158 groups, total729. Per-page independent grouping incorrectly gives160 because of two cross-page word continuations. Groups75–82 reproduce supplied Discord example lengths [4,3,3,4,2,1,2,2]; no additional candidate plaintext from that corroboration. Section group counts [158,255,383,437,224,326,378,669,66]. Unique numeric-only/empty p50 within unsolved section with neighboring 66/92. This is a retrospective structural equality, not corrected probability or deliberate design claim. 
One-to-one tag indices forward or reversed vs fixed length, first, last, index total, GP total, last-first, weighted index total per opening group; 7*2*29=406 candidate summary/orientation/global shifts. Best length, forward, shift18,15/158, unshifted5; 34/157 nonzero cyclic tag rotations achieve >=15 (family max median13, max18). Exact checksum plant 158/158. No simple checksum mapping supported. 
Tag central 1-based79,80 indices [4,19], GP [11,71], opening groups79,80 lengths2,1; p49/p51 split after group66 corresponds 302 opening runes, does not coincide with page ends262,528,729. 
Four literal per-word Caesar key models (tag indices forward/reverse, plus/minus), LP1 trigram same pinned R39 trainer; best reverse subtraction -5.069921 vs raw -5.163596 and known controls -2.486444,-2.466393. 89/157 rotations equal or exceed best; exact synthetic 729-rune plant recovered as top in correct direction, training-corpus plant not independent heldout power. Neither score nor structural count is plaintext. Prior R39 p56 mask ranking flaw retained; cannot calibrate this score as unique decipherment. 
## Next
We now have complete reproducible source corpus again. Repeat avoidance is portable but the red/Feoh conditional transition families remain unsupported. R40 large rune family conflict plus R41 no direct cumulative smaller-rune clock recurrence: seek independently stated instruction/address or physical rule rather than fit a selected phrase. Preserve 158-element correspondence as a candidate interface, not confirmed mapping. Check original R03 exact ordered ledger remains missing. No new verified plaintext.
