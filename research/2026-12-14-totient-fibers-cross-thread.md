# R24 — totient lookup fibers and cross-thread checksum constraints
2026-12-14 UTC. No new verified plaintext. Source: https://github.com/krisyotam/cicada3301/blob/ccb069b25cce2cf1aa590ce9bdc88a51715c6a0d/liber-primus/runes-text.txt, blob 43bfeb6bf8dabaf25b0446cc519f8d91d205d8a7. Physical LP2 pages 16,22; 1-based rune addresses, 0-based rune indices.
## Fixed operations
For each rune index i with GP prime p_i define A_j(i) = rune at 1-based address p_i−1 on physical page j. The post's p22→p16→p22 map is C=A_22∘A_16. Enumerate the complete 29-symbol input alphabet, not only the successful selected sequence.
A_16 produces 22 distinct outputs; A_22 produces 17; C produces 15. Fibers of C: E={F,A}; N={U,H,M,OE}; OE={TH}; G={O,C,B,EA}; W={R}; J={G,E,D,IA}; A={W}; C={N,AE}; TH={I,EO}; EA={J}; IA={P}; M={X,T}; Y={S,NG}; B={L}; NG={Y}. Three fibers of size4, five size2, seven size1. For uniform input H(input|output)=34/29 bits; maximum two binary bits needed to label a fiber. This is a property of this particular deterministic map, not evidence of designed encryption or side-channel encoding. Repeated C has two cycles G→J→EA→G and NG→Y→NG.
Starting selected seven runes from p22, consecutive alternate lookup outputs:
0 N W U TH G EO A
1 A N D AE C B R
2 C A N OE J TH E
3 EA R A OE Y AE H
4 G E C N EA OE J
5 C H EA A EA OE Y
6 J J G C G N EA
7 Y Y C EA C A EA
Beyond steps 1/2 no compelling plaintext. Do not select isolated words retrospectively.
## Opening target
Across the concatenated physical p0–2 (729 runes), positions 377–383 are indices [13,24,22,2,4,21,25], rune transliterations P A OE TH R NG AE, GP values [43,97,83,5,11,79,101]. Sum indices111; sum GP419 (81st prime); difference308, also Hollow length. Exactly one of the 723 overlapping length7 windows has both specified sums. This is a retrospective identification, not an independent probability test. The reported 131040→1 derivation has not been recovered. Neither the actual runes nor the two totals alone establish plaintext.
## Proposed next test
Compare three roles: geometry chooses address; fixed lookup produces ambiguous output; an independently sourced checksum/selector constrains input fiber. On authenticated LP1/p56/p57 known pairs calibrate whether an independent constraint recovers original symbols with no target leakage. Freeze a parity-aware control and source-specified page/window schedule; test a separate target only after calibration. This model is inspired by the observed lookup degeneracy but not derived as Cicada's mechanism.
## Previous relevant negative work now archived
fibonacci_grid_transfer_results.txt: two 256-configuration families, totient heldout p=.33666, index heldout p=.94505, p56 exact fixed predictions 7/85 and 2/85 respectively. totient_address_followup_results.txt: cross-map family p=.37658; heldout p=.93455. No retuning on these same targets. R02/R03/R09/R17/R18/R23 apply.
