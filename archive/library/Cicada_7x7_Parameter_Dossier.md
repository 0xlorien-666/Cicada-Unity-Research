# Cicada 3301 — three-parameter reconstruction audit

**13 December 2026 | Exploratory mathematics, not a decipherment**

## Inputs and scope
The three numerical matrices are transcribed from the publicly archived 2014 square data: https://github.com/scream314/cicada3301/blob/master/assets/2014/stage07/magicsquares.txt . The historical portrait edge transcription is in https://github.com/scream314/cicada3301/blob/master/2014.md (January 31 portrait entry). The page-15 grid and spiral interpretation are documented at https://cicadanotebook.com/sessions/3.html and https://github.com/certified-retart/Cicada3301-Liber_Primus/blob/main/reference/findings/lp2_logic_findings_2026-09-29.md . The December 12 machine handoff supplies project context. No original audio extraction, historical service interaction, or new rune decipherment was performed.

## Reconstruction
Retain the upper-left 4×4 quadrant of the 7×7. Half-turn symmetry fixes its opposite quadrant and the central cross. The missing upper-right 3×3 block X has exactly three free variables (a,b,c), given the line constant 1033:

```
2a+2b+3c-78   100-a-2b-2c  203-a-c
360-2a-b-2c   38+a+b+2c    a
110-b-c       b            c
```

The lower-left block is its 180-degree rotation. The archived solution is (7,23,15). The choice of free coordinates is not unique. Positive integer entries and the magic constraints allow 32,174 completions, independently counted by two enumeration methods. If the exact inventory of the nine missing entries is supplied, 216 of 9! permutations pass row totals, one passes columns, and that one passes the remaining diagonal. That inventory comes from the known solution, not a recovered LP2 instruction.

## Historical edge clue
The portrait transcription records the sequence 181,7,15,16,456,351,7. It equals the 7×7 rightmost column and the reversed leftmost column. The other portrait sequence is the analogous edge of the 3301 square. Given the retained seed and orientation, the edge clue sets a=7 and c=15, leaving exactly 22 positive possibilities for b (10 through 31). This is an independently recorded source of partial information, not a newly decoded clue; original image pixels were not reauthenticated in this pass.

The earlier LP1 fold-boundary value 226 has residue 23 modulo 29. This produces the correct b, but selecting that entry after seeing the answer is not independent evidence. The ten boundary values across both 5×5 seeds yield seven distinct viable b values (11,13,14,17,22,23,26). The rule has no verified selector.

## Transfer audit
Four distinct dihedral arrangements per original 5×5 give four retained seeds apiece. For each single seed and each pair of seeds, evaluate direct values, residue mod 29, totient mod 29, and prime count mod 29; for pairs apply sum, both directed differences, or XOR first. Extract the same three coordinate positions as a,b,c from each 3×3 result. 288 evaluations, 70 distinct triples: 262 have no coordinate matches, 26 have one, zero have two or three. This is a limited retrospective test, not exhaustive cryptanalysis.

## LP2 and expansion
The 4×4 page-15 grid is exactly reproduced by a centre-out spiral of |3301 - p(F+1)|, with distinct Fibonacci numbers F=0,1,2,3,...,987. The final two primes exceed 3301, so their signs must be restored from the sequence, not assumed. This is a known generating rule, independently reproduced, not a new solution.

A 5×5 retained quadrant expanded to 9×9 has missing 4×4 interior with eight free parameters. The missing row contribution depends on the selected corner: 761 or 882 for the 1033 square, 2867 or 2335 for the 3301 square. The 761 audio-name link is orientation-dependent. Raw page-15 grid, recovered prime grid, prime-index grid, totients, and the folded 7×7 seed all fail the equal-row/equal-column sum requirements, even modulo 29. Their dimensions match; their direct tile content does not.

## Interpretation
There is a concrete precedent for partial square information appearing separately in the puzzle. This supports testing whether artwork or companion structures specify boundaries, positions or constraints, rather than assuming a repeating key. It does not demonstrate an LP2 folding cipher. The next test should identify an independent selector for b and validate it against a separate structure before fitting unknown text.

## Reproduction
Run `python cicada_parameter_audit.py` (NumPy, SymPy). The accompanying results file records the full tested counts and corrected prime-grid sums. The fixed extracted positions are (1,2), (2,1), (2,2), zero-based inside the missing block. All experiments are offline and use public numeric puzzle data.
