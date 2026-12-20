# R82 · Can the pictures tell the story on their own?

21 December 2026 · [Ledger](../RESEARCH_LEDGER.md) · LP2 filenames 0–57

**Verdict.** The pictures support a recurring visual theme. They do not uniquely specify a continuous story. The most legible change is where the insect appears in relation to the reader’s attention. The strongest counterexample to a continuous metamorphosis is page 55, where old and new imagery coexist. Intentional composition is a working assumption. The reader already knew the parable.

## Complete visual inventory

Every page inspected in order. Descriptions group adjacent pages only where the relevant artwork continues. Names such as “mayfly” describe appearance, with species uncertainty as in R75.

| Pages | Visible evidence |
|---|---|
| 0–2 | Opposed cross-like posts, one high and one low. A side-view insect appears below the writing on 2. |
| 3–7 | Paired curling lines frame the writing. A group of five dots closes 7. |
| 8–14 | A thin plant alternates sides, left on 8, 10, 12, 14 and right on 9, 11, 13. A winged insect appears below the writing on 14. |
| 15 | A number square above a loop shaped like a sideways eight. |
| 16–21 | Six consecutive pages without comparable figurative illustration. |
| 22 | A horizontal barred post above a reclining human figure. The image alone does not distinguish sleep, death or a ritual posture. |
| 23 | Five dots above the writing. |
| 24–26 | On each page two pairs of elongated insects meet tail to tail, one pair per side. |
| 27 | A single detached wing over the writing. |
| 28–31 | Four unillustrated text pages between the wing and the tree. |
| 32 | A blurred, dark tree under the writing. |
| 33–39 | A compact two-line group of wedge-like marks below 33, then above 34–39. Three dots within 33 and 39. Red list numbers appear on 36–38. |
| 40–48 | Paired rooted stems with curls, hanging flowers and dots surround the writing. |
| 49–51 | The same borders continue as the central typography switches to letters and digits on 49, fills 50 and switches back on 51. |
| 52–53 | The border continues. A spread-wing cicada appears at the foot of 53. |
| 54 | The border continues around a fresh red opening. The cicada is absent. |
| 55 | Same border, a pale outline tree in the middle and the spread-wing cicada at the foot. |
| 56 | The entire botanical frame disappears. A rectangular block of letters and digits sits between runic passages. Five dots below. |
| 57 | An isolated, stippled long-tailed insect centered below the writing. |

## Two separate returns

**The tree returns inside its frame.** R81 connects 32 and 55. R57 connects the cicadas on 53 and 55. Both earlier subjects occupy 55 together. The flowering margins are intact even around the hollow tree. If the border represents a circumference, its disappearance occurs between 55 and 56, before the final insect appears. This is a fact about the layout followed by a conditional interpretation.

**The last insect comes from farther back.** R68 had already connected 26 and 57. Checking the full run extends the observation to 24–26. Four figures per page, twelve printed appearances, one repeated arrangement. The final illustration singles out a familiar marginal figure. It is visually distinct from the spread-wing cicada just seen on 55. No intervening picture shows one species becoming the other.

**A competing reading.** A designer uses repeating margins to hold a chapter together and terminal vignettes to close it. This economical explanation also predicts the footer insects on 2, 14, 53 and 55. The loss of the late frame is real, yet 56 and 57 are far from the first unframed pages. The earlier interruptions, human figure and wedge-shaped marks prevent a confident claim that the pictures alone tell a complete life story. The parable supplies the specific philosophical idea of shedding.

## Checks beyond R57, R68–71 and R81

[Reproduction script](r82_visual.py) · [All 58 input Git blob IDs](r82_inputs.txt) · [Source archive](https://github.com/yo-yo-yo-jbo/cicada_tools/tree/717625c5c742a706149a4aedd4e5e7d4d92fdd71/liber_primus) sections 007–017. Run Python with NumPy and Pillow and pass a directory of p0.jpg through p57.jpg. No analysis of the encrypted writing.

- Compare both outer 540 px strips at full height, 3,888,000 grayscale samples per page. All 15 comparisons against p40 through p55 give zero differing samples. This extends earlier sampling. It is one template. Equality applies to the tested strips only.
- The same strips on 24 and 26 are identical. Page 25 differs at 437,306 samples. After seeing that difference, compare four 540 × 630 windows at x = 0 and 1860, y = 1150 and 1780, against p24. Search nine circular shifts of −1, 0 or +1 px on each axis per window. Moving p25 one pixel right and down wins all four, with correlations .9964, .9898, .9906 and .9989. This is consistent with small placement differences. No additional subject is evident.
- The barred post on 22 echoes 0–2, but the bar lengths differ visibly. Crop to dark bounds, resize and compare both quarter-turns of both posts on each of 0–2 with 22. Correlation spans .302–.326 across 12 comparisons. This simple test does not support an exact rotated copy. Other edits were not tested.
- Retrospective descriptive audit. The p24/26 and botanical repeats supply positive checks, the visibly different post a contrast. No unseen test pages, significance estimates or claims of initial discovery. No authorial commentary identifies the intended narrative.
