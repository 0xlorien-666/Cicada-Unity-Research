# R36 · Red numerals and single-dot line breaks · 2026-12-19

**Exploratory layout match and negative transfer.** Follow-up to [R35](2026-12-19-taylor-91.md), R17, R18 and R21. No plaintext. R35's two coefficient matches were known before the layout rule was chosen.

## Image and transcription check

Reviewed [images 33–39 and section.json](https://github.com/yo-yo-yo-jbo/cicada_tools/tree/717625c5c742a706149a4aedd4e5e7d4d92fdd71/liber_primus/013_cuneiform). Images establish visible markers. Counts come from the transcription. Page numbers are LP2 filenames. Count runes only, including oversized red runes once, F as an ordinary rune of index zero. No interruptions. Start positions are one-based, local to each page. The red Arabic digits have no rune weight.

| Red digit | Page | Runes before it |
|---|---:|---:|
|1|36|99|
|2|37|0|
|3|37|91|
|4|37|189|
|5|38|57|

Page 33 has 91 runes before the three large dots and 123 after. Page 39 has 119 before and 121 after. These are distinct from small single-dot word separators.

Within each page 33–39 exactly one single-dot word separator immediately adjoins a printed newline. The line ends after rune 75, 22, 132, 191, 67, 101 and 156 respectively. On 34 and 37 the dot starts the following line. Page 32 also has one such join. The run of pages 32–39 is the longest in the transcription.

## Arithmetic and layout

Treat a start as eligible when its seven runes cross such a join (six starts per join, 42 total). Try every ordered pair of distinct red-digit offsets as first address and positive-direction increment, including zero. Require both starts eligible on consecutive pages inside 33–39. Only offsets 99 and 57 work, on pages 38 and 39. Using the remaining odd digit's offset 91 as divisor reproduces both R35 hits. Of the other nonzero offsets 99, 189 and 57 none divides both coefficients at any of the 42 starts. The role assignment was retrospective.

| Page | Runes split at printed break | Local range | T2 | T3 |
|---|---|---|---:|---:|
|38|P EA M / C EA E B|99–105|637|637|
|39|H / D NG O U S A|156–162|546|637|

T_k is the sum of binomial(i,k) times the rune index at zero-based position i in the window. T2 and T3 both ignore the first two runes. The page 39 value therefore depends entirely on the second line. Crossing the break cannot itself be inferred from these coefficients. The other page-local hit, page 1 at 115, does not cross such a break. There are 12,794 within-page windows. R35 allowed page crossings inside sections.

## Limits and controls

- Adjacent extrapolations at page 37 position 42 and page 40 position 213 both fail. They are not eligible and have coefficient pairs (710,684) and (438,466).
- Moving both starts one earlier still crosses both joins but gives (665,679) and (339,343). Moving one later fails the join test. The use of counts as one-based addresses matters.
- Exact sensitivity control: independently assign one single-dot join to any existing internal rune-line boundary per page 33–39. Keep rune counts and numeral offsets fixed. Dynamic programming counts assignments admitting any consecutive match. Out of 13,310,000 assignments, 252,890 admit fixed 99 and +57. Allowing all 20 ordered choices admits 634,040. Including both signs and shared start offsets −1, 0, +1 admits 1,863,512. The control ignores real word wrapping. It evaluates layout only and does not correct for prior selection.
- The seven-page match is a coordinate observation. No operation or key was verified. For R17/R18 require a separately specified rule before testing more sections. Do not infer +57 continues across the book.

Run [r36_line_joins.py](r36_line_joins.py) with Python 3.10+ and NumPy, supplying the pinned repository's liber_primus directory. The script checks the same canonical JSON digest as R32. No image processing is needed to replicate the arithmetic. The two known R35 addresses are positive controls only.
