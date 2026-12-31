# Geometry and source corrections • 2026-12-31

**GEO-01 · Established mathematics.** The clock analogy works for directions. Its limits become clear if we rotate the figure by one hour.

## Twelve directions, sixfold symmetry

In an orthographic view along a body diagonal of a 3 × 3 × 3 unit lattice, the projected sites fall into these groups. Radii use the nearest noncentral site as one unit. Choose any inner site as zero degrees.

| Radius | Directions | Distinct sites | Points per site |
|---|---|---:|---:|
| 0 | Centre | 1 | 3 |
| 1 | 0° + multiples of 60° | 6 | 2 |
| √3 | 30° + multiples of 60° | 6 | 1 |
| 2 | 0° + multiples of 60° | 6 | 1 |

A 30° rotation moves an inner site to a vacant position at radius 1. A 60° rotation restores all positions and multiplicities. This distinguishes twelve occupied directions from twelvefold symmetry. The 19 sites represent 27 points.

**Why the ratio recurs.** In a regular hexagon of side 1, a chord spanning one, two or three edges has length 2 sin(kπ/6) for k = 1, 2, 3. That gives 1, √3, 2. The same lengths form a right triangle in the third step of the Theodorus spiral. A single shared triangle cannot identify which construction produced a drawing. The spiral's next turn is arctan(1/2), about 26.565°, so the 30° step does not repeat.

**Fold correction.** The first two spiral triangles can share a unit cube's face diagonal as a hinge. The third reaches distance 2, beyond the cube's diameter √3. It still fits in ordinary unbounded space, even flat on paper. Four dimensions enter only if each new unit edge must be perpendicular to *all* preceding edge directions.

## Counting proof and check

For n points per edge, each line of coincident points has a unique first lattice point in the positive diagonal direction. At least one coordinate of that first point is zero. Therefore n³ − (n−1)³ distinct sites remain. A face-on view gives n² sites instead. With a generic viewing direction no two sites coincide.

Checked by exact enumeration for n = 1 through 9. The 3 × 3 × 3 case also gave the four rows above. Subtracting z from x and y labels each diagonal line uniquely. The squared perpendicular distance is 2/3 times (a² − ab + b²), by subtracting the component parallel to (1,1,1). The factor cancels when normalizing.

~~~python
from collections import Counter
from itertools import product

for n in range(1, 10):
    sites = Counter((x-z, y-z) for x, y, z in product(range(n), repeat=3))
    assert len(sites) == n**3 - (n-1)**3
    if n == 3:
        groups = Counter((a*a-a*b+b*b, m) for (a,b), m in sites.items())
        assert groups == {(0,3):1, (1,2):6, (3,1):6, (4,1):6}
~~~

This is a synthetic geometry check. No manuscript measurements or claims of intentional design enter the proof.

## TXT-01 · Parable source check

The inspected copy of 761.MP3 (SHA-256 83008217439110c3b824898af73b99cb2cf0657dda88cb363c3aa34a4ec0a460) has an ID3v2.3 TXXX frame ending in “emerge.” Its two apparent line breaks are literal backslash + n pairs (hex 5C 6E), with no LF bytes in that frame. A display may render them as line breaks. This describes the saved copy only.

The [page 57 facsimile](https://www.cicadasolvers.com/wp-content/uploads/2025/04/57-683x1024.jpeg) and [published transcription](https://www.cicadasolvers.com/wiki/liber-primus/lp2/57-jpg/) agree on EMERGE. The extra D in a [community quotation](https://www.reddit.com/r/cicada/comments/1m9lm2a/) is unsupported by both sources. Editorial punctuation in a transcription should be distinguished from the marks in the image.
