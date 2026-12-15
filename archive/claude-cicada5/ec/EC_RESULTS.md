# Ellipses and elliptic curves (7 Dec 2026)

Scripts are in this folder; they reuse `../fold/dots.py` and the core library.

## New 1: the five dots lie on a level ellipse (`dot_conic.py`, `ellipse_null.py`, `page7_ellipse.png`)
Any five points fix exactly one conic: an ellipse, a parabola or a hyperbola. For the dots on page 7:
- The conic is an **ellipse**. Semi-axes are 432 × 161 px, the axis ratio is 2.69 and the eccentricity is 0.93.
- Its **major axis is horizontal to within 0.3°**, and its centre sits at 48% of the page width, under the text block.
- Pages 23 and 56 give the same ellipse, flipped, because their dots are mirror copies of page 7's.
- **Chance check:** five random dots in the same-size box give an ellipse 28% of the time, and an ellipse this level only about **1 in 258** times.
- **Plausible:** the dots were placed on a level ellipse on purpose. That links the drawings to the ellipse/elliptic theme you pointed to.
- **Not significant:** the axis ratio of 2.69 doesn't match a famous constant (φ² = 2.618, e = 2.718).
- **Novelty:** I found nothing written up on this in a quick search, but it may still be known.

## New 2: the rune alphabet has its own elliptic curves (`ec29.py`)
Over F₂₉ (arithmetic mod 29, the size of the rune alphabet) there are 812 usable curves y² = x³ + ax + b. **28 of them are "anomalous"**: they have exactly 29 points. That means each curve's point group is a copy of the 29-rune alphabet under addition, with every point a "rune".
- **Documented:** this is standard mathematics.
- **Speculative:** I haven't seen it applied to the Liber Primus before. It gives a precise way that "elliptic curves" and "29 runes" could be the same object.
- Side note: anomalous curves are the textbook *weak* curves. There is a known shortcut (Smart's attack) that breaks them easily.

## Tests (`ec_battery.py`): no decryption
| idea | size | result |
|---|---|---|
| Key = x, y, x+y or x−y of the points G, 2G, 3G, … on every curve, from every base point | 94,192 key streams × 60 text chunks × 4 modes ≈ 22.6 M decrypts | nothing; best window −6.17 (noise) |
| The anomalous-curve "EC alphabet": relabel the runes through the curve, then shift by 87 core streams | 20.1 M decrypts | nothing |

A known solve scores about −5.5 and noise about −7.3. The threshold for a hit was −6.0.

## Plain-language note
An ellipse is the squashed circle. An elliptic curve is a different shape; it got the name because it first came up when calculating the length of an ellipse's edge. In the book, the five dots give a real ellipse, and the 29-rune alphabet has 28 real elliptic curves of exactly its size. Both are genuine links. Neither has unlocked text yet.

## Next
1. Use the dot ellipse as a **template laid over the text**: scale it to the rune grid and read the runes it passes through or encloses on pages 7, 23 and 56 and their facing pages.
2. Use the anomalous curves for a **cipher that depends on its own previous output**, for example cᵢ = pᵢ + x(cᵢ₋₁·G). That kind of design could explain why doubled runes are rare.
