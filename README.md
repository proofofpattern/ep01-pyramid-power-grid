# Test 01: Were the pyramids a global power grid?

Data and code for Proof of Pattern, Episode 1.

**Claim tested:** pyramids around the world line up on long-distance great-circle lines more often than chance, as a deliberate grid would.

**Verdict: NOISE.** Real pyramids show 51 long-distance alignments within 25 km. Random worlds built from the same sites average 80.

## What's here

| File | What it is |
| --- | --- |
| `sites.csv` | 54 pyramid and pyramid-like sites in 10 regions, latitude and longitude in decimal degrees |
| `alignment_test.py` | The test: counts alignments, builds 5,000 random worlds two ways, and checks robustness |
| `results.json` | The numbers used in the episode |

## The method

1. Every combination of three sites is checked: 24,804 triples.
2. An alignment counts when all three sites are at least 1,000 km apart and one sits within 25 km (also 50 and 100 km) of the great circle through the other two. Local layouts, like the three pyramids at Giza, are left out.
3. Random baseline A: each region's sites keep their local layout and the whole group moves to a random nearby spot (up to 15 degrees latitude, 30 degrees longitude).
4. Random baseline B: every site moves independently within 10 degrees of its real position.
5. Robustness: every real coordinate is nudged by about 3 km, 300 times, to allow for coordinate error.

## Results

| Tolerance | Real pyramids | Random A (average) | Random B (average) |
| --- | --- | --- | --- |
| 25 km | 51 | 80 | 135 |
| 50 km | 125 | 161 | 269 |
| 100 km | 249 | 323 | 539 |

Alignments within 1 km: real 5, random worlds 3 to 5 on average. With coordinates nudged by about 3 km, the real count at 25 km ranged from 42 to 66.

## Run it yourself

```
pip install numpy
python alignment_test.py
```

It reads `sites.csv` and writes `results.json`. Random draws are seeded, so you'll get the same numbers.

## Caveats

- Coordinates are approximate, to within about a kilometer for most sites; the three headline sites were checked against published coordinates.
- The site list is a selection. Adding or removing sites changes the counts somewhat; the comparison with random worlds is what matters.
- This tests straight-line alignments only. Other grid claims (distances, angles, ratios) need their own test. Send one in and we'll run it.

## License

MIT License. Copyright (c) 2026 MWK LLC. See `LICENSE`.
