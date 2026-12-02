# Step 5: worlds grown by other rewrite rules (R ≤ 7)

**Question.** Up to R = 7 the grown world's θ is what a lattice of its effective dimension
gives. Is that special to its rewrite rule, or does it hold for worlds grown by other rules?

The prediction, with one primary test per rule, was committed before any fitting:
`predictions/step5_rules.md` (commit 65b1801).

**Short answer: two of three rules pass, and one fails.**
- `chain` and `fork` sit on the lattice line.
- `fork2` is 2.8 errors below the line at R 2–4, its primary window. That is unlikely to be
  chance (about 1.5% for any of three tests).
- At the same radii and the same effective dimension (2.92), `fork2` also differs from
  `fork` by 3.6 errors.
- At larger radii `fork2` is within about 1σ of the line, but those comparisons are
  extrapolated and loose.

So at the smallest radii, effective dimension alone does not set the method's θ.

## What was run

The three rules, on the same substrate as the grown world (`worlds.RULES`):

| Rule | Rewrite | Generations | Nodes (seed 0) |
|---|---|---|---|
| `chain` | {{x,y},{y,z}} → {{w,y},{y,z},{z,w},{x,w}} | 17 | 28,156 |
| `fork` | {{x,y},{x,z}} → {{y,z},{y,w},{z,w},{x,w}} | 17 | 41,419 |
| `fork2` | {{x,y},{x,z}} → {{x,z},{x,w},{y,w},{z,w},{w,v},{y,v}} | 12 | 61,049 |

- All three have mean degree 4, like the grown world, and 0.5–0.7 triangles per node.
- Four worlds per rule, R = 2–7, with 300/300/300/300/250/200 samples per radius.
- 4,950 exact solves (proven optimal), **no timeouts**, 62 min on 12 threads
  (`plans/step5_rules.json`).
- No world differs detectably from the others of its rule at any radius (Kruskal–Wallis
  p ≥ 0.23).

`python calibrate.py` reproduces every number here. Its report now ends with the
lattice-line table below, which also reproduces the Step 2 and Step 4 comparisons.

## Result: the committed tests

![θ against effective dimension](../results/calibration/theta_vs_d.png)

| Rule | primary window | d_S | lattice line | measured θ | difference | verdict |
|---|---|---|---|---|---|---|
| `chain` | R 3–6 (2D–3D) | 2.48 | +0.15 ± 0.07 | +0.09 ± 0.11 | −0.06 ± 0.13 (0.5σ) | passes |
| `fork` | R 2–4 (3D–4D) | 2.92 | +0.65 ± 0.14 | +0.71 ± 0.11 | +0.07 ± 0.17 (0.4σ) | passes |
| `fork2` | R 2–4 (3D–4D) | 2.92 | +0.64 ± 0.14 | +0.15 ± 0.11 | −0.49 ± 0.17 (2.8σ) | **fails** |

- **With the larger error.** If the bootstrap also resamples worlds, `fork2` is still
  2.4σ off.
- **Secondary test (order at R 3–6).**
  - `chain` (+0.09) < grown (+0.31) < `fork` (+0.68), as their dimensions predict.
  - `fork2` (+0.29) is not above the grown world, as its dimension would predict. It is
    equal to it within errors.

Every other comparison is within 1.4σ of the line (`report.txt`):

| Rule | R 2–4 | R 3–6 | R 4–7 |
|---|---|---|---|
| `chain` | −1.4σ (extrapolated below 3D) | primary | −0.5σ |
| `fork` | primary | +0.7σ (extrapolated) | +0.1σ (extrapolated) |
| `fork2` | primary | −1.1σ (extrapolated) | +1.0σ (extrapolated) |

## Looking at `fork2` (after the fact, not a committed test)

- **The departure is not an artefact of one point.**
  - At R 2–4, `fork` and `fork2` have the same effective dimension (2.92). Their θ
    differs by 0.56 ± 0.15 (3.6σ; 2.5σ with the larger error). That comparison does not
    use the lattice line at all.
  - Leaving out R = 2, the R 3–4 window gives −0.17 ± 0.26 for `fork2` against
    +1.02 ± 0.28 for `fork`.
  - `fork2`'s |ΔE| barely grows from R = 2 to 4 (1.11 → 1.21); `fork`'s grows from 0.80
    to 1.32.
- **It fades with R, though the errors grow too.** Measured against the line, `fork2`
  moves from −2.8σ (R 2–4) to −1.1σ (R 3–6) to +1.0σ (R 4–7). Its θ rises from +0.15 to
  +0.69 while its dimension only goes from 2.92 to 3.30.
- **What is different about `fork2`.** 31% of its nodes have degree 2. The grown world
  and `chain` have none, and `fork` has 3%. *Correction (2026-12-01):* this report first
  said these nodes join two bonds in series. They do not. 98.6% of them are "ears": each
  is joined to both ends of an existing bond, making a triangle hanging on that bond.
- **The ears do not explain it** (control below, prediction committed first).
- **The dimension itself is least reliable at r ≤ 4** (Step 1), so part of the mismatch
  could be in d_S rather than in θ.

## Control: a 3D lattice with the same ears

*Question it answers: is `fork2`'s low θ at R 2–4 caused by its ears?* A 3D lattice
(L = 24) where each bond gets an ear with probability 0.15 (`worlds.eared_3d`), giving 31%
ear nodes like `fork2`. Its large-scale physics is 3D. Two worlds, R = 2–6 (300, 300, 300,
200, 120 samples), 1,220 exact solves, **no timeouts**, 70 min on 12 threads
(`plans/step5_ears.json`). The test was committed before the run (addendum in
`predictions/step5_rules.md`, commit 7b6efe5).

| Window | d_S | lattice line | eared lattice θ | difference | `fork2` difference |
|---|---|---|---|---|---|
| **R 2–4 (the test)** | 3.04 | +0.72 ± 0.11 | +0.66 ± 0.09 | −0.06 ± 0.14 (0.4σ) | −0.49 ± 0.17 (2.8σ) |
| R 3–6 | 3.09 | +0.42 ± 0.12 (extrap.) | +0.25 ± 0.11 | −0.17 ± 0.16 (1.1σ) | −0.18 ± 0.17 (1.1σ) |
| R 4–6 (no R = 7) | 3.09 | +0.35 ± 0.20 (extrap.) | +0.10 ± 0.21 | −0.25 ± 0.29 (0.9σ) | +0.29 ± 0.28 (1.0σ) |

- **Verdict by the committed rule: the ears do not explain `fork2`.** The eared lattice is
  0.4 errors from the line at R 2–4, inside the "within 1 error" band. It also agrees
  with the plain 3D lattice there (+0.59 ± 0.15).
- I had put 55% on the ears explaining it; they don't. So `fork2`'s low reading at R 2–4
  is still unexplained. What remains different about `fork2` is how its ball grows and
  how its ears are arranged, not their number. (In `fork2` each rewrite hangs its ear v on the new
  bond y–w it has just made, so its ears follow the growth history rather than sitting at
  random.)
- One radius (R = 4) shows a world-to-world difference in the eared lattice (Kruskal–
  Wallis p = 0.01; other radii p ≥ 0.21). With five radii tested this is not
  surprising; the bootstrap that also resamples worlds gives ±0.11 at R 2–4 instead of
  ±0.09, and the verdict is the same.

## What it changes

- **"θ follows effective dimension" needs a qualifier.**
  - Of the six loopy non-lattice worlds tested, five match the lattice line in every
    window within about 1.4σ: grown, diluted 3D, 2%-swapped, `chain` and `fork`.
  - One (`fork2`) departs clearly at R 2–4 and is consistent with the line from R 3–6 on,
    within large errors.
  - The fair statement is: at R ≥ 3–4, every loopy world tested is consistent with the
    lattice line. At R 2–4, local structure can move θ by about 0.5 at fixed dimension.
- **The R 2–4 window is a weaker calibration than assumed.**
  - Its bias depends on more than dimension.
  - Conclusions resting on it should be read with that in mind. This includes the
    `fork` pass, and the 2%-swapped world's position relative to 4D.
- **My prediction underrated this.** I wrote that one rule off by 2–3 errors "would not be
  evidence of anything", because a 2σ excursion in one of three tests happens about 13%
  of the time by chance. A 2.8σ excursion happens about 1.5% of the time, and the 3.6σ
  same-dimension comparison makes chance less likely still. The outcome falls in the
  committed "one rule off by 2–3 errors" category (20%). It is more informative than I
  expected.
- **The grown world's own result is unchanged.** It never relied on R 2–4. It was tested
  at R 3–6 and 4–7, and has no degree-2 nodes.

## Caveats

- **Few rules, chosen for convenience.** Three rules, picked from ten by geometry (finite
  dimension, solvable balls), not at random. A wider family of rules could find more
  departures.
- **The lattice line above d = 3 rests on one 4D window (R 2–4)**, the window now shown to
  depend on local structure.
- **`fork` and `fork2` beyond R 2–4 are compared with an extrapolated line.**
- **The ears were the one explanation tested, and it failed.** `fork2`'s departure at
  R 2–4 is unexplained. It could also be a 1-in-70 chance excursion, though the 3.6σ
  difference from `fork` at the same dimension makes that less likely.
