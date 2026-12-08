# A boundary-free domain-wall method for spin glasses on irregular graphs: calibration, and a test on grown worlds

## Summary

A world grown by a Wolfram-style rewrite rule has no lattice, no boundary and a dimension
that changes with scale (about 2.7 at radius 3–6, levelling off at 3.0 by radius 12–29). We
ask whether an Ising spin glass on such a world behaves like an ordinary spin glass of the
same effective dimension, or whether the way the world was grown changes the physics.

To make that comparison, we use a domain-wall method that works on any graph. We
calibrate it on 2D, 3D and 4D lattices, and apply it to the grown world and six
other irregular worlds. The method is calibrated at the radii it can reach (R ≤ 7). There:
- θ follows effective dimension within errors of about ±0.15–0.3 for five of the six
  loopy worlds;
- one world grown by a different rule departs at the smallest radii (R 2–4);
- destroying the short loops while keeping node degrees removes the spin-glass behaviour
  altogether.

At larger radii (R 9–13) the grown world's θ cannot distinguish 2D-like from 3D-like
behaviour. Every prediction was committed to the repository before the data it concerned
were analysed.

## 1. Worlds

| World | What it is | Why it is here |
|---|---|---|
| grown world | {{x,y},{x,z}} → {{x,z},{x,w},{y,w},{z,w}} from two self-loops, 16 generations (about 20,000 nodes, mean degree 4), 8 seeds | the object of study |
| 2D, 3D, 4D lattices | periodic, L = 50, 24, 10 | known dimension and published exponents |
| diluted 3D | 3D lattice, each bond kept with probability 2/3 (mean degree 4) | irregular, 3D, same mean degree |
| grown, 2% swapped | 2% of edge pairs exchanged, degrees kept | dimension pushed up (3.7–5.1) with short loops kept |
| grown, fully rewired | edges exchanged until random, degrees kept | same degrees, no short loops |
| `chain`, `fork`, `fork2` | three other rewrite rules (Step 5), mean degree 4 | is the grown world's rule special? |
| 3D with ears | 3D lattice, a node joined to both ends of 15% of bonds | does `fork2`'s local decoration change θ? |

**Effective dimension.** *Question it answers: how fast does a ball grow around a typical
point, at a given radius?* We use the shell estimator
d_S(r) = 1 + log(S(r+1)/S(r−1)) / log((r+1)/(r−1)), where S(r) is the number of nodes at
graph distance r. It is averaged over 300 centres per world and over the same radii as each
θ fit. On lattices it is computed from exact shell counts.

## 2. The ball method

*Question it answers: how much does it cost to force a domain wall across a region of size
R, and how does that cost grow with R?* The exponent θ of that growth, |ΔE| ∝ R^θ, is the
spin glass's stiffness exponent. θ > 0 means an ordered low-temperature phase, as in 3D;
θ < 0 means no ordered phase, as in 2D.

The usual method compares periodic and antiperiodic boundary conditions, which needs a
lattice. Here, for any graph:

1. Pick a random centre and take every node within graph distance R (the ball). Give each
   bond a Gaussian coupling J (mean 0, variance 1).
2. On the outer shell, pick a pole p and the shell node q farthest from it. Cap A is the
   quarter of the shell nearest p; cap B is the quarter nearest q. The rest of the shell
   is free.
3. Find the exact ground-state energy with both caps fixed to +1, and again with cap B
   flipped to −1. |ΔE| is the difference.
4. θ is the slope of log mean |ΔE| against log R over a window of radii. The fit is
   weighted by each point's (mean / standard error)². The errors are bootstrap standard
   deviations over samples.

**Exact ground states.** Each ground state is an integer program (spins as 0/1 variables,
one XOR variable per bond), solved by HiGHS to a proven optimum (relative gap 0). Samples
that hit the time limit are recorded, never dropped, and re-solved with a longer limit.
At R = 11–13, balls in the larger half of each radius average 13–80% more |ΔE| than the
smaller half, so dropping the slow (large) samples would bias θ low. Every sample in the
fits below is solved exactly. In total there are about 14,300 samples: 9,538 new, plus
4,771 earlier ones re-imported with their seeds recovered.

**Comparing worlds.** The method is biased at small R, and the bias drifts with R even at
fixed dimension. So worlds are compared only at the same window of radii. For each window,
the lattices define a *lattice line*: θ against d_S, linear between the two lattices
nearest in dimension. Each other world is read off that line, and the difference is
reported in units of the combined error.

## 3. Calibration

![θ over sliding windows, and effective dimension](../results/calibration/theta_windows.png)

- **2D lattice: the method converges to the published value.** Over R = 3–14 it gives
  θ = −0.265 ± 0.039, against about −0.28 published. Windows at small R read high (about
  0 at R 3–6). From R ≈ 8 they agree with −0.28.
- **3D and 4D: it reads high at every reachable radius.**
  - 3D gives +0.43 ± 0.08 over R 2–7, against about +0.24 published.
  - 4D gives +1.03 ± 0.10 over R 2–4, against about +0.6.
  - Exact solving stops at R = 7 in 3D (575 spins, median 27 min per solve) and at R = 4
    in 4D.
- **At fixed dimension the method's θ drifts down with R.**
  - 2D lattice: from about 0 to about −0.4.
  - Diluted 3D (d_S ≈ 3.2): from +0.82 at R 2–4 to +0.11 ± 0.37 at R 6–8.

So a θ from this method at R ≤ 7 is not the large-size exponent. It is only meaningful
compared with lattices at the same radii.

## 4. Results

### 4.1 At matched radii, θ follows effective dimension (with one exception at R 2–4)

![θ against effective dimension at three windows](../results/calibration/theta_vs_d.png)

| World | window | d_S | lattice line | measured θ | difference |
|---|---|---|---|---|---|
| grown | R 3–6 | 2.67 | +0.24 ± 0.08 | +0.31 ± 0.10 | +0.07 ± 0.13 |
| grown | R 4–7 | 2.74 | +0.26 ± 0.14 | +0.14 ± 0.14 | −0.12 ± 0.19 |
| diluted 3D | R 2–4 | 2.94 | +0.66 ± 0.13 | +0.82 ± 0.16 | +0.16 ± 0.21 |
| diluted 3D | R 3–6 | 3.16 | +0.45 ± 0.12 (extrap.) | +0.66 ± 0.11 | +0.20 ± 0.16 |
| 2% swapped | R 3–6 | 3.74 | +0.71 ± 0.20 (extrap.) | +0.75 ± 0.15 | +0.04 ± 0.25 |
| `chain` | R 3–6 | 2.48 | +0.15 ± 0.07 | +0.09 ± 0.11 | −0.06 ± 0.13 |
| `fork` | R 2–4 | 2.92 | +0.65 ± 0.14 | +0.71 ± 0.11 | +0.07 ± 0.17 |
| `fork2` | R 2–4 | 2.92 | +0.64 ± 0.14 | +0.15 ± 0.11 | **−0.49 ± 0.17** |
| `fork2` | R 3–6 | 3.19 | +0.47 ± 0.13 (extrap.) | +0.29 ± 0.11 | −0.18 ± 0.17 |
| 3D with ears (control) | R 2–4 | 3.04 | +0.72 ± 0.11 | +0.66 ± 0.09 | −0.06 ± 0.14 |

(Selected rows. All windows are in `results/calibration/report.txt`.)

**Five worlds agree.** The grown world, diluted 3D, the 2%-swapped world, `chain` and
`fork` are within 1.4 combined errors of the line in every window. Their dimensions run
from 2.4 to 4.3.

**`fork2` departs.** It is 2.8 errors below the line at R 2–4, and 3.6 errors below
`fork`, which has the same dimension at the same radii. The gap closes at R 3–6 and 4–7,
where the comparisons are extrapolated and the errors larger. 31% of `fork2`'s nodes have
degree 2, against 0–3% in the other worlds, and almost all are "ears" (a node joined to
both ends of one bond). A control tested that: a 3D lattice with ears on 15% of its bonds
(31% ear nodes, like `fork2`) reads +0.66 ± 0.09 at R 2–4, 0.4 errors from the line. So
the ears are not the cause, and `fork2`'s departure is unexplained.

**Conclusion.** At R ≥ 3–4 no loopy world tested departs from "θ follows effective
dimension". At R 2–4, local structure can shift θ by about 0.5 at fixed dimension.

### 4.2 The short loops carry the physics, not the degrees

The fully rewired grown world keeps every node's degree. But its 11,100 triangles drop to
about 10, and its balls at R ≤ 5 are nearly trees. A tree has no frustration. The method
returns θ = +4.02 ± 0.20 (R 3–6), which is the cost of cutting a branching tree, not a
spin-glass exponent. So the grown world's spin-glass behaviour comes from its loop
structure, not its degree mix.

### 4.3 At large radii the grown world is inconclusive

![mean |ΔE| against R](../results/calibration/dE_vs_R.png)

At R = 9–13 the grown world's dimension is 2.94, near 3. There is no lattice
comparison at these radii.
- The committed test called θ "consistent with 3D" if within 2 errors of 0.24–0.5. The
  measurement is θ = −0.55 ± 0.47 (369 samples, all solved exactly), which passes at 1.7
  errors.
- But it is equally consistent with 2D (0.6 errors from −0.28).
- This precision was predicted in advance from the sample counts.
- Separating 2D-like from 3D-like at 2 errors would need about 13× the samples: about
  1,100 CPU-hours.

## 5. Limits

- **The tests rule out large departures, not small ones.** Typical errors are ±0.1–0.2 on
  each world and ±0.1–0.2 on the line, across a dimension range where the line moves by
  only about 0.4. Departures smaller than about 0.3–0.4 would go unseen.
- **The line above d = 3 rests on one 4D window (R 2–4).** That window is the one where
  `fork2` shows local structure matters. The comparisons for the 2%-swapped world and for
  `fork` and `fork2` beyond R 2–4 are extrapolations.
- **d_S at r ≤ 4 depends on the estimator** (shell against volume).
- **Few worlds per family.** Two to eight worlds per family. Neither the grown world nor
  the rule families show a detectable difference between their worlds (Kruskal–Wallis
  p ≥ 0.23). For the rewired worlds the bootstrap that also resamples worlds gives errors
  up to about 1.6× larger. No conclusion above changes with the larger errors.
- **The world depends on the update order.** The rule is not causally invariant
  (`reports/causal_invariance.md`). Every result here uses generational updating, as in the
  original code. The same rule updated one event at a time grows a space of effective
  dimension about 2.9 instead of 2.7 at the same size.
- **Few rules.** Three other rewrite rules, chosen for having a finite dimension and
  solvable balls, not sampled at random.

## 6. How it was done, and reproducing it

- **Predictions were committed before the data they concerned were analysed.** They are
  in `predictions/`: Step 1 at 9e3e6fc; Step 3 at 2d8ff67, with an addendum at 4745394;
  Step 5 at 65b1801, with an addendum for the ears control at 7b6efe5. No prediction was written for Step 4, and its 2%-swap control was
  added after seeing the full-rewiring result.
- **Raw results are append-only, one JSON line per sample**, in `results/stiffness.jsonl`
  and `results/legacy.jsonl`. Each line records the world, seed, centre, radius, both
  solves' status and timing, and the git commit.
- **`python calibrate.py`** regenerates every table and figure here, into
  `results/calibration/`.
- **`python runner.py plans/<step>.json`** reruns any step. It resumes, and never
  overwrites.
- **Step-by-step reports** are in `reports/`.
