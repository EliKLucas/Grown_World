# Step 5 prediction (written 2026-12-01, before any stiffness data for these rules)

**Question.** Up to R = 7 the grown world's θ is what a lattice of its effective dimension
gives (Steps 2 and 4). Is that special to its rewrite rule, or does it hold for worlds
grown by other rules?

**Worlds.** Three other rules on the same substrate as the grown world
(`worlds.RULES`, `rule_world`). All keep mean degree 4 and plenty of triangles (about 0.5–0.7
per node), so the balls are loopy and frustrated:
- `chain`: {{x,y},{y,z}} → {{w,y},{y,z},{z,w},{x,w}}
- `fork`: {{x,y},{x,z}} → {{y,z},{y,w},{z,w},{x,w}}
- `fork2`: {{x,y},{x,z}} → {{x,z},{x,w},{y,w},{z,w},{w,v},{y,v}}

Chosen from 10 candidates by their geometry only: rules whose balls grow exponentially
(no finite dimension) or are too big to solve at R = 7 were left out. As a check, the
same engine with the grown world's own rule reproduces its geometry (d_S 2.72 against 2.73
at R = 3–7).

**Known when this was written.** Geometry only, from a preview on these worlds (the final
values come from `calibrate.py`): d_S over R 2–4 / 3–6 / 4–7:
- `chain` 2.36 / 2.49 / 2.57
- `fork` 2.91 / 3.37 / 3.62
- `fork2` 2.92 / 3.20 / 3.30
- the grown world, for comparison, 2.67 at R 3–6.

A 24-sample timing pilot (R = 6, 7, in the local test file `results/test_rules.jsonl`, which is gitignored and
not used in any fit)
also printed |ΔE| values; I have not fitted or compared them.

**Lattice line** (Step 2, `results/calibration/report.txt`): R 2–4 joins 3D (d 2.83,
+0.59) and 4D (d 3.51, +1.03); R 3–6 joins 2D (d 2.00, −0.06) and 3D (d 2.93, +0.36);
R 4–7 joins 2D (+0.08) and 3D (d 2.96, +0.32). With the preview dimensions it predicts:

| Rule | R 2–4 | R 3–6 | R 4–7 |
|---|---|---|---|
| `chain` | (below 3D: extrapolated) | **+0.16** | +0.22 |
| `fork` | **+0.64** | +0.55 (extrapolated) | +0.48 (extrapolated) |
| `fork2` | **+0.65** | +0.47 (extrapolated) | +0.40 (extrapolated) |

**Primary test** (one per rule, the window where its dimension lies between two measured
lattices, so no extrapolation): `chain` at R 3–6, `fork` and `fork2` at R 2–4. A rule
"follows the lattice line" if its measured θ lies within 2 combined errors (its sample
bootstrap and the line's error) of the line at its measured d_S. It counts against
"θ follows effective dimension" if it is more than 2 combined errors off.

**Secondary.** At R 3–6, the order θ(`chain`) < θ(grown) < θ(`fork2`), θ(`fork`), which
follows from their dimensions. `fork` and `fork2` are too close in dimension to order.

**My expectation.** About 65%: all three rules pass the primary test. About 20%: one rule
is off by 2–3 errors. With three tests that happens by chance about 13% of the time, so on
its own it would not be evidence of anything. About 15%: a clear failure, more than 3
errors off or the order reversed. That would mean the growth rule matters beyond the
dimension.

**Limits, stated now.** Errors will be about ±0.1–0.15 per world, and about ±0.1–0.2 on
the line. So only deviations larger than about 0.3–0.4 could be detected: this tests for
large departures from the line, not small ones. The R 2–4 line rests on a single 4D
window, the least checked part of the calibration.
