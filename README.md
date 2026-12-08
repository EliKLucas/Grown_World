# Grown-world spin glass

Observers and frustrated interactions on a world grown by a Wolfram-style rewrite rule,
and a test of whether its spin-glass physics matches lattices of the same dimension.

## Setup
    pip install -r requirements.txt

Run everything from inside this folder (the scripts import each other).

## Collecting stiffness data

    python runner.py plans/smoke.json --dry-run     # task counts and a runtime estimate
    python runner.py plans/smoke.json               # run; rerun the same command to resume
    python runner.py PLAN --time-limit 900          # retry only tasks that timed out
    python analyze.py                               # tables, timeout rates, theta fits

- A plan (JSON, see `plans/smoke.json` and the `runner.py` docstring) lists world families,
  world seeds, radii and samples per radius.
- Every finished sample is appended at once to `results/stiffness.jsonl` (change with
  `--out`); nothing is ever overwritten. Each run is logged in `results/stiffness.runs.jsonl`
  with the plan, settings, git commit and library versions.
- Timeouts are recorded, not dropped. `analyze.py` flags any point with more than 5%
  timeouts; raise `--time-limit` and rerun so the hard samples are not lost (dropping
  them biases theta).
- Ground states are proven optimal (`--mip-rel-gap 0`, default). The legacy runs used the
  HiGHS default gap (1e-4); on 36 grown balls (R = 6-8) both settings gave identical energies.
- The time limit is wall-clock, so solve times depend on load. On this machine (6 cores,
  12 threads), grown R=7 solves had median 7 s with 2 workers (legacy runs), 9 s with 6
  and 12 s with 12; 12 workers still finish about 30% more samples per hour than 6, and
  give identical results. Leave headroom in `--time-limit` for this.
- Commit code before real runs: the runner records the commit and warns when there are
  uncommitted changes.
- `results/test_*.jsonl` are ignored by git and by `analyze.py`.

## Files
| File | What it does |
|---|---|
| `runner.py` | Parallel, resumable, append-only runner for ball-method samples with exact ground states. |
| `analyze.py` | Per-point tables (samples, timeout rate, mean \|dE\|), weighted and unweighted theta fits with bootstrap errors, sliding windows, per-world splits. |
| `calibrate.py` | Steps 2–5: theta over matched windows of R for every world, set against each world's effective dimension over the same radii; figures in `results/calibration/`. Write-ups: `reports/step2_calibration.md` to `reports/step5_rules.md`, and `reports/methods_and_results.md`. |
| `dimension.py` | Step 1: emergent dimension d(r) out to r = 30 on large grown worlds and lattices (two estimators, saturation checks). Write-up: `reports/step1_dimension.md`. |
| `worlds.py` | World registry: grown worlds, worlds grown by other rewrite rules (`RULES`), degree-preserving rewired grown worlds, periodic lattices of any dimension, diluted 3D lattices, rebuilt deterministically from (kind, params, seed). |
| `import_legacy.py` | Converts the legacy `results/*.npy` to `results/legacy.jsonl`, recovering each sample's world, centre and seed by replaying the legacy seeds. |
| `exact_milp.py` | Exact ground states via integer programming (scipy/HiGHS), with status, gap and bounds. |
| `ballwall.py` | Boundary-free domain-wall method (ball with two clamped caps) that works on any graph. |
| `sheaf_world.py` | Grows the world by rewriting; bounded observers, local truths, gluing, abstraction. `python sheaf_world.py` runs the observer experiments. |
| `validation.py` | Benchmarks: emergent dimension, ground-state energies, exact 2D transfer matrix, 2D stiffness exponent. |
| `pt.py` | Parallel tempering ground-state solver for any graph. |
| `stiffness_3d.py` | 3D lattice stiffness exponent with parallel tempering (periodic vs antiperiodic). |
| `legacy/` | The superseded run scripts (`exact_stiffness.py`, `exact_boost.py`, `analyze_exact.py`). They overwrite their results files; kept for the record only. |

## Reports
- `reports/step1_dimension.md`: the grown world's dimension rises and levels off at
  3.00 ± 0.03 over r = 12–29; at the stiffness radii (R = 3–9) it is still 2.7–2.9.
- `reports/step2_calibration.md`: on the 2D lattice the ball method converges to the
  published θ (−0.265 ± 0.039 over R = 3–14); in 3D and 4D it reads high at every reachable
  radius. At matched radii (R ≤ 7) the grown world's θ is what a lattice of its effective
  dimension gives, within about ±0.2.
- `reports/step3_grown_theta.md`: the grown world's θ out to R = 13 (all samples solved
  exactly). Over R = 9–13 it is −0.55 ± 0.47: within the committed "consistent with 3D"
  test, but equally consistent with 2D, so inconclusive. Deciding it needs about 13× the
  samples.
- `reports/step4_controls.md`: the diluted lattice's extra θ fades with R (small-size
  effect); the fully rewired grown world (same degrees, no short loops) is tree-like and not
  a spin glass at these sizes; a 2%-rewired world, whose effective dimension climbs to 5,
  has a θ that climbs with it, near the lattice line.
- `reports/step5_rules.md`: three other rewrite rules at R ≤ 7. `chain` and `fork` sit on
  the lattice line; `fork2` is 2.8σ below it at R 2–4 (and 3.6σ below `fork` at the same
  dimension), within about 1σ at larger radii. A 3D lattice with the same "ears" as
  `fork2` sits on the line, so the ears don't explain it; the departure is unexplained.
- `reports/methods_and_results.md`: short self-contained note: the method, its
  calibration, and the results with their limits.
- `reports/branching.md`: branching histories (`branching.py`). Sibling branches that
  choose independently share nothing locally after 2–3 generations. Branches that differ by
  one event stay identical except in a pocket of new growth downstream of that event,
  because the rule's relations pass influence in one direction only. Followed to 11
  generations, the pocket levels off at about 2% of the world.
- `reports/causal_invariance.md` (`causal_invariance.py`): the grown world's rule is not
  causally invariant: its causal graph depends on the update order (counterexample at the
  second layer of events), and so does the dimension of space (2.7 updating by
  generations, 2.9 one event at a time). States still mostly reconverge (85–96% of
  competing pairs in small worlds). So no relativity in the Wolfram–Gorard sense.
- `predictions/`: predictions written and committed before the matching data was taken.

## Results so far
`python analyze.py --files results/legacy.jsonl` reproduces the legacy tables. Exponents by
the ball method (weighted fits): 2D lattice -0.17 ± 0.07, grown world +0.26 ± 0.07, 3D
lattice +0.52 ± 0.18, 3D lattice diluted to degree 4 +0.65 ± 0.12. The ball method reads
high at small sizes (Step 2: the 3D lattice gives +0.43 over R = 2–7 against a published
value of about 0.24), so compare worlds with each other at the same radii, not with
published values.
