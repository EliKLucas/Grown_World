# Branching histories: how fast sibling branches stop sharing a picture

**Question.** If the grown world's history branches, and observers can only share a picture
with observers whose world looks locally the same, how long does a region stay the same in
two sibling branches? Does that depend on how far the region is from where the branches
first differed?

The predictions were committed before any data: `predictions/branching.md` (commit
de1440e).

**Short answer.**
- Branches that make their own choices everywhere share nothing locally after 2 to 3
  generations, at every region size measured.
- Branches that differ by **one event** do not diverge as a front sweeping across the world,
  which is what I predicted. Instead, the difference stays in a **pocket**: the newly grown
  world downstream of that event. Everything that existed at the split, even two steps
  away, stays identical.
- The pocket grows faster than the world, but over 6 generations it reaches only 1.3% of
  the relations.

*Note added 2026-12-08 (`reports/causal_invariance.md`).* Overlap here is measured by node
identity: the same node, made by the same event. Up to relabelling, competing branches of
this rule mostly reconverge, at least in small worlds: 85–96% of competing event pairs reach
isomorphic states within 3–4 steps. "Share nothing" below means nothing in common node for
node, not that the worlds are different in shape.

## What was run

- **Code:** `branching.py` (method in its docstring), analysed by `analyze_branching.py`.
- **Worlds:** four, split at generation 12 (about 1,800 nodes), followed for 6 generations
  (to about 70,000 nodes). 2.7 minutes in total.
- **Same node in both branches:** new nodes are named by the event that made them, so the
  same event in two branches makes the same node.
- **Local choices:** choices are drawn locally, so two branches choose the same wherever
  their local situation matches.
- **Engine check:** this engine grows the same geometry as the original (d_S 2.67 to
  2.68 against 2.68 to 2.71; same mean degree and triangle density).
- **Conditions:**
  - **independent**: each branch makes its own choices everywhere after the split. Two
    pairs per world, 300 regions each.
  - **single**: the branches differ in one event at one node s. Ten splits per world,
    with regions sampled at every distance from s.
- **Overlap J:** the share of relations two branches have in common within graph distance
  r of a node that existed at the split. 1 means identical, 0 means nothing shared.
- **Data:** `results/branching/rows.jsonl.gz` (raw). Summary in
  `results/branching/report.txt`.

![branching results](../results/branching/branching.png)

## Result 1: independent branches lose everything within 2–3 generations

| generations since split | 1 | 2 | 3 | 4–6 |
|---|---|---|---|---|
| median J, r = 1 | 0.20 | 0.06 | 0.00 | 0.00 |
| median J, r = 2 | 0.18 | 0.03 | 0.00 | 0.00 |
| median J, r = 3 | 0.19 | 0.04 | 0.01 | 0.00 |
| whole world | 0.26 | 0.06 | 0.01 | 0.00 |

The bootstrap errors on these medians are 0.003 or less, and the four worlds agree to
within 0.01.

- **Why so fast:** about 85% of relations are rewritten in every generation, and the
  pairing in most groups can come out several ways.
- **No region size is protected:** the three radii differ by 0.03 at most.

## Result 2: a single-event difference stays in a pocket of new growth

| generations since split | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| farthest pre-existing node changed (mean over 40 splits, split-time distance from s) | 1.0 | 1.5 | 1.6 | 1.6 | 1.6 | 1.6 |
| differing relations (mean) | 11 | 45 | 138 | 356 | 833 | 1,833 |
| share of the world's relations that differ | 0.16% | 0.36% | 0.61% | 0.85% | 1.07% | 1.28% |

- **The front stalls.** It reaches 1 to 3 steps from s and goes no further. It could move
  one step per generation, and it moves at 0.27 of that on average.
- **The difference still grows**, 2.2 to 4.2 times per generation, and it never shrinks
  in any of the 40 splits.
- **The growth is in new world** (worlds 0 and 1, 20 splits, at t = 6):
  - 96% of differing relations join two nodes that did not exist at the split.
  - On average only 5.9 of the 1,745 pre-existing nodes change.
  - All of those are reachable from s along the direction of the relations at the
    split. Only 7.2 nodes are reachable that way.
- **Regions near s lose their shared picture gradually, not at once.** A region (r = 2)
  whose overlap first drops below 1 still shares 85% of its relations that generation, then
  73%, 59% and 41% over the next three. Independent branches at the same time share 0–18%.
- **Regions two or more steps from s mostly stay identical.** At d = 2, J falls from 1 to
  0.70 over 6 generations, because the region includes some of the pocket's new nodes.
  Every region at d ≥ 3 stays at J = 1, apart from a few at d = 3 to 5, and their median
  stays at 1.00.
- **Check passed:** no region changed before a difference could have reached it (0 cases).

**Why.** The rule's relations have a direction. In {x,y}, x comes first, and a rewrite only
happens among a node's *outgoing* relations. A rewrite at x hands new relations to the nodes
x points at, and creates a new node w that only ever receives relations. So influence flows
only along the arrows, and the arrows point overwhelmingly to newer nodes. A different
event changes what grows out of its spot. It cannot reach back into the world that already
exists.

In causal-graph terms, the difference does have a light cone, but that cone points into new
growth, not across existing space.

## The predictions

| # | Prediction | Result |
|---|---|---|
| 1 | Independent: median J (r = 2) is 0.2–0.5 after 1 generation, and below 0.1 after 3 | **fails narrowly**: 0.18 after 1 generation (just below the range); 0.00 after 3 (holds) |
| 2 | Region size hardly matters (within 0.1) | **holds**: within 0.03 |
| 3 | Single: the front moves at 0.7 or more of maximum speed | **fails**: 0.27, and the front stalls after 2–3 generations |
| 4 | Single: the difference never heals | **holds**: it grows every generation in all 40 splits |
| 5 | Single: within 3 generations of the difference arriving, a region looks like independent branches (within 0.1) | **fails**: 0.41 against 0.00 |

The main surprise (3 and 5) came from something I didn't account for: the direction of
the relations.

## What it means for the observer picture

- **"Similar histories" has a concrete meaning here.** Two branches that differ by a few
  events are identical except in the pockets that grow out of those events.
  - An observer whose region lies outside every pocket shares its picture with the sibling
    branch exactly.
  - An observer inside a pocket loses it gradually, over several generations.
- **Branches that differ everywhere can't share anything** after 2–3 generations. That
  matches "too much deviation and they can't interact", and here the cut-off is quick and
  sharp.
- **So the threshold rule would group branches by which pockets an observer occupies,**
  not by a single distance between whole histories. This is the local measure of
  similarity proposed earlier, and it turns out to be the natural one: whole-world overlap
  stays above 98.7% for single-event branches. That says little about the observers who
  are inside a pocket.
- **A pocket does not take over** (longer run below): its share levels off at a few
  percent of the world.

## Longer run: the pocket levels off

*Question it answers: does a single-event pocket eventually take over the world?* The same
40 splits followed to t = 11, when each world has about 3 million relations
(`python branching.py --long --horizon 11`, 14 min). The test was committed before the run
(addendum in `predictions/branching.md`, commit 8c855ad). Generations 1–6 reproduce the
first run exactly (0 mismatches).

![pocket size and growth over 11 generations](../results/branching/branching_long.png)

| generations since split | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|
| relations in the world | 143,000 | 264,000 | 488,000 | 901,000 | 1.66 M | 3.07 M |
| mean share differing | 1.28% | 1.46% | 1.63% | 1.79% | 1.92% | 2.04% |
| growth factor of the share | 1.19 | 1.15 | 1.12 | 1.09 | 1.08 | 1.06 |
| largest share in any split | 2.89% | 3.21% | 3.50% | 3.77% | 4.02% | 4.24% |

- **The committed test.** The growth factor from t = 9 to 11 is 1.068 ± 0.002. That is below
  1.07, so by the rule it favours **saturation**. It is only 0.002 below the boundary, so the
  test on its own is a narrow pass.
- **The shape is clearer than the threshold** (read after the fact). Each generation, the
  excess growth (factor − 1) shrinks by a nearly constant ratio, 0.79–0.82. That is the
  geometric decay expected if the share levels off. Under slow unbounded growth,
  (factor − 1) × t would stay constant; instead it falls from 1.0 at t = 7 to 0.67 at t = 11.
  Continuing the geometric decay puts the limit at about 2.6% on average. That is an
  extrapolation, not a measurement.
- **The changed old nodes stopped changing at t = 4.** There are 6.4 per split on average,
  at most 14, and never more than 3 steps from the event. The pocket is what grows out of
  that fixed handful of nodes. (Predictions 2 and 3 hold: the front stays within 3 steps,
  and no split exceeds 10%; the largest reaches 4.2%.)

**So:** in this world, two histories that differ by one event stay almost entirely the same.
They differ in a pocket that settles at a few percent of the world: the descendants of the
few nodes the event touched. A pocket does not take over. Many separate differences could
still add up; this run measured one at a time.

## Caveats

- **Only the relations are compared.** Spins, couplings and observers' beliefs are not part
  of this measurement.
- **Small worlds at the split** (about 1,800 nodes). Six generations for the regional
  measurements, eleven for the whole-world pocket size.
- **The direction of influence belongs to this rule.** Other rules, such as `chain`, which
  pairs relations end to end, may pass influence both ways. The pocket picture should not be
  assumed for them.
- **The engine is a statistical copy, not the original code path.** Choices are drawn
  locally rather than from one global shuffle; `--check` shows the same geometry.
- **Branching happens per generation.** In "single" the branches differ by exactly one
  event, which is closest to a multiway system. "Independent" is the extreme case of
  branching everywhere at once.
