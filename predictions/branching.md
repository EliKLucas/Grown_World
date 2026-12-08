# Branching histories: prediction (written 2026-12-08, before any divergence data)

**Question.** If the grown world's history branches, and observers can only share a
picture with observers whose world looks locally the same, how long after a split does a
region still look the same in two sibling branches? Does it depend on how far the region is
from where the branches first differed?

**Method** (`branching.py`, details in its docstring). The grown world's rule, with nodes
named by the event that created them, so the same event in two branches makes the same
node. Choices are drawn locally, so two branches choose the same wherever their local
situation is the same. Four worlds, split at generation 12 (about 1,800 nodes), followed for
6 generations (to about 70,000 nodes).

- **independent**: the branches make their own choices everywhere after the split.
- **single**: the branches differ in one choice at one node s, then follow the same rule.
- **Overlap J**: Jaccard index of the relations within graph distance r (1, 2, 3) of a node
  that existed before the split. 1 = identical picture, 0 = nothing shared.

**Known before writing.**
- `python branching.py --check`: this engine grows the same geometry as the original
  (d_S 2.67 to 2.68, against 2.68 to 2.71; mean degree 4.00; triangles per node 0.54).
- At generation 10, 85% of relations are rewritten in each generation. Most belong to
  groups of 3 to 5 relations sharing a first element, where the pairing can come out in
  many ways.
- Two facts follow from the construction, so they are checks, not predictions:
  - Distances between existing nodes never shrink.
  - A difference can only spread from a node to its neighbours, one step per generation.

  So in **single**, the region of difference can grow by at most one step (measured at
  split time) per generation: a built-in "speed of light". A region of radius r at
  distance d from s must be identical while t < d − r, roughly.

**Predictions.**
1. **Independent branches lose their shared picture almost at once.** Median J (r = 2) is
   between 0.2 and 0.5 after one generation, and below 0.1 after three. (65%)
2. **Region size hardly matters for independent branches.** Median J at r = 1, 2 and 3
   agree within 0.1 at each t. Rewriting is uniform, so no scale is protected. (60%)
3. **In single, the difference front moves at close to its maximum speed.** At least 0.7
   steps per generation in split-time distance, averaged over t = 1 to 6. Almost every node
   is rewritten each generation, so a difference should be passed on almost every time.
   (60%)
4. **In single, the difference never heals.** The number of differing relations grows in
   every generation, for every split. (85%)
5. **Behind the front, single looks like independent.** Within 3 generations of the front
   reaching a region, its median J falls to within 0.1 of the independent value at the
   same t. (55%)

**What it would mean for the observer picture.**
- If 1 to 5 hold, branches that differ everywhere can't share anything after one or two
  generations.
- Branches that differ by one event keep an identical picture everywhere outside a growing
  "cone" around that event. Two observers in sibling branches can then share a picture if
  and only if the branch point is not yet in their past.
- That would give a definite, causal version of "too much deviation and they can't
  interact".
- If 3 fails (a slow front), differences would stay local for a long time. That would give a
  regime where a large population of nearly identical branches coexists.

**Limits stated now.**
- This measures only the structure: the relations. It does not measure spins or observers'
  beliefs.
- Branching happens per generation, and in **independent** at every node at once; a
  multiway system that branches one event at a time is closer to **single**.
- The worlds are small at the split (about 1,800 nodes), so regions of radius 3 are a
  noticeable part of the world.
