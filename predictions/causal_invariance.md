# Causal invariance of the grown world's rule: prediction (written 2026-12-08, before any results for this rule)

**Question.** Does the grown world's history (which events fed which: its causal graph)
depend on the order in which updates are made? In the Wolfram–Gorard framework, special
relativity comes from *causal invariance*: every update order gives the same causal graph,
so a choice of update order behaves like a choice of reference frame. Without it, the rule
has no frame-independent spacetime in that sense.

**Method** (`causal_invariance.py`; definitions in its docstring).
- **Test 1 (decisive, large worlds).** n_t is the number of events at causal depth t. It is
  a property of the causal graph alone, so causal invariance requires n_t to be the same in
  every update order. We compare it only at depths that are provably finished (no event of
  that depth can still happen).
  - Update orders: G, by generations (how the grown world is made), with 4 random seeds, to
    generation 19 (about 130,000 events); and S, one random event at a time, with 4 seeds,
    for the same number of events.
  - Any difference at a finished depth is a counterexample, and so a proof that the rule
    is not causally invariant (given correct code).
- **Test 2 (diagnostic, small worlds).** In the exact multiway system (states up to
  isomorphism), take pairs of overlapping events with different results. Can the two
  results still evolve into the same world within k steps? Two settings: branch points up
  to depth 3 with k = 3, and up to depth 2 with k = 4. Unresolved within k is not a proof
  that the pair never resolves.

**Known before writing** (controls and engine checks only, nothing on this rule's results):
- **Engine.** The G engine reproduces the grown world: 20,780 nodes after 16 generations,
  against 20,446 for the original code at another seed.
- **Control spawn** {{x,y}} → {{x,y},{y,w}}, trivially causally invariant: n_t is identical
  (1, 2, 4, 8, …) in every order at every finished depth. The test does not report false
  differences.
- **Control contract** {{x,y},{y,z}} → {{x,z}} on a 2,048-relation path: every order
  reaches the same final state, yet n_t differs between orders (n_1 is 887 or 883 under G,
  702 or 685 under S). Confluence and causal-graph invariance are different properties,
  and Test 1 separates them.
- **Control shortcut** {{x,y},{y,z}} → {{x,z},{y,z}} (confluent): all 75 overlapping pairs
  resolve within 4 steps (20, 43, 10 and 2 at 1, 2, 3 and 4 steps). All 77 non-overlapping
  pairs resolve in 1 step.
- **Control keepfirst** {{x,y},{x,z}} → {{x,y}} (not confluent): its 1 pair is unresolved.
- **Size.** The grown-world rule's multiway system has 1, 3, 18, 156 and 1,776 distinct
  states at depths 1 to 5.
- **Reasoning from the rule itself.** After the first event, node 0 holds four depth-1
  relations. Generational updating always pairs them into two depth-2 events.
  Sequential updating can pair a depth-1 relation with a depth-2 one, making a depth-3
  event instead.

**Predictions.**
1. **The rule is not causally invariant.** n_t differs between at least two update orders
   at some finished depth. (90%)
   - a. G and S already differ at a finished depth t ≤ 3. (75%)
   - b. Different seeds of G differ among themselves at some finished depth ≤ 6. (70%)
2. **Competing branches mostly fail to reconverge quickly.** Fewer than half of the
   overlapping branch pairs resolve within k steps, in both settings. (60%) Every
   non-overlapping pair resolves in 1 step (a code check).
3. **The causal structure differs statistically, not only in detail.** In the finished
   layers, the distribution of how old an event's older input is (its "gap") differs
   between G and S, judged by a chi-squared test with p < 0.001. (75%)

**Descriptive, no prediction:** the spatial dimension d_S (r = 3–7) of the final state,
under G and S at the same number of events.

**What the outcomes would mean.**
- **If 1 holds:** in Wolfram's sense, this rule has no frame-independent spacetime. Its
  causal structure depends on an update order that nothing in the rule fixes. The options
  would then be:
  - a different, causally invariant rule (a search over small rules);
  - or a privileged update order. That would be a preferred frame, which relativity
    forbids, unless frame dependence vanishes statistically at large scales.
- **Prediction 3 is a first check on that last possibility.**
- **If 1 fails** (n_t identical everywhere it is finished): the rule passes a necessary
  condition, though not a sufficient one, and is worth testing further.
