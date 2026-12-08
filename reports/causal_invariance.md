# Is the grown world's rule causally invariant?

**Question.** In the Wolfram–Gorard framework, special relativity comes from *causal
invariance*: whatever order the updates are made in, the causal graph (which events fed
which) comes out the same, so the order acts like a choice of reference frame. Does the
grown world's rule, {{x,y},{x,z}} → {{x,z},{x,w},{y,w},{z,w}}, have this property?

The predictions were committed before any results for this rule:
`predictions/causal_invariance.md` (commit 7973981).

**Short answer: no.**
- **It isn't causally invariant.** There is a counterexample at the second layer of events.
- **The difference isn't a detail.** Updating one event at a time instead of by
  generations gives a causal graph that grows differently. It even gives a spatial world
  of a different dimension: 2.9 instead of 2.7, at the same size.
- **The states still mostly reconverge.** In small worlds, 85–96% of competing branches
  evolve back into the same world, up to relabelling. So the rule is close to confluent,
  while its causal structure is not invariant. The difference between those two properties
  is what decides this.

## The counterexample, by hand

After the first event, node 0 has four relations, all made by that event (causal depth 1).
- **Updating by generations** (how the grown world is made) pairs all four into two events.
  Both have depth 2.
- **Updating one event at a time** can do one of those events first. That adds two new
  depth-2 relations at node 0. The next event can then pair a leftover depth-1 relation
  with a new depth-2 relation, giving a depth-3 event.

In that order, only one event ever has depth 2. Two orders, two different causal graphs: two
depth-2 events against one. Causal invariance requires them to be the same. Test 1 found
exactly this, in 2 of 4 sequential runs (seeds 0 and 2), at a depth that is provably
finished.

## What was run

- **Code:** `causal_invariance.py` (definitions and controls in its docstring), analysed by
  `analyze_causal_invariance.py`. 11 minutes in total.
- **Test 1 (decisive).** The number of events at each causal depth, n_t, is a property of
  the causal graph alone, so causal invariance requires the same n_t in every update order.
  - It is compared only at depths that are provably finished: no two unused relations that
    could still be rewritten together are that shallow.
  - Update orders: by generations (4 seeds, to about 130,000 events) and one event at a time
    (4 seeds, the same number of events).
- **Test 2 (diagnostic).** The exact multiway system, with states identified up to
  isomorphism. For pairs of competing (overlapping) events with different results: can both
  results still reach the same world within k more steps? Two settings: branch points up to
  depth 3 with k = 3 (395,617 states explored), and up to depth 2 with k = 4 (291,461
  states).

**Controls** (all behaved as required):

| Control | What it should show | Result |
|---|---|---|
| spawn {{x,y}} → {{x,y},{y,w}} (causally invariant) | identical n_t in every order | identical in all 28 pairs of runs |
| contract {{x,y},{y,z}} → {{x,z}} (always reaches the same end state) | n_t can still differ | differs in all 28 pairs |
| shortcut {{x,y},{y,z}} → {{x,z},{y,z}} (confluent) | every competing pair reconverges | 75 of 75, within 4 steps |
| keepfirst {{x,y},{x,z}} → {{x,y}} (not confluent) | a pair stays unresolved | 1 of 1 unresolved |
| non-overlapping event pairs, every rule | reconverge in 1 step (they commute) | all of them |

![causal depth profiles and event structure](../results/causal_invariance/causal_invariance.png)

## Result 1: the causal graph depends on the update order

| run | finished to depth | n_1 | n_2 | n_3 | n_4 | n_5 | n_6 | n_7 | n_8 |
|---|---|---|---|---|---|---|---|---|---|
| generations, seed 0 | 19 | 1 | 2 | 3 | 6 | 11 | 21 | 39 | 71 |
| generations, seed 1 | 19 | 1 | 2 | 3 | 6 | 12 | 20 | 39 | 73 |
| generations, seed 3 | 19 | 1 | 2 | 3 | 7 | 12 | 21 | 40 | 76 |
| one at a time, seed 0 | 17 | 1 | **1** | 2 | 4 | 3 | 5 | 7 | 8 |
| one at a time, seed 2 | 16 | 1 | **1** | 1 | 2 | 3 | 5 | 6 | 8 |

(Seeds 1 and 2 of generations, and seeds 1 and 3 of one at a time, are in `report.txt`.)

- **Every pair of the 8 runs differs at some finished depth** (28 of 28).
- **Even the generational runs differ among themselves**, from depth 4 on (6 against 7
  events).
- **The difference is large, not small.** Per depth, generational updating builds the
  causal graph about 1.85 times wider each layer. One event at a time builds it about
  1.2–1.4 times wider. By depth 8 that is 68–76 events against 8–16.

## Result 2: the difference is statistical, not only in detail

How old is each event's older input, compared with the youngest it could have been (its
"gap")? Shares of events in finished layers:

| gap | 0 | 1 | 2 | 3+ |
|---|---|---|---|---|
| by generations (527,482 events) | 0.83 | 0.16 | 0.01 | 0.00 |
| one at a time (2,069 events) | 0.40 | 0.31 | 0.15 | 0.15 |

Chi-squared p is too small to print. The shares don't depend on depth, which was checked
after the fact: at depths ≤ 14 only, which are finished in every run, the shares are 0.83 /
0.16 / 0.01 / 0.00 against 0.40 / 0.34 / 0.14 / 0.12, the same pattern.

**The spatial world differs too.** At the same number of events (about 125,000), its
effective dimension d_S (r = 3–7) is:
- 2.70–2.72 under generational updating (4 seeds);
- 2.89–2.91 one event at a time (4 seeds).

This is descriptive: states at equal event counts are different slices of the history.
But the gap of 0.19 is about ten times the spread between seeds (0.02).

## Result 3: states mostly reconverge anyway

| setting | competing pairs | reconverge within k | by 1 / 2 / 3 / 4 steps |
|---|---|---|---|
| branch points to depth 3, k = 3 | 2,616 | 2,237 (85.5%) | 1,608 / 242 / 387 / – |
| branch points to depth 2, k = 4 | 294 | 283 (96.3%) | 200 / 36 / 35 / 12 |

- **Most competing branches evolve back into the same world, up to relabelling.** The share
  rises with the number of steps allowed.
- **Whether all of them eventually do is not settled.** 379 and 11 pairs, respectively,
  were still unresolved at the limit.
- **So the rule is like the contract control:** close to confluent (the states come back
  together), but not causally invariant (the record of which events fed which differs).

## The predictions

| # | Prediction | Result |
|---|---|---|
| 1 | n_t differs between orders at a finished depth (not causally invariant) | **holds** |
| 1a | generations against one at a time: differ at a finished depth ≤ 3 | **holds** (depth 2) |
| 1b | generational seeds differ among themselves at a finished depth ≤ 6 | **holds** (depth 4) |
| 2 | fewer than half of competing pairs reconverge within k | **fails**: 85.5% and 96.3% |
| 3 | gap distributions differ, p < 0.001 | **holds**, also at matched depths |

## What it means

- **This rule cannot give relativity in the Wolfram–Gorard sense.** Its causal structure
  depends on an update order that the rule leaves open. And the dependence doesn't fade
  with size:
  - the growth rate per causal layer differs by update order;
  - so does the event structure;
  - even the dimension of space differs.

  Choosing one order would be a preferred frame, which relativity forbids.
- **"The grown world" is the rule plus generational updating.** Every earlier step in this
  project (dimension, stiffness, branching) used generational updating. Those results
  describe that world. The same rule updated one event at a time grows a space of
  dimension 2.9, not 2.7, at the same size. (Steps 2–5 suggest θ would follow, but that was
  not measured.)
- **A correction to the branching report.** "Independent branches share nothing locally"
  was measured by node identity: the same node, made by the same event. Up to relabelling,
  competing branches mostly reconverge, at least in small worlds. Both statements are
  true; they answer different questions. A note has been added there.
- **Three ways forward toward a model with relativity:**
  1. **Search for causally invariant rules.** Test 1 is fast (seconds per rule) and
     decisive. It can screen every small rule of this size, then check the survivors for a
     finite dimension.
  2. **Make causal order the starting point, not a by-product.** In causal set theory
     (Sorkin and others) the causal graph is the fundamental object, and Lorentz invariance
     holds statistically by construction. This removes the update-order problem entirely,
     at the cost of leaving the rewriting picture.
  3. **Keep this rule and measure the dependence directly.** Find out how differently the
     same rule behaves under each update order. That is a description of the problem, not
     a fix for it.

## Caveats

- **Test 2 covers small worlds only** (up to about 13 relations) and at most 4 extra steps.
  An unresolved pair might resolve later.
- **Test 1 needs only one counterexample.** Its sequential order is one random choice among
  many. Other orders, such as oldest-first, were not tried; they could only add differences.
- **The finished-depth criterion is argued in the code's docstring.** The spawn control,
  where it must give identical results in every order, confirms it in practice.
- **This tests the rule as written.** In Wolfram's framework some rules are made causally
  invariant by modifying them, for example adding a canonical order to the matching. Such
  variants were not explored.
