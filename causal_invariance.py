"""Is the grown world's rule causally invariant?

Question it answers: does the history of the grown world (which events fed which: the
causal graph) depend on the order in which updates are made? Wolfram and Gorard derive
special relativity from "causal invariance": every update order gives the same causal
graph, so the order behaves like a choice of reference frame. If the rule lacks it, the
world has no frame-independent spacetime in that sense.

Rule: {{x,y},{x,z}} -> {{x,z},{x,w},{y,w},{z,w}} from {{0,0},{0,0}}. Every relation on
the right is a new relation made by the event, including {x,z}.

Two tests, each with controls.

TEST 1 (decisive, large worlds): causal depth profile.
  The depth of an event is 1 + the larger depth of the events that made its two inputs
  (the first event has depth 1). n_t = number of events at depth t. n_t is a property of
  the causal graph alone, so if the rule is causally invariant, n_t is the same for every
  update order. n_t is final once no two unused relations of depth <= t - 1 could still
  be rewritten together (no future event can then have depth <= t). We compare n_t only
  at such finished depths. Any difference there between two update orders shows the
  causal graph depends on the order: a proof by counterexample, with no search cutoff.
  Update orders:
    G  generations: rewrite a maximal set of disjoint matches each step, in random order
       (exactly how the grown world is made), 4 seeds.
    S  sequential: one event at a time, at a random relation and a random partner,
       4 seeds, run for the same number of events as G.
  Controls:
    spawn     {{x,y}} -> {{x,y},{y,w}}: matches never compete, so it is causally invariant
              trivially. n_t must be identical (2^(t-1)) in every order. Checks the code.
    contract  {{x,y},{y,z}} -> {{x,z}} on a path of 2048 relations: every order ends in the
              same single relation (confluent), yet the causal graph is a balanced tree in
              one order and a chain in another. Shows that the two properties differ.

TEST 2 (diagnostic, small worlds): do competing branches reconverge?
  The full multiway system (every possible single event, states identified up to
  isomorphism) from the initial state. For each state up to depth D and each pair of
  events there that overlap (use a common relation) and give non-isomorphic results A, B:
  is there a j <= k with a state reachable from A in j steps isomorphic to one reachable
  from B in j steps? (Each event adds 2 relations and 1 node, so a common state must be
  the same number of steps away.) Unresolved within k is not a proof that it never
  resolves; it is reported as such.
  Controls: shortcut {{x,y},{y,z}} -> {{x,z},{y,z}} on a 6-relation path (every order
  ends with every node pointing at the last one, so it is confluent: every pair must
  resolve, given enough steps; k = 4 for it);
  keepfirst {{x,y},{x,z}} -> {{x,y}} from {{0,1},{0,2},{1,3}} (two different end states:
  some pair must stay unresolved). Non-overlapping event pairs must all resolve in 1 step
  (they commute); this is checked as well.

    python causal_invariance.py            both tests -> results/causal_invariance/
"""
import json
import os
import random
import subprocess
import sys
import time
from collections import Counter, defaultdict

import numpy as np

OUT = os.path.join("results", "causal_invariance")


# ======================================================================= TEST 1

class World:
    """Relations with ids; groups by first (and by second, for contract)."""

    def __init__(self, rels):
        self.first, self.second, self.depth = [], [], []
        self.alive, self.apos = [], {}
        self.by1, self.p1 = defaultdict(list), {}
        self.by2, self.p2 = defaultdict(list), {}
        self.next_node = 1 + max(max(r) for r in rels)
        self.n = Counter()
        self.gap = Counter()
        self.gap_by_depth = Counter()      # (depth, gap) -> events; used by the analysis
        self.events = 0
        for u, v in rels:
            self.add(u, v, 0)

    def add(self, u, v, d):
        i = len(self.first)
        self.first.append(u); self.second.append(v); self.depth.append(d)
        self.apos[i] = len(self.alive); self.alive.append(i)
        self.p1[i] = len(self.by1[u]); self.by1[u].append(i)
        self.p2[i] = len(self.by2[v]); self.by2[v].append(i)
        return i

    @staticmethod
    def _rm(lst, pos, i):
        j = lst[-1]; k = pos.pop(i)
        lst[k] = j
        if j != i:
            pos[j] = k
        lst.pop()

    def remove(self, i):
        self._rm(self.alive, self.apos, i)
        self._rm(self.by1[self.first[i]], self.p1, i)
        self._rm(self.by2[self.second[i]], self.p2, i)

    def new_node(self):
        self.next_node += 1
        return self.next_node - 1

    def event(self, rule, ins):
        ds = [self.depth[i] for i in ins]
        d = 1 + max(ds)
        self.n[d] += 1
        self.gap[d - 1 - min(ds)] += 1
        self.gap_by_depth[(d, d - 1 - min(ds))] += 1
        self.events += 1
        for i in ins:
            self.remove(i)
        if rule == "wolfram":
            a, b = ins
            x, y, z = self.first[a], self.second[a], self.second[b]
            w = self.new_node()
            for u, v in ((x, z), (x, w), (y, w), (z, w)):
                self.add(u, v, d)
        elif rule == "contract":
            a, b = ins
            self.add(self.first[a], self.second[b], d)
        elif rule == "spawn":
            (a,) = ins
            x, y = self.first[a], self.second[a]
            self.add(x, y, d); self.add(y, self.new_node(), d)

    def finished_depth(self, rule):
        """Largest t such that every event of depth <= t has happened (and none can come)."""
        if rule == "spawn":
            return min((self.depth[i] for i in self.alive), default=10 ** 9)
        best = 10 ** 9
        if rule == "wolfram":
            for g in self.by1.values():
                if len(g) >= 2:
                    best = min(best, sorted(self.depth[i] for i in g)[1])
        elif rule == "contract":
            for a in self.alive:
                for b in self.by1[self.second[a]]:
                    if b != a:
                        best = min(best, max(self.depth[a], self.depth[b]))
        return best


def start(rule):
    if rule == "contract":
        return World([(i, i + 1) for i in range(2048)])
    if rule == "spawn":
        return World([(0, 1)])
    return World([(0, 0), (0, 0)])


def run_generations(rule, seed, gens=None, max_events=None):
    rnd = random.Random(f"G-{rule}-{seed}")
    W = start(rule)
    g = 0
    while (gens is None or g < gens):
        if rule == "wolfram":
            evs = []
            for x in list(W.by1):
                grp = list(W.by1[x]); rnd.shuffle(grp)
                evs += [(grp[i], grp[i + 1]) for i in range(0, len(grp) - 1, 2)]
        elif rule == "contract":
            order = list(W.alive); rnd.shuffle(order); used = set(); evs = []
            for a in order:
                if a in used:
                    continue
                cands = [b for b in W.by1[W.second[a]] if b not in used and b != a]
                if cands:
                    b = rnd.choice(cands); used.update((a, b)); evs.append((a, b))
        else:
            evs = [(i,) for i in W.alive]
        if not evs:
            break
        for ins in evs:
            if max_events is not None and W.events >= max_events:
                return W
            W.event(rule, ins)
        g += 1
    return W


def run_sequential(rule, seed, n_events):
    rnd = random.Random(f"S-{rule}-{seed}")
    W = start(rule)
    tries = 0
    while W.events < n_events:
        if not W.alive:
            break
        a = W.alive[rnd.randrange(len(W.alive))]
        if rule == "wolfram":
            g = W.by1[W.first[a]]
            if len(g) < 2:
                tries += 1
                if tries > 10 ** 6:
                    break
                continue
            b = a
            while b == a:
                b = g[rnd.randrange(len(g))]
            ins = (a, b) if rnd.random() < 0.5 else (b, a)
        elif rule == "contract":
            cands = [(a, b) for b in W.by1[W.second[a]] if b != a] + \
                    [(c, a) for c in W.by2[W.first[a]] if c != a]
            if not cands:
                tries += 1
                if tries > 10 ** 6:
                    break
                continue
            ins = rnd.choice(cands)
        else:
            ins = (a,)
        tries = 0
        W.event(rule, ins)
    return W


def spatial_dimension(W, rng):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import dimension as D
    adj = defaultdict(set)
    for i in W.alive:
        u, v = W.first[i], W.second[i]
        if u != v:
            adj[u].add(v); adj[v].add(u)
    nodes = list(adj); idx = {u: k for k, u in enumerate(nodes)}
    a2 = {idx[u]: [idx[v] for v in adj[u]] for u in nodes}
    ip, ind = D.to_csr(a2); seen = np.zeros(len(nodes), bool)
    S = np.array([D.shell_counts(ip, ind, c, 8, seen)
                  for c in rng.choice(len(nodes), min(300, len(nodes)), replace=False)], float)
    r, d = D.d_shell(S.mean(0))
    return float(d[(r >= 3) & (r <= 7)].mean()), len(nodes)


def test1(log):
    out = {}
    rng = np.random.default_rng(0)
    plans = [("spawn", 14), ("contract", None), ("wolfram", 19)]
    for rule, gens in plans:
        runs = {}
        for seed in range(4):
            Wg = run_generations(rule, seed, gens=gens)
            runs[f"G{seed}"] = Wg
        target = min(W.events for W in runs.values())
        for seed in range(4):
            runs[f"S{seed}"] = run_sequential(rule, seed, target)
        res = {}
        for name, W in runs.items():
            fd = W.finished_depth(rule)
            res[name] = dict(events=W.events, finished=fd,
                             n={int(t): int(c) for t, c in sorted(W.n.items())},
                             gap={int(k): int(c) for k, c in sorted(W.gap.items())},
                             max_depth=max(W.n))
            if rule == "wolfram":
                res[name]["d_S"], res[name]["nodes"] = spatial_dimension(W, rng)
        out[rule] = res
        log(f"test 1, {rule}: " + ", ".join(f"{k} {v['events']} events, finished to depth "
                                             f"{v['finished']}" for k, v in res.items()))
    return out


# ======================================================================= TEST 2

def apply_small(rule, rels, ins):
    rels = list(rels)
    w = 1 + max(max(r) for r in rels)
    picked = [rels[i] for i in ins]
    for i in sorted(ins, reverse=True):
        rels.pop(i)
    if rule == "wolfram":
        (x, y), (_, z) = picked
        rels += [(x, z), (x, w), (y, w), (z, w)]
    elif rule == "contract":
        (x, _), (_, z) = picked
        rels.append((x, z))
    elif rule == "shortcut":
        (x, y), (_, z) = picked
        rels += [(x, z), (y, z)]
    elif rule == "keepfirst":
        rels.append(picked[0])
    return tuple(sorted(rels))


def small_events(rule, rels):
    ev = []
    for i, (a, b) in enumerate(rels):
        for j, (c, d) in enumerate(rels):
            if i == j:
                continue
            if rule in ("wolfram", "keepfirst") and a == c:
                ev.append((i, j))
            if rule in ("contract", "shortcut") and b == c:
                ev.append((i, j))
    return ev


class Canon:
    """States up to isomorphism: WL hash buckets, exact check inside a bucket."""

    def __init__(self):
        import networkx as nx
        self.nx = nx
        self.buckets = defaultdict(list)
        self.states = []

    def graph(self, rels):
        G = self.nx.DiGraph()
        loops = Counter(); mult = Counter()
        for u, v in rels:
            G.add_node(u); G.add_node(v)
            if u == v:
                loops[u] += 1
            else:
                mult[(u, v)] += 1
        for (u, v), m in mult.items():
            G.add_edge(u, v, m=str(m))
        for u in G.nodes:
            G.nodes[u]["l"] = str(loops[u])
        return G

    def id(self, rels):
        G = self.graph(rels)
        h = self.nx.weisfeiler_lehman_graph_hash(G, node_attr="l", edge_attr="m", iterations=4)
        for sid in self.buckets[h]:
            if self.nx.is_isomorphic(G, self.states[sid][1],
                                     node_match=lambda a, b: a["l"] == b["l"],
                                     edge_match=lambda a, b: a["m"] == b["m"]):
                return sid
        sid = len(self.states)
        self.states.append((rels, G))
        self.buckets[h].append(sid)
        return sid


def test2_rule(rule, init, D, k, log):
    C = Canon()
    children = {}

    def kids(sid):
        if sid not in children:
            rels = C.states[sid][0]
            children[sid] = {e: C.id(apply_small(rule, rels, e)) for e in small_events(rule, rels)}
        return children[sid]

    def reach(sid, j, memo={}):
        key = (sid, j)
        if key not in memo:
            memo[key] = {sid} if j == 0 else set().union(*[reach(c, j - 1) for c in set(kids(sid).values())]) \
                if kids(sid) else set()
        return memo[key]

    root = C.id(tuple(sorted(init)))
    layer, seen = {root}, {root}
    parents = [root]
    for _ in range(D):
        nxt = set()
        for s in layer:
            nxt |= set(kids(s).values())
        nxt -= seen; seen |= nxt; parents += sorted(nxt); layer = nxt
    rows = []
    for s in parents:
        ev = kids(s)
        items = list(ev.items())
        for i in range(len(items)):
            for j in range(i + 1, len(items)):
                (e1, a), (e2, b) = items[i], items[j]
                if a == b:
                    continue
                overlap = bool(set(e1) & set(e2))
                res = None
                for jj in range(1, k + 1):
                    if reach(a, jj) & reach(b, jj):
                        res = jj
                        break
                rows.append(dict(overlap=overlap, resolved_in=res))
    pairs = defaultdict(set)
    summary = {}
    for ov in (True, False):
        sel = [r for r in rows if r["overlap"] == ov]
        summary["overlapping" if ov else "non-overlapping"] = dict(
            pairs=len(sel),
            resolved=sum(r["resolved_in"] is not None for r in sel),
            by_steps={str(j): sum(r["resolved_in"] == j for r in sel) for j in range(1, k + 1)})
    summary["states"] = len(C.states)
    log(f"test 2, {rule}: {summary}")
    return summary


def test2(log):
    return {
        "shortcut (control, confluent)": test2_rule(
            "shortcut", [(i, i + 1) for i in range(6)], D=2, k=4, log=log),
        "keepfirst (control, not confluent)": test2_rule(
            "keepfirst", [(0, 1), (0, 2), (1, 3)], D=1, k=3, log=log),
        "wolfram (grown world), D=3 k=3": test2_rule(
            "wolfram", [(0, 0), (0, 0)], D=3, k=3, log=log),
        "wolfram (grown world), D=2 k=4": test2_rule(
            "wolfram", [(0, 0), (0, 0)], D=2, k=4, log=log),
    }


def main():
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "results.json")
    if os.path.exists(path):
        sys.exit(f"{path} exists; refusing to overwrite")
    commit = subprocess.run(["git", "-c", "safe.directory=*", "rev-parse", "--short=12", "HEAD"],
                            capture_output=True, text=True).stdout.strip()
    t0 = time.time()
    log = lambda s: print(f"[{(time.time() - t0) / 60:5.1f} min] {s}", flush=True)
    r1 = test1(log)
    r2 = test2(log)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(dict(commit=commit, test1=r1, test2=r2), f, indent=1)
    log(f"wrote {path}")


if __name__ == "__main__":
    main()
