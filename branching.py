"""Branching histories of the grown world: how fast do sibling branches stop sharing a
local picture?

Question it answers: if the world's history branches, and an observer can only share a
picture with observers in branches whose world looks locally the same, how long after a
split does a region still look the same in both branches? Does it depend on how far the
region is from where the branches first differed?

The rule is the grown world's, {{x,y},{x,z}} -> {{x,z},{x,w},{y,w},{z,w}}, applied in
generations as in sheaf_world.World: relations are grouped by their first element, put in
random order within each group, and paired off. Two changes make branches comparable:

1. Provenance names. A node is named by the event that created it: (generation, x, the
   pair {y, z}, an index for identical pairs in the same group). If two branches perform
   the same event, they create the same-named node. Nodes that exist before a split are
   literally shared. So "the same node in both branches" has a definite meaning.
2. Local randomness. The order within x's group is drawn from a random generator seeded by
   (world seed, generation, x's name, the names of x's relations, a branch salt). Two
   branches therefore make the same choice wherever their local situation is the same,
   and a difference can only spread along relations. (sheaf_world.World instead shuffles
   all relations globally; the pairing is a uniform random order within each group in
   both, so the two engines grow statistically the same world. `--check` tests that.)

Branching conditions, both splitting at generation g0 from one shared history:
  independent  each branch makes its own choices everywhere from g0 on (salt differs at
               every node): the fastest possible divergence.
  single       the branches differ in one choice only, at one node s at generation g0,
               and afterwards follow the same local rule: like two histories that differ
               by a single event, as in a multiway system.

Overlap of a region: nodes within graph distance r of an anchor node (a node that existed
before the split, so it exists in both branches). Jaccard index of the two branches'
relation sets inside the region (undirected, ignoring repeats and self-loops):
1 = identical picture, 0 = nothing in common.

    python branching.py --check        engine check only (geometry, group sizes)
    python branching.py                full measurement -> results/branching/
    python branching.py --long --horizon 11
                                       the same single-event splits followed further
"""
import argparse
import hashlib
import json
import os
import random
import subprocess
import sys
import time
from collections import defaultdict, deque

import numpy as np

OUT = os.path.join("results", "branching")


def H(*parts):
    """Stable 63-bit name from a tuple of ints/strings."""
    h = hashlib.blake2b(repr(parts).encode(), digest_size=8).digest()
    return int.from_bytes(h, "big") >> 1


def step(edges, gen, seed, salt_of):
    """One generation. edges: list of (first, second) names (a multiset).
    salt_of(x) gives the branch salt for x's group at this generation."""
    groups = defaultdict(list)
    for x, y in edges:
        groups[x].append(y)
    out = []
    for x, seconds in groups.items():
        seconds.sort()
        if len(seconds) < 2:
            out.extend((x, y) for y in seconds)
            continue
        rnd = random.Random(H("pair", seed, gen, x, tuple(seconds), salt_of(x)))
        rnd.shuffle(seconds)
        seen = defaultdict(int)
        for i in range(0, len(seconds) - 1, 2):
            y, z = seconds[i], seconds[i + 1]
            key = (min(y, z), max(y, z))
            w = H("w", gen, x, key, seen[key])
            seen[key] += 1
            out += [(x, z), (x, w), (y, w), (z, w)]
        if len(seconds) % 2:
            out.append((x, seconds[-1]))
    return out


def grow(gens, seed, start=None, g_from=0, salt_of=lambda g, x: 0):
    edges = start if start is not None else [(0, 0), (0, 0)]
    for g in range(g_from, gens):
        edges = step(edges, g, seed, lambda x, g=g: salt_of(g, x))
    return edges


def undirected(edges):
    """{node: set of neighbours} and the set of undirected relations (no self-loops)."""
    adj = defaultdict(set)
    rel = set()
    for u, v in edges:
        if u != v:
            adj[u].add(v); adj[v].add(u)
            rel.add((min(u, v), max(u, v)))
    return adj, rel


def ball(adj, a, r):
    dist = {a: 0}
    q = deque([a])
    while q:
        u = q.popleft()
        if dist[u] == r:
            continue
        for v in adj[u]:
            if v not in dist:
                dist[v] = dist[u] + 1
                q.append(v)
    return dist


def region_rel(adj, a, r):
    nodes = ball(adj, a, r)
    return {(min(u, v), max(u, v)) for u in nodes for v in adj[u] if v in nodes}


def jaccard(s, t):
    return len(s & t) / len(s | t) if (s or t) else 1.0


# ---------------------------------------------------------------- engine check

def check():
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import ballwall as B
    import dimension as D
    rng = np.random.default_rng(0)

    def geometry(adj):
        nodes = list(adj); idx = {u: i for i, u in enumerate(nodes)}
        a2 = {idx[u]: [idx[v] for v in adj[u]] for u in nodes}
        ip, ind = D.to_csr(a2); seen = np.zeros(len(nodes), bool)
        S = np.array([D.shell_counts(ip, ind, c, 8, seen)
                      for c in rng.choice(len(nodes), 300, replace=False)], float)
        r, d = D.d_shell(S.mean(0))
        tri = sum(len(set(a2[u]) & set(a2[v])) for u in a2 for v in a2[u] if u < v) // 3
        deg = np.mean([len(v) for v in a2.values()])
        return len(nodes), deg, tri / len(nodes), d[(r >= 3) & (r <= 7)].mean()

    for s in range(2):
        ref = B.grown_adj(16, seed=s)
        adj, _ = undirected(grow(16, seed=s))
        print("seed", s, "original engine: nodes %d  <k> %.2f  tri/node %.3f  d_S(3-7) %.2f"
              % geometry(ref))
        print("seed", s, "branching engine: nodes %d  <k> %.2f  tri/node %.3f  d_S(3-7) %.2f"
              % geometry({u: sorted(v) for u, v in adj.items()}))
    edges = grow(10, seed=0)
    sizes = defaultdict(int)
    for x, _ in edges:
        sizes[x] += 1
    m = np.array(list(sizes.values()))
    tot = m.sum()
    print("generation 10: %d relations, %d nodes with outgoing relations" % (tot, len(m)))
    for k in (1, 2, 3, 4, 5):
        print("  share of relations in groups of size %s: %.3f" % (k, m[m == k].sum() / tot))
    print("  share in groups of size >= 6: %.3f" % (m[m >= 6].sum() / tot))
    print("  share rewritten (in a pair): %.3f" % ((m - m % 2)[m >= 2].sum() / tot))


# ---------------------------------------------------------------- measurement

def measure(seeds, g0, horizon, radii, n_anchors, n_splits, log):
    rows = []
    for seed in seeds:
        rng = np.random.default_rng(1000 + seed)
        base = grow(g0, seed)
        adj0, _ = undirected(base)
        pre = sorted(adj0)
        anchors = [pre[i] for i in rng.choice(len(pre), min(n_anchors, len(pre)), replace=False)]

        # independent continuation: two pairs of sibling branches
        for pair in ((1, 2), (3, 4)):
            a = b = base
            for g in range(g0, g0 + horizon):
                a = step(a, g, seed, lambda x: pair[0])
                b = step(b, g, seed, lambda x: pair[1])
                adjA, relA = undirected(a); adjB, relB = undirected(b)
                for r in radii:
                    for an in anchors:
                        rows.append(dict(cond="independent", seed=seed, pair=pair[0], t=g - g0 + 1,
                                         r=r, anchor=an, J=jaccard(region_rel(adjA, an, r),
                                                                   region_rel(adjB, an, r))))
                rows.append(dict(cond="independent", seed=seed, pair=pair[0], t=g - g0 + 1,
                                 r="global", J=jaccard(relA, relB), nodes=len(adjA)))
            log(f"seed {seed} independent pair {pair}: done")

        # single difference at a node s with >= 2 distinct outgoing relations
        groups = defaultdict(list)
        for x, y in base:
            groups[x].append(y)
        cands = [x for x, ys in groups.items() if len(set(ys)) >= 2]
        for si in rng.choice(len(cands), min(n_splits, len(cands)), replace=False):
            s = cands[si]
            # find a salt for s that changes the outcome of s's group at generation g0
            ref = step([(x, y) for x, y in base if x == s], g0, seed, lambda x: 0)
            salt = 1
            while sorted(step([(x, y) for x, y in base if x == s], g0, seed,
                              lambda x: salt)) == sorted(ref):
                salt += 1
            d_s = ball(adj0, s, 50)
            near = [u for u in pre if u in d_s]
            by_d = defaultdict(list)
            for u in near:
                by_d[d_s[u]].append(u)
            sample = []
            for d, us in sorted(by_d.items()):
                k = min(len(us), 25)
                sample += [us[i] for i in rng.choice(len(us), k, replace=False)]
            a = b = base
            for g in range(g0, g0 + horizon):
                a = step(a, g, seed, lambda x: 0)
                b = step(b, g, seed, lambda x, g=g: salt if (g == g0 and x == s) else 0)
                adjA, relA = undirected(a); adjB, relB = undirected(b)
                diff = relA ^ relB
                touched = {u for e in diff for u in e if u in d_s}
                rows.append(dict(cond="single", seed=seed, split=s, t=g - g0 + 1, r="global",
                                 J=jaccard(relA, relB), n_diff=len(diff),
                                 front=max((d_s[u] for u in touched), default=-1)))
                for r in radii:
                    for an in sample:
                        rows.append(dict(cond="single", seed=seed, split=s, t=g - g0 + 1, r=r,
                                         anchor=an, d=d_s[an],
                                         J=jaccard(region_rel(adjA, an, r),
                                                   region_rel(adjB, an, r))))
            log(f"seed {seed} single split at {s}: done")
    return rows


def long_one(args):
    """Single-difference branches of one world, followed far: only whole-world numbers
    per generation. Same splits as measure() (same random draws), so t = 1..6 must
    reproduce the first run exactly."""
    seed, g0, horizon, n_splits = args
    rng = np.random.default_rng(1000 + seed)
    base = grow(g0, seed)
    adj0, _ = undirected(base)
    pre = sorted(adj0); old = set(pre)
    rng.choice(len(pre), min(300, len(pre)), replace=False)     # anchors, as in measure()
    groups = defaultdict(list)
    for x, y in base:
        groups[x].append(y)
    cands = [x for x, ys in groups.items() if len(set(ys)) >= 2]
    rows = []
    for si in rng.choice(len(cands), min(n_splits, len(cands)), replace=False):
        s = cands[si]
        mine = [(x, y) for x, y in base if x == s]
        ref = sorted(step(mine, g0, seed, lambda x: 0)); salt = 1
        while sorted(step(mine, g0, seed, lambda x: salt)) == ref:
            salt += 1
        d_s = ball(adj0, s, 50)
        a = b = base
        for g in range(g0, g0 + horizon):
            a = step(a, g, seed, lambda x: 0)
            b = step(b, g, seed, lambda x, g=g: salt if (g == g0 and x == s) else 0)
            _, ra = undirected(a); _, rb = undirected(b)
            diff = ra ^ rb
            union = len(ra) + len(rb) - len(ra & rb) if len(diff) else len(ra)
            touched = {u for e in diff for u in e if u in old}
            pocket_nodes = {u for e in diff for u in e}
            nodes = len({u for e in ra for u in e})
            rows.append(dict(seed=seed, split=s, t=g - g0 + 1, n_diff=len(diff), union=union,
                             share=len(diff) / union, old_touched=len(touched),
                             front=max((d_s.get(u, -1) for u in touched), default=-1),
                             pocket_nodes=len(pocket_nodes), nodes=nodes))
            del ra, rb, diff
    return rows


def main_long(seeds, g0, horizon):
    from multiprocessing import Pool
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "long.jsonl")
    if os.path.exists(path):
        sys.exit(f"{path} exists; refusing to overwrite")
    commit = subprocess.run(["git", "-c", "safe.directory=*", "rev-parse", "--short=12", "HEAD"],
                            capture_output=True, text=True).stdout.strip()
    t0 = time.time()
    with Pool(len(seeds)) as pool:
        parts = pool.map(long_one, [(s, g0, horizon, 10) for s in seeds])
    with open(path, "w", encoding="utf-8") as f:
        f.write(json.dumps(dict(meta=dict(commit=commit, seeds=seeds, g0=g0, horizon=horizon))) + "\n")
        for part in parts:
            for r in part:
                f.write(json.dumps(r) + "\n")
    print(f"wrote {path} in {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2, 3])
    ap.add_argument("--g0", type=int, default=12)
    ap.add_argument("--horizon", type=int, default=6)
    ap.add_argument("--long", action="store_true",
                    help="single-difference branches only, whole-world numbers, far horizon")
    args = ap.parse_args()
    if args.check:
        return check()
    if args.long:
        return main_long(args.seeds, args.g0, args.horizon)
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "rows.jsonl")
    if os.path.exists(path):
        sys.exit(f"{path} exists; refusing to overwrite")
    commit = subprocess.run(["git", "-c", "safe.directory=*", "rev-parse", "--short=12", "HEAD"],
                            capture_output=True, text=True).stdout.strip()
    t0 = time.time()
    log = lambda s: print(f"[{(time.time() - t0) / 60:5.1f} min] {s}", flush=True)
    rows = measure(args.seeds, args.g0, args.horizon, radii=(1, 2, 3), n_anchors=300,
                   n_splits=10, log=log)
    with open(path, "w", encoding="utf-8") as f:
        f.write(json.dumps(dict(meta=dict(commit=commit, seeds=args.seeds, g0=args.g0,
                                          horizon=args.horizon))) + "\n")
        for r in rows:
            f.write(json.dumps(r) + "\n")
    log(f"wrote {len(rows)} rows to {path}")


if __name__ == "__main__":
    main()
