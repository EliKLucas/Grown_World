"""World registry for the runner.

Question this answers: "which graph was this sample measured on, exactly?"
Every world is rebuilt deterministically from (kind, params, seed), so a record that stores
those three things (plus a hash of the resulting graph, as a check) can always be rebuilt.

A *family* is a kind plus its params, e.g. "grown(gens=16)". Samples from different seeds
of the same family are pooled when fitting theta; the seed is kept so they can be split.
"""
import hashlib
import random

import ballwall as B
import pt


def lattice_adj(L, d):
    """Periodic L^d hypercubic lattice. For d = 2, 3 this is identical (same neighbour
    order) to ballwall.lattice_adj, which matters because build_ball's tie-breaking
    depends on neighbour order. Unlike that function it also works for d >= 4."""
    n, edges, _ = pt.lattice(L, d, periodic=(True,) * d)
    adj = {i: [] for i in range(n)}
    for u, v in edges:
        adj[u].append(v); adj[v].append(u)
    return adj


def diluted_3d(L, keep, seed):
    """3D lattice with each bond kept with probability `keep` (4/6 gives mean degree 4).
    Identical to the legacy exact_stiffness.diluted_3d."""
    adj = B.lattice_adj(L, 3)
    rnd = random.Random(seed)
    out = {u: [] for u in adj}
    for u in adj:
        for v in adj[u]:
            if u < v and rnd.random() < keep:
                out[u].append(v); out[v].append(u)
    return out


def rewired(gens, swaps_per_edge, seed):
    """The grown world (same gens and seed) with its edges randomly rewired, keeping every
    node's degree: repeated double-edge swaps (a-b, c-d) -> (a-d, c-b), skipping any swap
    that would create a self-loop or a repeated edge.

    Question it answers (Step 4 control): is it the grown world's geometry (short loops,
    3D-like growth of balls) that sets its theta, or just its mix of node degrees? Rewiring
    keeps the degrees and destroys the geometry; the result is a random graph whose balls
    grow exponentially with R (no finite dimension)."""
    adj = B.grown_adj(gens, seed=seed)
    edges = sorted((u, v) for u in adj for v in adj[u] if u < v)
    present = set(edges)
    rnd = random.Random(f"rewire-{seed}")
    target, done, tries = int(swaps_per_edge * len(edges)), 0, 0
    while done < target and tries < 20 * target:
        tries += 1
        i, j = rnd.randrange(len(edges)), rnd.randrange(len(edges))
        (a, b), (c, d) = edges[i], edges[j]
        if rnd.random() < 0.5:
            c, d = d, c
        if len({a, b, c, d}) < 4:
            continue
        e1, e2 = (min(a, d), max(a, d)), (min(c, b), max(c, b))
        if e1 in present or e2 in present:
            continue
        present.difference_update((edges[i], edges[j]))
        present.update((e1, e2))
        edges[i], edges[j] = e1, e2
        done += 1
    out = {u: [] for u in adj}
    for u, v in sorted(present):
        out[u].append(v); out[v].append(u)
    return out


def eared_3d(L, ear_prob, seed):
    """3D periodic lattice where each bond, with probability `ear_prob`, gets an "ear": a
    new node joined to both ends of the bond (a triangle hanging on the bond). Distances
    between lattice nodes are unchanged; the ears are degree-2 nodes.

    Question it answers (Step 5 control): `fork2` reads a low theta at R = 2-4, and 31% of
    its nodes are degree-2 nodes sitting on a triangle, exactly like these ears. Does a
    lattice with known 3D physics, decorated the same way, also read low at small R?
    ear_prob = 0.15 gives 31% ear nodes, matching fork2."""
    adj = {u: list(v) for u, v in B.lattice_adj(L, 3).items()}
    rnd = random.Random(f"ears-{seed}")
    nxt = len(adj)
    for u in range(L ** 3):
        for v in list(adj[u]):
            if u < v and v < L ** 3 and rnd.random() < ear_prob:
                adj[nxt] = [u, v]
                adj[u].append(nxt); adj[v].append(nxt)
                nxt += 1
    return adj


# Step 5: other rewrite rules. Each rule rewrites two binary relations into new ones, on the
# same substrate as the grown world (start from two self-loops on one node, rewrite a
# maximal set of disjoint matches per generation, drop self-loops and repeated edges at
# the end). "fork" matches {{x,y},{x,z}} (two relations from the same node), "chain"
# matches {{x,y},{y,z}}. w and v are new nodes. All three keep mean degree 4, like the
# grown world, so only the way the world grows differs.
RULES = {
    # {{x,y},{y,z}} -> {{w,y},{y,z},{z,w},{x,w}}
    "chain": ("chain", ["wy", "yz", "zw", "xw"]),
    # {{x,y},{x,z}} -> {{y,z},{y,w},{z,w},{x,w}}
    "fork": ("fork", ["yz", "yw", "zw", "xw"]),
    # {{x,y},{x,z}} -> {{x,z},{x,w},{y,w},{z,w},{w,v},{y,v}}
    "fork2": ("fork", ["xz", "xw", "yw", "zw", "wv", "yv"]),
    # the grown world's own rule, for checking this engine against B.grown_adj
    "wolfram": ("fork", ["xz", "xw", "yw", "zw"]),
}


def rule_world(rule, gens, seed):
    """World grown for `gens` generations by RULES[rule].

    Question it answers (Step 5): does theta follow effective dimension for worlds grown
    by other rules, or is the grown world's agreement with the lattice line special to
    its rule?"""
    lhs, rhs = RULES[rule]
    rnd = random.Random(f"rule-{rule}-{seed}")
    edges = {0: (0, 0), 1: (0, 0)}
    next_edge, next_node = 2, 1
    new_vars = [c for c in "wv" if any(c in pair for pair in rhs)]
    for _ in range(gens):
        ids = list(edges)
        rnd.shuffle(ids)
        by_first = {}
        for e in ids:
            by_first.setdefault(edges[e][0], []).append(e)
        matches = []
        if lhs == "fork":
            for group in by_first.values():
                for i in range(0, len(group) - 1, 2):
                    matches.append((group[i], group[i + 1]))
        else:
            used = set()
            for e1 in ids:
                if e1 in used:
                    continue
                for e2 in by_first.get(edges[e1][1], ()):
                    if e2 != e1 and e2 not in used:
                        matches.append((e1, e2)); used.update((e1, e2))
                        break
        for e1, e2 in matches:
            x, y = edges[e1]
            z = edges[e2][1]
            var = {"x": x, "y": y, "z": z}
            for c in new_vars:
                var[c] = next_node; next_node += 1
            del edges[e1], edges[e2]
            for a, b in rhs:
                edges[next_edge] = (var[a], var[b]); next_edge += 1
    nbrs = {}
    for u, v in edges.values():
        if u != v:
            nbrs.setdefault(u, set()).add(v); nbrs.setdefault(v, set()).add(u)
    return {u: sorted(nbrs[u]) for u in sorted(nbrs)}


BUILDERS = {
    "grown": lambda p, s: B.grown_adj(p["gens"], seed=s),
    "lattice": lambda p, s: lattice_adj(p["L"], p["d"]),          # seed unused
    "diluted3d": lambda p, s: diluted_3d(p["L"], p["keep"], s),
    "rewired": lambda p, s: rewired(p["gens"], p["swaps"], s),
    "rule": lambda p, s: rule_world(p["rule"], p["gens"], s),
    "eared3d": lambda p, s: eared_3d(p["L"], p["ears"], s),
}


def family(spec):
    """Canonical name for a world spec like {"kind": "grown", "gens": 16}."""
    params = {k: v for k, v in spec.items() if k != "kind"}
    inner = ",".join(f"{k}={v:.6g}" if isinstance(v, float) else f"{k}={v}"
                     for k, v in sorted(params.items()))
    return f"{spec['kind']}({inner})"


def check_radius(spec, R):
    """Return a problem string if radius R is invalid for this world, else None.
    On a periodic lattice a ball must not wrap around and touch itself."""
    if spec["kind"] in ("lattice", "diluted3d", "eared3d") and spec["L"] < 2 * R + 2:
        return f"{family(spec)}: L={spec['L']} too small for R={R} (need L >= {2 * R + 2})"
    return None


def graph_hash(adj):
    """Short fingerprint of a graph, including neighbour order (which affects balls)."""
    h = hashlib.sha1()
    for u in adj:
        h.update(f"{u}:{','.join(map(str, adj[u]))};".encode())
    return h.hexdigest()[:12]


_cache = {}


def get_world(spec, seed):
    """(adj, node list, hash), built once per process and cached."""
    key = (family(spec), seed)
    if key not in _cache:
        params = {k: v for k, v in spec.items() if k != "kind"}
        adj = BUILDERS[spec["kind"]](params, seed)
        _cache[key] = (adj, list(adj), graph_hash(adj))
    return _cache[key]
