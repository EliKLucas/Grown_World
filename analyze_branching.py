"""Analysis of results/branching/rows.jsonl (from branching.py).

Question it answers: how fast do sibling branches stop sharing a local picture, and does a
single-event difference spread like a front? Evaluates the five predictions in
predictions/branching.md and writes results/branching/report.txt and three figures.
"""
import json
import os
from collections import defaultdict

import numpy as np

OUT = os.path.join("results", "branching")


def load():
    path = os.path.join(OUT, "rows.jsonl")
    if not os.path.exists(path):          # the repository keeps only the compressed copy
        import gzip
        opener = lambda: gzip.open(path + ".gz", "rt", encoding="utf-8")
    else:
        opener = lambda: open(path, encoding="utf-8")
    with opener() as f:
        meta = json.loads(f.readline())["meta"]
        rows = [json.loads(l) for l in f]
    return meta, rows


def boot_median(x, rng, n=1000):
    x = np.asarray(x)
    return float(np.std([np.median(rng.choice(x, len(x))) for _ in range(n)]))


def main():
    meta, rows = load()
    rng = np.random.default_rng(0)
    lines = []

    def say(s=""):
        print(s); lines.append(s)

    say(f"branching.py commit {meta['commit']}, worlds {meta['seeds']}, split at generation "
        f"{meta['g0']}, followed {meta['horizon']} generations")
    T = range(1, meta["horizon"] + 1)

    # ---- independent
    ind = defaultdict(list)
    ind_world = defaultdict(lambda: defaultdict(list))
    glob_ind = defaultdict(list)
    for r in rows:
        if r["cond"] != "independent":
            continue
        if r["r"] == "global":
            glob_ind[r["t"]].append(r["J"])
        else:
            ind[(r["t"], r["r"])].append(r["J"])
            ind_world[(r["t"], r["r"])][r["seed"]].append(r["J"])
    say("\nINDEPENDENT branches: median overlap J of a region (± bootstrap error of the median)"
        "  [range of per-world medians]")
    say(f"  {'t':>2}  " + "  ".join(f"{'r = ' + str(rr):>26}" for rr in (1, 2, 3))
        + f"  {'whole world':>12}")
    ind_med = {}
    for t in T:
        cells = []
        for rr in (1, 2, 3):
            x = ind[(t, rr)]
            m = float(np.median(x)); ind_med[(t, rr)] = m
            wm = [np.median(v) for v in ind_world[(t, rr)].values()]
            cells.append(f"{m:5.3f} ± {boot_median(x, rng):5.3f} [{min(wm):.2f}-{max(wm):.2f}]")
        say(f"  {t:>2}  " + "  ".join(f"{c:>26}" for c in cells)
            + f"  {np.mean(glob_ind[t]):12.3f}")
    p1 = ind_med[(1, 2)], ind_med[(3, 2)]
    say(f"  P1: median J(r=2) at t=1 = {p1[0]:.3f} (predicted 0.2-0.5), at t=3 = {p1[1]:.3f} "
        f"(predicted < 0.1) -> {'HOLDS' if 0.2 <= p1[0] <= 0.5 and p1[1] < 0.1 else 'FAILS'}")
    spread = max(max(ind_med[(t, rr)] for rr in (1, 2, 3)) - min(ind_med[(t, rr)] for rr in (1, 2, 3))
                 for t in T)
    say(f"  P2: largest spread of median J across r at any t = {spread:.3f} (predicted <= 0.1) -> "
        f"{'HOLDS' if spread <= 0.1 else 'FAILS'}")

    # ---- single: fronts and healing
    fronts = defaultdict(dict)
    ndiff = defaultdict(dict)
    glob_single = defaultdict(list)
    for r in rows:
        if r["cond"] == "single" and r["r"] == "global":
            key = (r["seed"], r["split"])
            fronts[key][r["t"]] = r["front"]
            ndiff[key][r["t"]] = r["n_diff"]
            glob_single[r["t"]].append(r["J"])
    say(f"\nSINGLE-difference branches: {len(fronts)} splits")
    say("  front = largest split-time distance from s of a node whose relations differ")
    say(f"  {'t':>2}  {'mean front':>10}  {'min-max':>8}  {'mean differing relations':>24}"
        f"  {'whole-world J':>13}")
    for t in T:
        fr = [f[t] for f in fronts.values()]
        nd = [n[t] for n in ndiff.values()]
        say(f"  {t:>2}  {np.mean(fr):10.2f}  {min(fr):>3}-{max(fr):<4}  {np.mean(nd):24.1f}"
            f"  {np.mean(glob_single[t]):13.4f}")
    speeds = [f[max(T)] / max(T) for f in fronts.values()]
    over = sum(1 for f in fronts.values() for t in T if f[t] > t)
    say(f"  speed (front at t={max(T)} / {max(T)}): mean {np.mean(speeds):.2f}, "
        f"range {min(speeds):.2f}-{max(speeds):.2f} (predicted >= 0.7) -> "
        f"{'HOLDS' if np.mean(speeds) >= 0.7 else 'FAILS'}")
    say(f"  check: fronts ahead of the maximum speed (front > t): {over} (must be 0)")
    heal = [k for k, n in ndiff.items() if any(n[t + 1] <= n[t] for t in list(T)[:-1])]
    say(f"  P4: splits where the number of differing relations failed to grow in some "
        f"generation: {len(heal)} of {len(ndiff)} -> {'HOLDS' if not heal else 'FAILS'}")

    # ---- single: regions, by distance from s
    reg = defaultdict(dict)                 # (seed, split, anchor, r) -> {t: J}
    dist = {}
    for r in rows:
        if r["cond"] == "single" and r["r"] != "global":
            k = (r["seed"], r["split"], r["anchor"], r["r"])
            reg[k][r["t"]] = r["J"]; dist[k] = r["d"]
    say("\n  median J of a region, by its split-time distance d from s (r = 2); "
        "'1' = all identical")
    dmax = 12
    say(f"  {'t':>2}  " + " ".join(f"{'d=' + str(d):>6}" for d in range(dmax + 1)))
    grid = np.full((len(T), dmax + 1), np.nan)
    for i, t in enumerate(T):
        cells = []
        for d in range(dmax + 1):
            x = [v[t] for k, v in reg.items() if k[3] == 2 and dist[k] == d]
            if x:
                grid[i, d] = np.median(x)
                cells.append("     1" if all(j == 1 for j in x) else f"{np.median(x):6.2f}")
            else:
                cells.append(f"{'':>6}")
        say(f"  {t:>2}  " + " ".join(cells))
    # light-cone check: region identical whenever d > t + r
    viol = sum(1 for k, v in reg.items() for t in T if dist[k] > t + k[3] and v[t] < 1)
    say(f"  check: regions changed although d > t + r: {viol} (expected 0)")

    # P5: after the front arrives, does J fall to the independent level?
    say("\n  P5: regions (r = 2) k generations after the front first changes them, against "
        "independent branches at the same t")
    say(f"  {'k':>2}  {'regions':>7}  {'median J':>8}  {'independent, same t':>19}  {'difference':>10}")
    p5 = None
    for kk in range(0, 4):
        pairs = []
        for k, v in reg.items():
            if k[3] != 2:
                continue
            ts = [t for t in T if v[t] < 1]
            if not ts:
                continue
            t = ts[0] + kk
            if t in v:
                pairs.append((v[t], ind_med[(t, 2)]))
        if pairs:
            a = np.array(pairs)
            diff = np.median(a[:, 0]) - np.median(a[:, 1])
            say(f"  {kk:>2}  {len(a):7d}  {np.median(a[:, 0]):8.3f}  {np.median(a[:, 1]):19.3f}"
                f"  {diff:+10.3f}")
            if kk == 3:
                p5 = diff
    if p5 is not None:
        say(f"  P5 (k = 3, predicted within 0.1) -> {'HOLDS' if abs(p5) <= 0.1 else 'FAILS'}")

    where(meta, say)
    if os.path.exists(os.path.join(OUT, "long.jsonl")):
        long_part(say, ndiff)

    with open(os.path.join(OUT, "report.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    plot(T, ind, ind_med, fronts, grid, dmax)


def long_part(say, ndiff_first):
    """The same single-event splits followed further (branching.py --long): does the
    pocket level off or keep growing? Tests the addendum in predictions/branching.md."""
    with open(os.path.join(OUT, "long.jsonl"), encoding="utf-8") as f:
        meta = json.loads(f.readline())["meta"]
        rows = [json.loads(l) for l in f]
    by = defaultdict(dict)
    for r in rows:
        by[(r["seed"], r["split"])][r["t"]] = r
    T = range(1, meta["horizon"] + 1)
    say(f"\nLONG RUN: {len(by)} single-event splits followed to t = {max(T)} "
        f"(branching.py --long, commit {meta['commit']})")
    mism = sum(1 for k, v in ndiff_first.items() for t, n in v.items()
               if by.get(k, {}).get(t, {}).get("n_diff") != n)
    say(f"  check: t = 1-6 differing-relation counts that differ from the first run: {mism} "
        f"(must be 0)")
    say(f"  {'t':>2}  {'relations':>10}  {'mean share differing':>20}  {'growth factor':>13}  "
        f"{'max share':>9}  {'old nodes changed (mean, max)':>29}  {'front max':>9}")
    mean_share = {}
    for t in T:
        sh = [v[t]["share"] for v in by.values()]
        mean_share[t] = float(np.mean(sh))
        gf = mean_share[t] / mean_share[t - 1] if t > 1 else float("nan")
        old = [v[t]["old_touched"] for v in by.values()]
        say(f"  {t:>2}  {np.mean([v[t]['union'] for v in by.values()]):10.0f}  "
            f"{100 * mean_share[t]:19.2f}%  {gf:13.3f}  {100 * max(sh):8.2f}%  "
            f"{np.mean(old):21.1f}, {max(old):5d}  {max(v[t]['front'] for v in by.values()):9d}")
    t1, t2 = max(T) - 2, max(T)
    g = (mean_share[t2] / mean_share[t1]) ** 0.5
    rng = np.random.default_rng(1)
    keys = list(by)
    boots = []
    for _ in range(2000):
        pick = [keys[i] for i in rng.integers(0, len(keys), len(keys))]
        boots.append((np.mean([by[k][t2]["share"] for k in pick]) /
                      np.mean([by[k][t1]["share"] for k in pick])) ** 0.5)
    verdict = ("saturation" if g < 1.07 else "slow unbounded growth" if g > 1.09
               else "inconclusive")
    say(f"  test: growth factor per generation, t = {t1} to {t2}: {g:.3f} "
        f"(bootstrap over splits ± {np.std(boots):.3f}) -> favours {verdict}")
    say(f"  prediction 2 (old nodes changed stay within 3 steps of the event): "
        f"{'HOLDS' if all(v[t]['front'] <= 3 for v in by.values() for t in T) else 'FAILS'}")
    say(f"  prediction 3 (no split above 10% at t = {t2}): "
        f"{'HOLDS' if all(v[t2]['share'] <= 0.10 for v in by.values()) else 'FAILS'}")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.4))
    for v in by.values():
        a1.plot(list(T), [100 * v[t]["share"] for t in T], color="grey", alpha=0.3, lw=1)
    a1.plot(list(T), [100 * mean_share[t] for t in T], "o-", color="#c44e52",
            label="mean over 40 splits")
    a1.set_yscale("log")
    a1.set_xlabel("generations since the split")
    a1.set_ylabel("share of the world's relations that differ (%)")
    a1.set_title("Single-event difference: size of the pocket")
    a1.legend(fontsize=8); a1.grid(alpha=0.3, which="both")
    gfs = [mean_share[t] / mean_share[t - 1] for t in T if t > 1]
    a2.plot(list(T)[1:], gfs, "o-", color="#c44e52", label="mean share, ratio to previous generation")
    a2.axhline(1, color="k", lw=1)
    a2.axhspan(1.07, 1.09, color="grey", alpha=0.2, label="committed test band (t = 9-11)")
    a2.set_xlabel("generations since the split")
    a2.set_ylabel("growth factor of the share per generation")
    a2.set_title("Is the pocket levelling off?")
    a2.legend(fontsize=8); a2.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "branching_long.png"), dpi=150)


def where(meta, say, seeds=(0, 1), n_splits=10):
    """Rebuild the single-difference branches of the first worlds (same choices as
    branching.measure) and ask where the differences are: among nodes that existed before
    the split, or in newly grown world? And are the old nodes that changed the ones
    reachable from s along the direction of the relations ({x,y} points from x to y)?"""
    import branching as b
    from collections import deque
    g0, hz = meta["g0"], meta["horizon"]
    tot = defaultdict(float); n = 0
    for seed in seeds:
        rng = np.random.default_rng(1000 + seed)
        base = b.grow(g0, seed); adj0, _ = b.undirected(base); pre = sorted(adj0)
        old = set(pre)
        rng.choice(len(pre), min(300, len(pre)), replace=False)   # anchors, as in measure()
        groups = defaultdict(list); out = defaultdict(set)
        for x, y in base:
            groups[x].append(y)
            if x != y:
                out[x].add(y)
        cands = [x for x, ys in groups.items() if len(set(ys)) >= 2]
        for si in rng.choice(len(cands), min(n_splits, len(cands)), replace=False):
            s = cands[si]
            mine = [(x, y) for x, y in base if x == s]
            ref = sorted(b.step(mine, g0, seed, lambda x: 0)); salt = 1
            while sorted(b.step(mine, g0, seed, lambda x: salt)) == ref:
                salt += 1
            down = {s}; q = deque([s])
            while q:
                u = q.popleft()
                for v in out[u]:
                    if v not in down:
                        down.add(v); q.append(v)
            a = c = base
            for g in range(g0, g0 + hz):
                a = b.step(a, g, seed, lambda x: 0)
                c = b.step(c, g, seed, lambda x, g=g: salt if (g == g0 and x == s) else 0)
            _, ra = b.undirected(a); _, rc = b.undirected(c); diff = ra ^ rc
            touched = {u for e in diff for u in e if u in old}
            tot["differing relations"] += len(diff)
            tot["... between two newly grown nodes"] += sum(1 for e in diff
                                                            if e[0] not in old and e[1] not in old)
            tot["old nodes whose relations differ"] += len(touched)
            tot["... reachable from s along relations at the split"] += len(touched & down)
            tot["old nodes reachable from s along relations at the split"] += len(down)
            tot["old nodes in the world"] += len(old)
            n += 1
    say(f"\n  Where single-event differences are at t = {hz} (worlds {list(seeds)}, {n} splits, "
        f"mean per split):")
    for k, v in tot.items():
        say(f"    {k:<58} {v / n:9.1f}")


def plot(T, ind, ind_med, fronts, grid, dmax):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))

    ax = axes[0]
    for rr, c in zip((1, 2, 3), ("#4c72b0", "#c44e52", "#55a868")):
        med = [ind_med[(t, rr)] for t in T]
        lo = [np.percentile(ind[(t, rr)], 25) for t in T]
        hi = [np.percentile(ind[(t, rr)], 75) for t in T]
        ax.plot(list(T), med, "o-", color=c, label=f"region radius r = {rr}")
        ax.fill_between(list(T), lo, hi, color=c, alpha=0.15)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("generations since the split")
    ax.set_ylabel("overlap J of a region (median; band = middle 50%)")
    ax.set_title("Independent branches")
    ax.legend(fontsize=8); ax.grid(alpha=0.3)

    ax = axes[1]
    for f in fronts.values():
        ax.plot([0] + list(T), [0] + [f[t] for t in T], "-", color="grey", alpha=0.35, lw=1)
    ax.plot([0] + list(T), [0] + [np.mean([f[t] for f in fronts.values()]) for t in T], "o-",
            color="#c44e52", label="mean over splits")
    ax.plot([0, max(T)], [0, max(T)], "k--", lw=1, label="maximum possible (1 step per generation)")
    ax.set_xlabel("generations since the split")
    ax.set_ylabel("front: farthest changed node (split-time distance from s)")
    ax.set_title("Single-event difference: how far it has spread")
    ax.legend(fontsize=8); ax.grid(alpha=0.3)

    ax = axes[2]
    im = ax.imshow(grid, origin="lower", aspect="auto", vmin=0, vmax=1, cmap="viridis",
                   extent=(-0.5, dmax + 0.5, min(T) - 0.5, max(T) + 0.5))
    ax.plot([0.5, max(T) + 0.5], [0.5, max(T) + 0.5], "w--", lw=1,
            label="farthest a difference could have spread")
    ax.set_ylim(min(T) - 0.5, max(T) + 0.5)
    ax.legend(fontsize=8, loc="lower right")
    ax.set_xlabel("region's split-time distance d from the differing event")
    ax.set_ylabel("generations since the split")
    ax.set_title("Single-event difference: overlap J (r = 2, median)")
    fig.colorbar(im, ax=ax, label="J (1 = identical)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "branching.png"), dpi=150)


if __name__ == "__main__":
    main()
