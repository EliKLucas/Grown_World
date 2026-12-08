"""Analysis of results/causal_invariance/results.json (from causal_invariance.py).

Question it answers: does the grown world's causal graph depend on the update order
(Test 1), and do competing branches reconverge (Test 2)? Evaluates the predictions in
predictions/causal_invariance.md; writes report.txt and causal_invariance.png.

The gap distribution in finished layers (prediction 3) needs gaps per depth, which the
first run did not store. The runs are fully seeded, so they are rebuilt here exactly; the
check that the rebuilt n_t equal the stored ones confirms this.
"""
import json
import os
import sys
from itertools import combinations

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import causal_invariance as C

OUT = C.OUT


def main():
    with open(os.path.join(OUT, "results.json"), encoding="utf-8") as f:
        R = json.load(f)
    lines = []

    def say(s=""):
        print(s); lines.append(s)

    say(f"causal_invariance.py commit {R['commit']}")
    say("\nTEST 1: events per causal depth, n_t, compared only at finished depths")
    first_diff = {}
    for rule, runs in R["test1"].items():
        say(f"\n  rule {rule}")
        tmax = 8
        say(f"    {'run':>4} {'events':>8} {'finished':>9} {'max depth':>9}  n_t for t = 1..{tmax} "
            f"('.' = not finished)")
        for name, v in runs.items():
            fin = v["finished"]
            cells = [str(v["n"].get(str(t), 0)) if t <= fin else "." for t in range(1, tmax + 1)]
            say(f"    {name:>4} {v['events']:8d} {fin if fin < 10 ** 8 else 'all':>9} "
                f"{v['max_depth']:9d}  " + " ".join(f"{c:>6}" for c in cells))
        diffs = []
        for a, b in combinations(runs, 2):
            top = min(runs[a]["finished"], runs[b]["finished"], max(runs[a]["max_depth"], runs[b]["max_depth"]))
            for t in range(1, top + 1):
                if runs[a]["n"].get(str(t), 0) != runs[b]["n"].get(str(t), 0):
                    diffs.append((a, b, t)); break
        first_diff[rule] = diffs
        pairs = len(list(combinations(runs, 2)))
        if diffs:
            low = min(diffs, key=lambda x: x[2])
            say(f"    pairs of orders that differ at a finished depth: {len(diffs)} of {pairs}; "
                f"earliest: {low[0]} vs {low[1]} at t = {low[2]}")
        else:
            say(f"    pairs of orders that differ at a finished depth: 0 of {pairs}")

    w = R["test1"]["wolfram"]
    d = first_diff["wolfram"]
    gs = [x for x in d if x[0][0] == "G" and x[1][0] == "S" or x[0][0] == "S" and x[1][0] == "G"]
    gg = [x for x in d if x[0][0] == "G" and x[1][0] == "G"]
    say("\n  Predictions")
    say(f"    1  differs between some orders at a finished depth: {'HOLDS' if d else 'FAILS'}")
    say(f"    1a G vs S differ at a finished depth <= 3: "
        f"{'HOLDS' if any(x[2] <= 3 for x in gs) else 'FAILS'}")
    say(f"    1b G seeds differ among themselves at a finished depth <= 6: "
        f"{'HOLDS' if any(x[2] <= 6 for x in gg) else 'FAILS'}")
    say(f"    controls: spawn differing pairs {len(first_diff['spawn'])} (must be 0); "
        f"contract differing pairs {len(first_diff['contract'])} (must be > 0)")

    # prediction 3: rebuild wolfram runs, gaps in finished layers
    from scipy.stats import chi2_contingency
    gens = 19
    table = {"G": np.zeros(4), "S": np.zeros(4)}
    ok = True
    target = min(v["events"] for k, v in w.items() if k[0] == "G")
    for k, v in w.items():
        seed = int(k[1:])
        W = C.run_generations("wolfram", seed, gens=gens) if k[0] == "G" else \
            C.run_sequential("wolfram", seed, target)
        ok &= {str(t): c for t, c in W.n.items()} == v["n"]
        for (dd, gp), c in W.gap_by_depth.items():
            if dd <= v["finished"]:
                table[k[0]][min(gp, 3)] += c
    chi2, p, _, _ = chi2_contingency(np.array([table["G"], table["S"]]))
    say(f"\n  Prediction 3 (rebuilt runs reproduce stored n_t: {'yes' if ok else 'NO'})")
    say("    events in finished layers by gap (how many depths older the older input is than "
        "needed): 0 / 1 / 2 / 3+")
    for k in "GS":
        frac = table[k] / table[k].sum()
        say(f"    {k}: {int(table[k].sum()):7d} events   " + "  ".join(f"{x:.3f}" for x in frac))
    say(f"    chi-squared {chi2:.1f}, p = {p:.2g} -> {'HOLDS' if p < 0.001 else 'FAILS'} (predicted p < 0.001)")
    # after the fact: same comparison at matched depths (S's finished layers stop at 14-17)
    tm = {"G": np.zeros(4), "S": np.zeros(4)}
    for k, v in w.items():
        seed = int(k[1:])
        W = C.run_generations("wolfram", seed, gens=gens) if k[0] == "G" else             C.run_sequential("wolfram", seed, target)
        for (dd, gp), c in W.gap_by_depth.items():
            if dd <= 14:
                tm[k[0]][min(gp, 3)] += c
    p14 = chi2_contingency(np.array([tm["G"], tm["S"]]))[1]
    say("    after the fact, depths <= 14 only (finished in every run): "
        + "; ".join(f"{k}: " + " ".join(f"{x:.3f}" for x in tm[k] / tm[k].sum()) for k in "GS")
        + f"; p = {p14:.2g}")

    say("\n  Spatial dimension of the final state (descriptive): d_S over r = 3-7")
    for k, v in w.items():
        say(f"    {k}: d_S {v['d_S']:.2f}  ({v['nodes']} nodes)")

    say("\nTEST 2: overlapping branch pairs that reconverge within k steps")
    for name, s in R["test2"].items():
        o, n = s["overlapping"], s["non-overlapping"]
        frac = o["resolved"] / o["pairs"] if o["pairs"] else float("nan")
        say(f"  {name:<36} states {s['states']:6d}  overlapping pairs {o['pairs']:6d}, resolved "
            f"{o['resolved']:6d} ({100 * frac:5.1f}%), by steps {o['by_steps']};  "
            f"non-overlapping {n['resolved']}/{n['pairs']} resolved")
    wk = [v for k, v in R["test2"].items() if k.startswith("wolfram")]
    p2 = all(v["overlapping"]["resolved"] < 0.5 * v["overlapping"]["pairs"] for v in wk)
    nonov = all(v["non-overlapping"]["resolved"] == v["non-overlapping"]["pairs"] for v in R["test2"].values())
    say(f"  prediction 2 (fewer than half resolve, both settings): {'HOLDS' if p2 else 'FAILS'}; "
        f"non-overlapping all resolved in every rule: {'yes' if nonov else 'NO'}")

    with open(os.path.join(OUT, "report.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    plot(R, table)


def plot(R, table):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
    for ax, rule, title in ((axes[0], "spawn", "Control: spawn (causally invariant)"),
                            (axes[1], "wolfram", "Grown-world rule")):
        for k, v in R["test1"][rule].items():
            fin = min(v["finished"], v["max_depth"])
            ts = list(range(1, fin + 1))
            ax.plot(ts, [max(v["n"].get(str(t), 0), 0.8) for t in ts],
                    "o-" if k[0] == "G" else "s--", ms=4, alpha=0.8,
                    color=("#c44e52" if k[0] == "G" else "#4c72b0"),
                    label=f"{'generations' if k[0] == 'G' else 'one event at a time'}, seed {k[1:]}")
        ax.set_yscale("log")
        ax.set_xlabel("causal depth t (finished depths only)")
        ax.set_ylabel("events at depth t, n_t")
        ax.set_title(title)
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=7)
    ax = axes[2]
    x = np.arange(4)
    for i, (k, c) in enumerate((("G", "#c44e52"), ("S", "#4c72b0"))):
        ax.bar(x + (i - 0.5) * 0.38, table[k] / table[k].sum(), 0.38, color=c,
               label="generations" if k == "G" else "one event at a time")
    ax.set_xticks(x); ax.set_xticklabels(["0", "1", "2", "3+"])
    ax.set_xlabel("gap: how much older the older input is than it had to be (depths)")
    ax.set_ylabel("share of events in finished layers")
    ax.set_title("Grown-world rule: event structure by update order")
    ax.legend(fontsize=8); ax.grid(alpha=0.3, axis="y")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "causal_invariance.png"), dpi=150)


if __name__ == "__main__":
    main()
