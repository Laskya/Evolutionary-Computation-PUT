"""Independent re-check of the best solutions (recomputes the objective from the CSV
coordinates with mathematical rounding), brute-force local optimum test and plots.
Usage: python3 plot_and_check.py <results_dir> <TSPA.csv> <TSPB.csv>

Writes <inst>_best.png (best solutions of the best construction heuristic, of the steepest
local search from the greedy start, of MSLS and of ILS) and check_report.txt. For the local
search methods (including MSLS and ILS) it also checks by brute force that no move of the
neighbourhood (inter-route node exchange + two edges exchange) improves the solution: every
neighbour is built explicitly and its objective is calculated from scratch.
"""
import math
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

res, files = sys.argv[1], {"TSPA": sys.argv[2], "TSPB": sys.argv[3]}
methods = [("greedy_cycle_weighted", "Greedy cycle, weighted", False),
           ("nn_any_weighted", "NN any, weighted", False),
           ("ls_random", "Steepest + LM, random start", True),
           ("ls_greedy", "Steepest + LM, greedy start", True),
           ("msls", "MSLS", True),
           ("ils", "ILS", True)]
best_constr = {"TSPA": "greedy_cycle_weighted", "TSPB": "nn_any_weighted"}


def load(path):
    return [tuple(map(int, l.strip().split(";"))) for l in open(path) if l.strip()]


def make_dist(pts):
    return [[int(math.floor(math.hypot(a[0] - b[0], a[1] - b[1]) + 0.5)) for b in pts] for a in pts]


def obj(sol, D, pts):
    return sum(D[sol[i]][sol[(i + 1) % len(sol)]] for i in range(len(sol))) + sum(pts[v][2] for v in sol)


def read_sol(inst, m):
    lines = open(f"{res}/{inst}_{m}.sol").read().split("\n")
    return int(lines[0]), list(map(int, lines[1].split()))


def is_local_optimum(sol, D, pts):
    n, K = len(pts), len(sol)
    cur = obj(sol, D, pts)
    sel = set(sol)
    for i in range(K):                      # inter-route: exchange selected / not selected
        for x in range(n):
            if x not in sel:
                t = sol[:]
                t[i] = x
                if obj(t, D, pts) < cur:
                    return False
    for i in range(K):                      # two edges exchange: reverse the part between the edges
        for j in range(i + 1, K):
            t = sol[:]
            t[i + 1:j + 1] = reversed(t[i + 1:j + 1])
            if obj(t, D, pts) < cur:
                return False
    return True


lines, allok = [], True
for inst, path in files.items():
    pts = load(path)
    D = make_dist(pts)
    n, K = len(pts), (len(pts) + 1) // 2
    for m, _, ls in methods:
        claimed, sol = read_sol(inst, m)
        ok = len(sol) == K and len(set(sol)) == K and all(0 <= v < n for v in sol)
        length = sum(D[sol[i]][sol[(i + 1) % K]] for i in range(K))
        costs = sum(pts[v][2] for v in sol)
        match = ok and length + costs == claimed
        extra = ""
        if ls:
            lo = is_local_optimum(sol, D, pts)
            extra = f" local_optimum={lo}"
            match = match and lo
        allok &= match
        lines.append(f"{inst:5s} {m:22s} solver={claimed:7d} length={length:7d} costs={costs:6d} "
                     f"python={length + costs:7d} feasible={ok} match={length + costs == claimed}{extra}")

    # --- plot: best construction, best LS (greedy start), MSLS and ILS
    cmax = max(p[2] for p in pts)
    title = {m: t for m, t, _ in methods}
    group = [best_constr[inst], "ls_greedy", "msls", "ils"]
    fig, axes = plt.subplots(2, 2, figsize=(14, 6.4))
    for ax, m in zip(axes.flat, group):
        claimed, sol = read_sol(inst, m)
        xs = [pts[v][0] for v in sol] + [pts[sol[0]][0]]
        ys = [pts[v][1] for v in sol] + [pts[sol[0]][1]]
        ax.plot(xs, ys, "-", color="#444", lw=0.8, zorder=1)
        sel = set(sol)
        un = [i for i in range(n) if i not in sel]
        ax.scatter([pts[i][0] for i in un], [pts[i][1] for i in un], s=[10 + 40 * pts[i][2] / cmax for i in un],
                   c=[pts[i][2] for i in un], cmap="viridis_r", vmin=0, vmax=cmax, marker="x", linewidths=1.0, zorder=2)
        sc = ax.scatter([pts[v][0] for v in sol], [pts[v][1] for v in sol],
                        s=[12 + 60 * pts[v][2] / cmax for v in sol], c=[pts[v][2] for v in sol],
                        cmap="viridis_r", vmin=0, vmax=cmax, edgecolors="black", linewidths=0.4, zorder=3)
        ax.set_title(f"{inst} - {title[m]}: {claimed:,}", fontsize=11)
        ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([])
    fig.colorbar(sc, ax=axes.ravel().tolist(), label="node cost (colour and size)", shrink=0.8)
    fig.legend(handles=[Line2D([], [], marker="o", color="black", ls="", label="Selected"),
                        Line2D([], [], marker="x", color="black", ls="", label="Not selected")],
               loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.45, 1.0))
    fig.savefig(f"{res}/{inst}_best.png", dpi=110, bbox_inches="tight")
    plt.close(fig)

open(f"{res}/check_report.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
print("ALL OK" if allok else "PROBLEM")
sys.exit(0 if allok else 1)
