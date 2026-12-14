"""Independent re-check of the best solutions (recomputes the objective from the CSV
coordinates with mathematical rounding), brute-force local optimum test and plots.
Usage: python3 plot_and_check.py <results_dir> <TSPA.csv> <TSPB.csv>

Writes <inst>_best.png (best solutions of the 8 local search methods) and check_report.txt
(all 16 methods; for the 8 local search methods also a brute-force check that no move of
the neighbourhood improves the solution: every neighbour is built explicitly and its
objective is calculated from scratch).
"""
import math
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

res, files = sys.argv[1], {"TSPA": sys.argv[2], "TSPB": sys.argv[3]}
base = ["random", "nn_end", "nn_any", "greedy_cycle", "nn_any_regret", "nn_any_weighted",
        "greedy_cycle_regret", "greedy_cycle_weighted"]
ls = [("ls_steepest_nodes_random", "Steepest, nodes, random start", False),
      ("ls_steepest_nodes_greedy", "Steepest, nodes, greedy start", False),
      ("ls_steepest_edges_random", "Steepest, edges, random start", True),
      ("ls_steepest_edges_greedy", "Steepest, edges, greedy start", True),
      ("ls_greedy_nodes_random", "Greedy, nodes, random start", False),
      ("ls_greedy_nodes_greedy", "Greedy, nodes, greedy start", False),
      ("ls_greedy_edges_random", "Greedy, edges, random start", True),
      ("ls_greedy_edges_greedy", "Greedy, edges, greedy start", True)]
all_methods = base + [m for m, _, _ in ls]


def load(path):
    return [tuple(map(int, l.strip().split(";"))) for l in open(path) if l.strip()]


def make_dist(pts):
    n = len(pts)
    return [[int(math.floor(math.hypot(a[0] - b[0], a[1] - b[1]) + 0.5)) for b in pts] for a in pts]


def obj(sol, D, pts):
    return sum(D[sol[i]][sol[(i + 1) % len(sol)]] for i in range(len(sol))) + sum(pts[v][2] for v in sol)


def read_sol(inst, m):
    lines = open(f"{res}/{inst}_{m}.sol").read().split("\n")
    return int(lines[0]), list(map(int, lines[1].split()))


def is_local_optimum(sol, D, pts, edges):
    """Brute force: build every neighbour explicitly and calculate its objective from scratch."""
    n, K = len(pts), len(sol)
    cur = obj(sol, D, pts)
    sel = set(sol)
    for i in range(K):                      # inter-route: exchange selected / not selected
        for x in range(n):
            if x in sel:
                continue
            t = sol[:]
            t[i] = x
            if obj(t, D, pts) < cur:
                return False
    for i in range(K):                      # intra-route
        for j in range(i + 1, K):
            t = sol[:]
            if edges:                       # two-edges exchange: reverse the part between the edges
                t[i + 1:j + 1] = reversed(t[i + 1:j + 1])
            else:                           # two-nodes exchange
                t[i], t[j] = t[j], t[i]
            if obj(t, D, pts) < cur:
                return False
    return True


lines, allok = [], True
for inst, path in files.items():
    pts = load(path)
    D = make_dist(pts)
    n, K = len(pts), (len(pts) + 1) // 2
    edge_of = {m: e for m, _, e in ls}
    for m in all_methods:
        claimed, sol = read_sol(inst, m)
        ok = len(sol) == K and len(set(sol)) == K and all(0 <= v < n for v in sol)
        length = sum(D[sol[i]][sol[(i + 1) % K]] for i in range(K))
        costs = sum(pts[v][2] for v in sol)
        match = ok and length + costs == claimed
        extra = ""
        if m in edge_of:
            lo = is_local_optimum(sol, D, pts, edge_of[m])
            extra = f" local_optimum={lo}"
            match = match and lo
        allok &= match
        lines.append(f"{inst:5s} {m:26s} solver={claimed:7d} length={length:7d} costs={costs:6d} "
                     f"python={length + costs:7d} feasible={ok} match={length + costs == claimed}{extra}")

    # --- plots: best solutions of the 8 local search methods (steepest and greedy separately)
    cmax = max(p[2] for p in pts)
    for kind, group in (("steepest", ls[:4]), ("greedy", ls[4:])):
        fig, axes = plt.subplots(2, 2, figsize=(14, 8.5))
        for ax, (m, title, _) in zip(axes.flat, group):
            claimed, sol = read_sol(inst, m)
            xs = [pts[v][0] for v in sol] + [pts[sol[0]][0]]
            ys = [pts[v][1] for v in sol] + [pts[sol[0]][1]]
            ax.plot(xs, ys, "-", color="#444", lw=0.8, zorder=1)
            sel = set(sol)
            ax.scatter([p[0] for i, p in enumerate(pts) if i not in sel],
                       [p[1] for i, p in enumerate(pts) if i not in sel], s=8, c="#bbbbbb", marker="x", zorder=2)
            sc = ax.scatter([pts[v][0] for v in sol], [pts[v][1] for v in sol],
                            s=[12 + 60 * pts[v][2] / cmax for v in sol], c=[pts[v][2] for v in sol],
                            cmap="viridis_r", vmin=0, vmax=cmax, edgecolors="black", linewidths=0.4, zorder=3)
            ax.set_title(f"{inst} - {title}: {claimed}", fontsize=11)
            ax.set_aspect("equal")
            ax.set_xticks([]); ax.set_yticks([])
        fig.colorbar(sc, ax=axes.ravel().tolist(), label="node cost (colour and size)", shrink=0.8)
        fig.savefig(f"{res}/{inst}_best_{kind}.png", dpi=110, bbox_inches="tight")
        plt.close(fig)

open(f"{res}/check_report.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
print("ALL OK" if allok else "PROBLEM")
sys.exit(0 if allok else 1)
