"""Independent re-check of the best solutions (recomputes the objective from the CSV
coordinates with mathematical rounding), brute-force local optimum test and plots.
Usage: python3 plot_and_check.py <results_dir> <TSPA.csv> <TSPB.csv>

Writes <inst>_best_steepest.png, <inst>_best_greedy.png (best solutions of the 8 local search
methods of assignment 3), <inst>_best_candidates.png (baseline steepest search and the steepest
search with candidate moves) and check_report.txt (all 20 methods; for the 12 local search methods
also a brute-force check that no move of the neighbourhood improves the solution: every neighbour
is built explicitly and its objective is calculated from scratch. For the candidate moves methods
only the moves that introduce at least one candidate edge are required to be non-improving; the
result of the full check is also reported).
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
cand = [("ls_candidates_5_random", "Candidates k=5, random start", 5),
        ("ls_candidates_10_random", "Candidates k=10, random start", 10),
        ("ls_candidates_15_random", "Candidates k=15, random start", 15),
        ("ls_candidates_20_random", "Candidates k=20, random start", 20)]
all_methods = base + [m for m, _, _ in ls] + [m for m, _, _ in cand]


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


def nearest_lists(D, pts, k):
    """For every node the k other nodes with the smallest d(a, b) + cost(b)."""
    n = len(pts)
    return [set(sorted((b for b in range(n) if b != a), key=lambda b: D[a][b] + pts[b][2])[:k])
            for a in range(n)]


def cycle_edges(sol):
    return {frozenset((sol[i], sol[(i + 1) % len(sol)])) for i in range(len(sol))}


def introduces_candidate(old, new, nn):
    """True if the new cycle contains an edge (u, v) that is not in the old one, where u was
    selected in the old cycle and v is one of the nearest nodes of u."""
    sel = set(old)
    for e in cycle_edges(new) - cycle_edges(old):
        u, v = tuple(e)
        if (u in sel and v in nn[u]) or (v in sel and u in nn[v]):
            return True
    return False


def is_local_optimum(sol, D, pts, edges, nn=None):
    """Brute force: build every neighbour explicitly and calculate its objective from scratch.
    With nn given, only the neighbours that introduce a candidate edge are taken into account."""
    n, K = len(pts), len(sol)
    cur = obj(sol, D, pts)
    sel = set(sol)

    def improves(t):
        return obj(t, D, pts) < cur and (nn is None or introduces_candidate(sol, t, nn))

    for i in range(K):                      # inter-route: exchange selected / not selected
        for x in range(n):
            if x in sel:
                continue
            t = sol[:]
            t[i] = x
            if improves(t):
                return False
    for i in range(K):                      # intra-route
        for j in range(i + 1, K):
            t = sol[:]
            if edges:                       # two-edges exchange: reverse the part between the edges
                t[i + 1:j + 1] = reversed(t[i + 1:j + 1])
            else:                           # two-nodes exchange
                t[i], t[j] = t[j], t[i]
            if improves(t):
                return False
    return True


lines, allok = [], True
for inst, path in files.items():
    pts = load(path)
    D = make_dist(pts)
    n, K = len(pts), (len(pts) + 1) // 2
    edge_of = {m: e for m, _, e in ls}
    k_of = {m: k for m, _, k in cand}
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
        if m in k_of:
            lo = is_local_optimum(sol, D, pts, True, nearest_lists(D, pts, k_of[m]))
            full = is_local_optimum(sol, D, pts, True)
            extra = f" candidate_local_optimum={lo} full_local_optimum={full}"
            match = match and lo
        allok &= match
        lines.append(f"{inst:5s} {m:26s} solver={claimed:7d} length={length:7d} costs={costs:6d} "
                     f"python={length + costs:7d} feasible={ok} match={length + costs == claimed}{extra}")

    # --- plots: best solutions of the local search methods (steepest, greedy and candidates)
    cmax = max(p[2] for p in pts)
    groups = (("steepest", ls[:4], 2, 2, 4.25), ("greedy", ls[4:], 2, 2, 4.25),
              ("candidates", [ls[2]] + [(m, t, True) for m, t, _ in cand], 3, 2, 4.0))
    for kind, group, rows, cols, height in groups:
        fig, axes = plt.subplots(rows, cols, figsize=(7 * cols, height * rows))
        for ax in axes.flat[len(group):]:
            ax.axis("off")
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
