"""Assignment 8: independent check of tsp.cpp results, 12 charts, correlations and the report.
Usage: python3 plot_and_report.py   (run in task8/, after ./tsp TSPA.csv TSPB.csv reference results)
Needs numpy, matplotlib, reportlab.
Writes results/<inst>_<version>_<measure>.png (12 charts), results/correlations.csv and Assignment8_report.pdf.
"""
import csv
import math
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RES, REF = "results", "reference"
INSTS = ["TSPA", "TSPB"]
VERSIONS = ["avg", "best", "ref"]
MEASURES = ["edges", "nodes"]
VNAME = {"avg": "average similarity to all other optima",
         "best": "similarity to the best of the 1000 optima",
         "ref": "similarity to the very good solution (ILS)"}
MNAME = {"edges": "common edges", "nodes": "common selected nodes"}


# ------------------------------------------------------------------ data and independent check
def load_points(path):
    return [tuple(map(int, l.strip().split(";"))) for l in open(path) if l.strip()]


def make_dist(pts):
    return [[int(math.floor(math.hypot(a[0] - b[0], a[1] - b[1]) + 0.5)) for b in pts] for a in pts]


def objective(sol, D, pts):
    return sum(D[sol[i]][sol[(i + 1) % len(sol)]] for i in range(len(sol))) + sum(pts[v][2] for v in sol)


def read_ref(inst):
    lines = open(f"{REF}/{inst}_ils.sol").read().split("\n")
    return int(lines[0]), list(map(int, lines[1].split()))


def incidence(sols, n):
    """Node membership matrix (m x n) and undirected edge matrix (m x n*n, edge {u,v} stored as min*n+max)."""
    M = np.zeros((len(sols), n), dtype=np.float32)
    E = np.zeros((len(sols), n * n), dtype=np.float32)
    for r, s in enumerate(sols):
        K = len(s)
        for i, u in enumerate(s):
            v = s[(i + 1) % K]
            M[r, u] = 1
            E[r, min(u, v) * n + max(u, v)] = 1
    return M, E


DATA, INFO, CHECK = {}, {}, {}
for inst in INSTS:
    pts = load_points(f"{inst}.csv")
    n, K = len(pts), (len(pts) + 1) // 2
    D = make_dist(pts)
    rows = list(csv.DictReader(open(f"{RES}/{inst}_optima.csv"), delimiter=";"))
    sols = [list(map(int, r["nodes"].split())) for r in rows]
    obj = np.array([int(r["objective"]) for r in rows])
    info = dict(l.strip().split("=") for l in open(f"{RES}/{inst}_info.txt") if "=" in l)
    ref_obj, ref = read_ref(inst)
    assert len(sols) == 1000
    assert all(len(s) == K and len(set(s)) == K and min(s) >= 0 and max(s) < n for s in sols), "invalid cycle"
    assert all(objective(s, D, pts) == o for s, o in zip(sols, obj)), "objective mismatch"
    assert len(ref) == K and len(set(ref)) == K and objective(ref, D, pts) == ref_obj, "reference mismatch"
    best = int(np.argmin(obj))
    assert best == int(info["best_index"]) and obj[best] == int(info["best_objective"])
    # all similarities recomputed independently with matrix products
    M, E = incidence(sols, n)
    mr, er = incidence([ref], n)
    cn, ce = M @ M.T, E @ E.T
    sim = {("avg", "nodes"): (cn.sum(1) - K) / (len(sols) - 1), ("avg", "edges"): (ce.sum(1) - K) / (len(sols) - 1),
           ("best", "nodes"): cn[:, best], ("best", "edges"): ce[:, best],
           ("ref", "nodes"): (M @ mr.T)[:, 0], ("ref", "edges"): (E @ er.T)[:, 0]}
    for (v, m), arr in sim.items():
        col = {"avg": "avg", "best": "best", "ref": "ref"}[v] + "_" + m
        cpp = np.array([float(r[col]) for r in rows])
        assert np.abs(cpp - arr).max() < 1e-3, f"{inst} {col} differs from the C++ output"
        assert arr.min() >= 0 and arr.max() <= K
    keep = {"avg": np.ones(len(sols), bool), "best": np.ones(len(sols), bool), "ref": np.ones(len(sols), bool)}
    keep["best"][best] = False
    keep["best"] &= ce[:, best] != K            # optima identical to the best one (none expected)
    keep["ref"] &= (E @ er.T)[:, 0] != K        # optima identical to the reference (none expected)
    DATA[inst] = dict(obj=obj, sim=sim, keep=keep, best=best, K=K, ref_obj=ref_obj,
                      ref_in_opt=int(sum(1 for s in sols if set(s) == set(ref))))
    INFO[inst] = info
    CHECK[inst] = dict(valid=len(sols), keep={v: int(k.sum()) for v, k in keep.items()},
                       avg_range={m: (float(sim[("avg", m)].min()), float(sim[("avg", m)].max())) for m in MEASURES})

# ------------------------------------------------------------------ charts and correlations
CORR = {}
for inst in INSTS:
    d = DATA[inst]
    for v in VERSIONS:
        for m in MEASURES:
            k = d["keep"][v]
            x, y = d["obj"][k], d["sim"][(v, m)][k] / d["K"] * 100     # percent of the K edges / nodes
            r = float(np.corrcoef(x, y)[0, 1])
            CORR[(inst, v, m)] = (r, int(k.sum()))
            a, b = np.polyfit(x, y, 1)
            fig, ax = plt.subplots(figsize=(6.2, 4.4), dpi=130)
            ax.scatter(x, y, s=7, alpha=0.55, color="#1f77b4", linewidths=0)
            xs = np.array([x.min(), x.max()])
            ax.plot(xs, a * xs + b, color="#d62728", lw=1.6, label="linear trend")
            ax.set_xlabel("objective of the local optimum")
            ax.set_ylabel(("average " if v == "avg" else "") + f"similarity, {MNAME[m]} [%]")
            ax.set_title(f"{inst}, {VNAME[v]}\n{MNAME[m]}, r = {r:.3f}, {int(k.sum())} points", fontsize=9.5)
            ax.grid(alpha=0.25)
            ax.legend(loc="best", fontsize=8)
            fig.tight_layout()
            fig.savefig(f"{RES}/{inst}_{v}_{m}.png")
            plt.close(fig)
with open(f"{RES}/correlations.csv", "w") as f:
    f.write("instance;version;measure;points;pearson_r\n")
    for (inst, v, m), (r, c) in CORR.items():
        f.write(f"{inst};{v};{m};{c};{r:.4f}\n")

print("independent check passed")
for inst in INSTS:
    d = DATA[inst]
    print(inst, "best", d["obj"].min(), "ref", d["ref_obj"], "points", CHECK[inst]["keep"], "avg range", CHECK[inst]["avg_range"])
for key, (r, c) in CORR.items():
    print(key, f"r={r:.3f}", c)

# ------------------------------------------------------------------ report
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import cm
from reportlab.platypus import (Image, KeepTogether, PageBreak, Paragraph, Preformatted, SimpleDocTemplate,
                                Spacer, Table, TableStyle)

OUT = "Assignment8_report.pdf"
TITLE = "Assignment 8: Global convexity tests"
body = ParagraphStyle("body", fontName="Helvetica", fontSize=10.5, leading=15, spaceAfter=6)
h0 = ParagraphStyle("h0", fontName="Helvetica-Bold", fontSize=22, leading=27, spaceAfter=12)
h1 = ParagraphStyle("h1", fontName="Helvetica-Bold", fontSize=16, leading=20, spaceBefore=10, spaceAfter=8)
h2 = ParagraphStyle("h2", fontName="Helvetica-Bold", fontSize=12.5, leading=16, spaceBefore=6, spaceAfter=6)
cap = ParagraphStyle("cap", fontName="Helvetica-Oblique", fontSize=10.5, leading=14, spaceBefore=4, spaceAfter=4)
note = ParagraphStyle("note", fontName="Helvetica", fontSize=8.5, leading=11, spaceBefore=3, spaceAfter=8)
figcap = ParagraphStyle("figcap", parent=note, alignment=TA_CENTER)
cell = ParagraphStyle("cell", fontName="Helvetica", fontSize=8.5, leading=11)
cellb = ParagraphStyle("cellb", parent=cell, fontName="Helvetica-Bold")
code = ParagraphStyle("code", fontName="Courier", fontSize=7.5, leading=9.6, spaceBefore=2, spaceAfter=6)
HEAD, GRID, SHADE = colors.HexColor("#eeeeee"), colors.HexColor("#c8c8c8"), colors.HexColor("#dce6f2")

story = []
P = lambda t, s=body: story.append(Paragraph(t, s))
C = lambda t: story.append(Preformatted(t.strip("\n"), code))


def table(rows, widths, shaded=(), bold=(), caption=None, notes=None):
    data = [[Paragraph(str(c), cellb if r == 0 or (r, j) in bold else cell) for j, c in enumerate(row)]
            for r, row in enumerate(rows)]
    t = Table(data, colWidths=[w * cm for w in widths], repeatRows=1)
    st = [("GRID", (0, 0), (-1, -1), 0.5, GRID), ("BACKGROUND", (0, 0), (-1, 0), HEAD),
          ("VALIGN", (0, 0), (-1, -1), "MIDDLE"), ("TOPPADDING", (0, 0), (-1, -1), 3),
          ("BOTTOMPADDING", (0, 0), (-1, -1), 3)]
    st += [("BACKGROUND", (0, r), (-1, r), SHADE) for r in shaded]
    t.setStyle(TableStyle(st))
    story.append(KeepTogether(([Paragraph(caption, cap)] if caption else []) + [t]))
    story.append(Paragraph(notes, note) if notes else Spacer(1, 6))


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("Helvetica", 9)
    canvas.drawCentredString(A4[0] / 2, 1.2 * cm, str(doc.page))
    canvas.restoreState()


fi = lambda x: f"{int(round(float(x))):,}"
f1 = lambda x: f"{float(x):,.1f}"
gap = lambda a, b: (a - b) / b * 100
I = {i: {k: float(v) for k, v in INFO[i].items()} for i in INSTS}
SHORT = {"avg": "average to all other optima", "best": "to the best of the 1000", "ref": "to the ILS solution"}
r_ = lambda i, v, m: CORR[(i, v, m)][0]
mean_sim = {(i, v, m): float(DATA[i]["sim"][(v, m)][DATA[i]["keep"][v]].mean() / DATA[i]["K"] * 100)
            for i in INSTS for v in VERSIONS for m in MEASURES}

P(TITLE, h0)
P("Author: Jakub Górniak 160326, Jakub Laskowski 160287")

P("1. Problem description", h1)
P("We are given three columns of integers with a row for each node: the x and y coordinates and the node cost. We "
  "select exactly 50% of the nodes (rounded up) and form a Hamiltonian cycle through them. The objective is the "
  "length of the cycle plus the sum of the costs of the selected nodes, and it is minimized. Distances are Euclidean, "
  "rounded mathematically to integers, and computed once into a distance matrix. Both instances (TSPA and TSPB) have "
  "N = 200 nodes, so K = 100 nodes are selected.")
P("The task of this assignment is a global convexity test (fitness-distance correlation). We generate 1000 local optima "
  "of the greedy local search started from random solutions. For every optimum we compute its similarity to a very "
  "good solution, or its average similarity to all other optima, and we check the correlation between the objective "
  "and the similarity. If good local optima are more similar to other solutions than bad ones, the instance has a "
  "'big valley' structure and methods that use good solutions to build new ones (like ILS) are justified.")

P("2. Method", h1)
P("2.1 Local optima", h2)
P("A local optimum is obtained from a random solution (random subset of K nodes in random order, std::shuffle) by the "
  "greedy local search of assignment 3 (ls_greedy_edges_random): the neighbourhood is the exchange of a selected node "
  "with a not selected one (inter-route) plus the exchange of two edges inside the cycle (intra-route). All moves of "
  "both kinds are browsed in one random order, and the first improving move is applied. The search stops when no move "
  "improves the objective. Optimum number r (r = 0..999) uses mt19937 with the seed 8000 + r for its starting solution "
  "and for the order of the moves, so all results are reproducible.")
C("""
function greedyLS(s):                       // s[0..K-1] = cycle, U = not selected nodes
  loop:
      browse all moves in a random order:
          inter(i, x): replace s[i] by x in U
              delta = D[s[i-1]][x] + D[x][s[i+1]] - D[s[i-1]][s[i]] - D[s[i]][s[i+1]] + c[x] - c[s[i]]
          edges(i, j): replace (s[i], s[i+1]), (s[j], s[j+1]) by (s[i], s[j]), (s[i+1], s[j+1]); reverse s[i+1..j]
              delta = D[s[i]][s[j]] + D[s[i+1]][s[j+1]] - D[s[i]][s[i+1]] - D[s[j]][s[j+1]]
          if delta < 0: apply the move, continue the outer loop
      return s                               // no improving move: local optimum
""")
P("2.2 Similarity measures", h2)
P("Two solutions are compared in two ways, each one separately. Common edges is the number of undirected edges "
  "{u, v} present in both cycles (the direction and the starting point of the cycle do not matter). Common nodes is "
  "the number of nodes selected in both solutions. Both are between 0 and K = 100, so we show them as a percentage of "
  "K. Both are computed in O(K) with the table of selected nodes and the two cycle neighbours of every node.")
C("""
function commonEdges(a, b): count of i in 0..K-1 such that a[i+1] is a cycle neighbour of a[i] in b
function commonNodes(a, b): count of nodes in a that are selected in b
""")
P("2.3 Three versions and the exclusion rule", h2)
P("For every optimum x of the 1000 we compute three similarity values (separately for edges and for nodes):")
C("""
avg(x)  = (1 / 999) * sum over all other optima y != x of sim(x, y)
best(x) = sim(x, B),    B = the best of the 1000 optima (lowest objective)
ref(x)  = sim(x, G),    G = a very good solution from the best method so far (ILS)
""")
P("Charts show the objective of x on the x axis and the similarity on the y axis. In the version with the best "
  "optimum B, the point of B itself is removed (its similarity would be 100%), together with any other optimum "
  "identical to B (the same set of edges). In the version with G, optima identical to G would be removed in the same "
  "way. In our runs there were no such optima, so the charts have 999 points for B and 1000 points for the other "
  "two versions. Every chart has the least squares linear trend line, and the Pearson correlation coefficient r "
  "of the plotted points is given in its title. The average version uses all 1000 optima, each compared with the "
  "other 999.")
P("2.4 Reference solutions of ILS", h2)
P("G is the best solution of ILS (assignments 6 and 7). For TSPA we took the solution with the objective 71,484 from "
  "section 5 of the report of assignment 7 (the node list was extracted from the PDF). For TSPB we took the best ILS "
  "solution of assignment 6 (objective 48,149, file task6/results/TSPB_ils.sol). The program recomputes the objective of "
  "both lists from the instance and checks that they are valid cycles of K different nodes. Both objectives matched "
  f"the stated values ({fi(I['TSPA']['reference_objective'])} and {fi(I['TSPB']['reference_objective'])}). They are in "
  "the folder reference/.")
P("2.5 Checks", h2)
P("The C++ program checks that every optimum is a valid cycle of K different nodes and, with a full scan of the "
  "neighbourhood in which every neighbour is built explicitly and evaluated from scratch, that it is a local optimum "
  "(all 2,000 optima passed). The Python script plot_and_report.py recomputes the objective of all optima and all "
  "six similarity values for every optimum independently from the node lists (with 0/1 incidence matrices of nodes "
  "and edges), and compares them with the output of the C++ program. All values are the same, and every average "
  "similarity is between 0 and 100%.")

story.append(PageBreak())
P("3. Results", h1)
rows = [["Instance", "Best of 1000", "Average", "Worst", "ILS solution G", "Best vs G", "Moves per LS", "Time of 1000 LS [ms]"]]
for i in INSTS:
    x = I[i]
    rows.append([i, fi(x["best_objective"]), f1(x["avg_objective"]), fi(x["worst_objective"]),
                 fi(x["reference_objective"]), f"+{gap(x['best_objective'], x['reference_objective']):.1f}%",
                 f1(x["avg_moves_per_local_search"]), fi(x["ls_time_ms"])])
table(rows, [1.9, 2.0, 2.0, 1.7, 2.3, 1.8, 2.2, 3.1],
      caption="Table 1. The 1000 local optima of the greedy local search.",
      notes="Best vs G: how much worse than the ILS solution the best of the 1000 optima is. No optimum is identical to "
            "the best one or to G. The times were measured with std::chrono on an Intel Core i5-11500H, WSL2, g++ -O2.")
best_r = {m: {i: {v: r_(i, v, m) for v in VERSIONS} for i in INSTS} for m in MEASURES}
rows = [["Instance", "Similarity", "Points", "r, common edges", "r, common nodes"]]
for i in INSTS:
    for v in VERSIONS:
        rows.append([i, "Average to all other optima" if v == "avg" else "To the best of the 1000" if v == "best" else "To the ILS solution",
                     CORR[(i, v, "edges")][1], f"{r_(i, v, 'edges'):.3f}", f"{r_(i, v, 'nodes'):.3f}"])
table(rows, [2.0, 6.0, 1.7, 3.3, 3.3], shaded=[1, 2, 3],
      caption="Table 2. Pearson correlation coefficient between the objective and the similarity (12 charts).",
      notes="Objective is minimized, so a negative r means that better optima (lower objective) are more similar.")
rows = [["Instance", "Similarity", "Mean, common edges [%]", "Mean, common nodes [%]"]]
for i in INSTS:
    for v in VERSIONS:
        rows.append([i, "Average to all other optima" if v == "avg" else "To the best of the 1000" if v == "best" else "To the ILS solution",
                     f1(mean_sim[(i, v, "edges")]), f1(mean_sim[(i, v, "nodes")])])
table(rows, [2.0, 6.0, 4.2, 4.2],
      caption="Table 3. Mean similarity of the plotted points, in percent of K = 100.")

story.append(PageBreak())
P("4. Charts", h1)
P("Every chart shows one point per local optimum (objective on the x axis, similarity on the y axis, in percent of K), "
  "the linear trend line and r in its title. Left column: common edges. Right column: common selected nodes.")
fig = 0
for i in INSTS:
    for v in VERSIONS:
        cells = []
        for m in MEASURES:
            fig += 1
            img = Image(f"{RES}/{i}_{v}_{m}.png")
            img.drawHeight, img.drawWidth = img.drawHeight * 8.3 * cm / img.drawWidth, 8.3 * cm
            cells.append([img, Paragraph(f"Figure {fig}. {i}, {MNAME[m]}, similarity {SHORT[v]}. "
                                         f"r = {r_(i, v, m):.3f}.", figcap)])
        t = Table([cells], colWidths=[8.5 * cm, 8.5 * cm])
        t.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "TOP"), ("LEFTPADDING", (0, 0), (-1, -1), 0),
                               ("RIGHTPADDING", (0, 0), (-1, -1), 0)]))
        story.append(t)
        if fig % 6 == 0 and fig < 12:
            story.append(PageBreak())
assert fig == 12

story.append(PageBreak())
P("5. Conclusions", h1)
allr = [r for r, _ in CORR.values()]
P(f"All 12 correlation coefficients are negative, from {min(allr):.3f} to {max(allr):.3f}. Better local optima (lower "
  "objective) are on average more similar to the other optima and to the good solutions, both in edges and in "
  "selected nodes. This is the global convexity (big valley) tendency. It is moderate, not strong: the coefficients "
  f"are between {min(abs(r) for r in allr):.2f} and {max(abs(r) for r in allr):.2f} in absolute value, so the "
  f"objective explains at most {max(r * r for r in allr) * 100:.0f}% of the variance of the similarity (r squared). "
  "The charts are wide clouds with a clear slope, not thin bands.")
weak_best = sum(1 for i in INSTS for m in MEASURES if abs(r_(i, "best", m)) == min(abs(r_(i, v, m)) for v in VERSIONS))
P(f"Versions. For common edges the strongest correlation is with the average similarity to all other optima "
  f"({r_('TSPA', 'avg', 'edges'):.3f} on TSPA, {r_('TSPB', 'avg', 'edges'):.3f} on TSPB), then with the ILS solution "
  f"({r_('TSPA', 'ref', 'edges'):.3f}, {r_('TSPB', 'ref', 'edges'):.3f}), and the weakest is with the best of the 1000 "
  f"optima ({r_('TSPA', 'best', 'edges'):.3f}, {r_('TSPB', 'best', 'edges'):.3f}). For common nodes the ILS solution "
  f"is the strongest ({r_('TSPA', 'ref', 'nodes'):.3f}, {r_('TSPB', 'ref', 'nodes'):.3f}). The version with the best "
  f"of the 1000 optima is the weakest in {weak_best} of the 4 combinations of an instance and a measure "
  f"(the exception is nodes on TSPA, where the average version is the weakest: {r_('TSPA', 'avg', 'nodes'):.3f}). "
  f"We think the reason is that the best of 1000 is itself only a random local optimum, "
  f"{gap(I['TSPA']['best_objective'], I['TSPA']['reference_objective']):.1f}% (TSPA) and "
  f"{gap(I['TSPB']['best_objective'], I['TSPB']['reference_objective']):.1f}% (TSPB) worse than the ILS solution. "
  "Its own differences from the true good region add noise to every point, while the ILS solution is much closer to "
  "the bottom of the valley and the average uses 999 reference solutions, so noise of single solutions cancels.")
P(f"Measures. For the average version common edges is clearly stronger (|r| {abs(r_('TSPA', 'avg', 'edges')):.2f} on TSPA \
and {abs(r_('TSPB', 'avg', 'edges')):.2f} on TSPB against {abs(r_('TSPA', 'avg', 'nodes')):.2f} and \
{abs(r_('TSPB', 'avg', 'nodes')):.2f} for nodes). For the ILS solution common nodes is stronger \
({abs(r_('TSPA', 'ref', 'nodes')):.2f} and {abs(r_('TSPB', 'ref', 'nodes')):.2f} against \
{abs(r_('TSPA', 'ref', 'edges')):.2f} and {abs(r_('TSPB', 'ref', 'edges')):.2f} for edges). For the best of the 1000 \
optima the two measures are similar and their order differs between the instances (nodes is stronger on TSPA, edges \
on TSPB). The strongest coefficient of all is nodes against the ILS solution on TSPB \
({r_('TSPB', 'ref', 'nodes'):.3f}). The node similarity is high for all optima (the average similarity to the other \
optima is {DATA['TSPA']['sim'][('avg', 'nodes')].min():.0f} - {DATA['TSPA']['sim'][('avg', 'nodes')].max():.0f}% on TSPA), \
while the edge similarity is lower and spread more widely \
({DATA['TSPA']['sim'][('avg', 'edges')].min():.0f} - {DATA['TSPA']['sim'][('avg', 'edges')].max():.0f}% on TSPA). \
The values on TSPB are {DATA['TSPB']['sim'][('avg', 'nodes')].min():.0f} - {DATA['TSPB']['sim'][('avg', 'nodes')].max():.0f}% \
(nodes) and {DATA['TSPB']['sim'][('avg', 'edges')].min():.0f} - {DATA['TSPB']['sim'][('avg', 'edges')].max():.0f}% (edges).")
stronger_b = sum(1 for v in VERSIONS for m in MEASURES if abs(r_("TSPB", v, m)) > abs(r_("TSPA", v, m)))
maxdiff = max(abs(r_("TSPB", v, m) - r_("TSPA", v, m)) for v in VERSIONS for m in MEASURES)
P(f"TSPA and TSPB. The two instances give very similar results. In {stronger_b} of the 6 combinations of version and \
measure |r| is larger on TSPB, in the other {6 - stronger_b} it is larger on TSPA, and the largest difference between \
the instances is {maxdiff:.3f}. The ranking of the versions is the same for edges on both instances. The difference \
between them is smaller than the differences between versions and measures, so we do not see a real difference in \
global convexity between TSPA and TSPB. The best of the 1000 optima is further from the ILS solution on TSPB \
(+{gap(I['TSPB']['best_objective'], I['TSPB']['reference_objective']):.1f}%) than on TSPA \
(+{gap(I['TSPA']['best_objective'], I['TSPA']['reference_objective']):.1f}%), which is in line with the larger \
improvement of ILS over the other methods on TSPB in report 6.")
P("Meaning. A negative correlation of moderate size supports the use of methods that start from good solutions, such \
as ILS (assignments 6 and 7): good local optima share more edges and nodes with other optima than bad ones. It also \
shows that the structure is not a perfect single valley, since the clouds in the charts are wide.")

P("6. Limits", h1)
P(f"Each instance has one sample of 1000 local optima from one set of seeds, and there are only two instances, so the \
coefficients are estimates and we did not test their confidence. Pearson r measures only the linear relation, and the \
similarity is bounded, so the trend line is a rough description. The local optima come from random starts of one local \
search; they are mostly much worse than the ILS solution (the best of them is +{gap(I['TSPA']['best_objective'], I['TSPA']['reference_objective']):.1f}% and +{gap(I['TSPB']['best_objective'], I['TSPB']['reference_objective']):.1f}% worse), so the charts describe \
the area of ordinary local optima and not the area near the best known solutions. The ILS solutions are the best \
we have, but they are not proved to be optimal, and G is a single solution, so the version with G depends on it. The \
version with the best of the 1000 optima depends on the sample. Common edges and common nodes are two simple measures: \
the node measure ignores the order of the cycle, and the edge measure ignores the nodes that are not selected.")

P("7. Source code", h1)
P("https://github.com/Laskya/Evolutionary-Computation-PUT/tree/main/task8")

doc = SimpleDocTemplate(OUT, pagesize=A4, leftMargin=2.1 * cm, rightMargin=2.1 * cm, topMargin=2.0 * cm,
                        bottomMargin=2.2 * cm, title=TITLE, author="Jakub Gorniak, Jakub Laskowski")
doc.build(story, onFirstPage=footer, onLaterPages=footer)
print("written", OUT)
