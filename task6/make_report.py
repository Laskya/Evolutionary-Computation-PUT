"""Builds Assignment6_report.pdf from the results of tsp.cpp and plot_and_check.py.
Usage: python3 make_report.py   (run in task6/, after ./tsp and plot_and_check.py)
Needs reportlab.
"""
import csv
import re
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import cm
from reportlab.platypus import (Image, KeepTogether, PageBreak, Paragraph, Preformatted, SimpleDocTemplate,
                                Spacer, Table, TableStyle)

RES = "results"
OUT = "Assignment6_report.pdf"
TITLE = "Assignment 6: Multiple start local search (MSLS) and iterated local search (ILS)"

# ------------------------------------------------------------------ styles (as in report 5)
body = ParagraphStyle("body", fontName="Helvetica", fontSize=10.5, leading=15, spaceAfter=6)
h0 = ParagraphStyle("h0", fontName="Helvetica-Bold", fontSize=22, leading=27, spaceAfter=12)
h1 = ParagraphStyle("h1", fontName="Helvetica-Bold", fontSize=16, leading=20, spaceBefore=10, spaceAfter=8)
h2 = ParagraphStyle("h2", fontName="Helvetica-Bold", fontSize=12.5, leading=16, spaceBefore=6, spaceAfter=6)
cap = ParagraphStyle("cap", fontName="Helvetica-Oblique", fontSize=10.5, leading=14, spaceBefore=4, spaceAfter=4)
note = ParagraphStyle("note", fontName="Helvetica", fontSize=8.5, leading=11, spaceBefore=3, spaceAfter=8)
figcap = ParagraphStyle("figcap", parent=note, alignment=TA_CENTER)
cell = ParagraphStyle("cell", fontName="Helvetica", fontSize=8, leading=10)
cellb = ParagraphStyle("cellb", parent=cell, fontName="Helvetica-Bold")
code = ParagraphStyle("code", fontName="Courier", fontSize=7.5, leading=9.6, spaceBefore=2, spaceAfter=6)
nodes = ParagraphStyle("nodes", fontName="Helvetica", fontSize=9, leading=12.5, spaceAfter=8)
SHADE = colors.HexColor("#dce6f2")
HEAD = colors.HexColor("#eeeeee")
GRID = colors.HexColor("#c8c8c8")

story = []
P = lambda t, s=body: story.append(Paragraph(t, s))
C = lambda t: story.append(Preformatted(t.strip("\n"), code))


def table(rows, widths, shaded=(), bold=(), caption=None, notes=None, heads=()):
    """rows[0] is the header; shaded: indices of shaded rows; bold: (row, col) cells in bold."""
    data = []
    for r, row in enumerate(rows):
        data.append([Paragraph(str(c), cellb if r == 0 or (r, j) in bold else cell) for j, c in enumerate(row)])
    t = Table(data, colWidths=[w * cm for w in widths], repeatRows=1)
    st = [("GRID", (0, 0), (-1, -1), 0.5, GRID), ("BACKGROUND", (0, 0), (-1, 0), HEAD),
          ("VALIGN", (0, 0), (-1, -1), "MIDDLE"), ("TOPPADDING", (0, 0), (-1, -1), 3),
          ("BOTTOMPADDING", (0, 0), (-1, -1), 3)]
    for r in shaded:
        st.append(("BACKGROUND", (0, r), (-1, r), SHADE))
    for r in heads:
        data[r][0] = Paragraph(rows[r][0], cellb)
        st += [("SPAN", (0, r), (-1, r)), ("BACKGROUND", (0, r), (-1, r), colors.HexColor("#f6f6f6"))]
    t.setStyle(TableStyle(st))
    items = ([Paragraph(caption, cap)] if caption else []) + [t]
    story.append(KeepTogether(items))
    if notes:
        story.append(Paragraph(notes, note))
    else:
        story.append(Spacer(1, 6))


def fi(x):
    return f"{int(round(float(x))):,}"


def f1(x):
    return f"{float(x):,.1f}"


def f3(x):
    return f"{float(x):,.3f}"


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("Helvetica", 9)
    canvas.drawCentredString(A4[0] / 2, 1.2 * cm, str(doc.page))
    canvas.restoreState()


# ------------------------------------------------------------------ data
S = {(r["inst"], r["method"]): r for r in csv.DictReader(open(f"{RES}/summary.csv"))}
RUNS = list(csv.DictReader(open(f"{RES}/runs.csv")))
INSTS = ["TSPA", "TSPB"]
NAMES = {"greedy_cycle_weighted": "Greedy cycle, weighted (assignment 2)",
         "nn_any_weighted": "NN any, weighted (assignment 2)",
         "ls_random": "Steepest + LM, random start (assignment 5)",
         "ls_greedy": "Steepest + LM, greedy start",
         "msls": "MSLS (400 x steepest + LM)",
         "ils": "ILS (steepest + LM, perturbation 2.3)"}
ORDER = ["greedy_cycle_weighted", "nn_any_weighted", "ls_random", "ls_greedy", "msls", "ils"]


def per_run(inst, m, key):
    return [float(r[key]) for r in RUNS if r["inst"] == inst and r["method"] == m]


def sol(inst, m):
    lines = open(f"{RES}/{inst}_{m}.sol").read().split("\n")
    return int(lines[0]), lines[1].split()


TL = {i: float(S[(i, "msls")]["avg_ms"]) for i in INSTS}
A = {(i, m): float(S[(i, m)]["avg_obj"]) for i in INSTS for m in ORDER}
MN = {(i, m): int(S[(i, m)]["min_obj"]) for i in INSTS for m in ORDER}
MX = {(i, m): int(S[(i, m)]["max_obj"]) for i in INSTS for m in ORDER}
LS = {i: float(S[(i, "ils")]["avg_ls"]) for i in INSTS}
ms_per_ls = {(i, m): sum(per_run(i, m, "ms")) / sum(per_run(i, m, "ls_runs")) for i in INSTS for m in ("msls", "ils")}
mv_per_ls = {(i, m): sum(per_run(i, m, "moves")) / sum(per_run(i, m, "ls_runs")) for i in INSTS for m in ("msls", "ils")}
acc = {i: per_run(i, "ils", "accepted") for i in INSTS}
imp = {i: per_run(i, "ils", "improved") for i in INSTS}
pct = lambda a, b: (a - b) / b * 100

# tuning results
tune = {}
for line in open(f"{RES}/tuning.txt"):
    m = re.match(r"(TSP\w) nDB=(\d+) nRep=(\d+)\s+avg ([\d.]+)\s+min (\d+)", line)
    if m:
        tune[(m[1], int(m[2]), int(m[3]))] = (float(m[4]), int(m[5]))

# ------------------------------------------------------------------ title
P(TITLE, h0)
P("Author: Jakub Górniak 160326, Jakub Laskowski 160287")

# ------------------------------------------------------------------ 1
P("1. Problem description", h1)
P("“We are given three columns of integers with a row for each node. The first two columns contain x and y "
  "coordinates of the node positions in a plane. The third column contains node costs. The goal is to select exactly "
  "50% of the nodes (if the number of nodes is odd we round the number of nodes to be selected up) and form a "
  "Hamiltonian cycle (closed path) through this set of nodes such that the sum of the total length of the path plus the "
  "total cost of the selected nodes is minimized. The distances between nodes are calculated as Euclidean "
  "distances rounded mathematically to integer values. The distance matrix should be calculated just after reading "
  "an instance and then only the distance matrix (no nodes coordinates) should be accessed by optimization "
  "methods to allow instances defined only by distance matrices.”")
P("So we have N nodes and we choose K = ceil(N / 2) of them. Lower is better:")
P("&nbsp;&nbsp;&nbsp;&nbsp;objective = length of the cycle + sum of the costs of the chosen nodes")
P("The cycle length includes the edge from the last node back to the first one. Both instances have N = 200, so K = 100.")

# ------------------------------------------------------------------ 2
P("2. Implemented algorithms", h1)
P("Both new methods use the same basic local search: the steepest local search with the list of improving moves (LM) "
  "from assignment 5. It uses the best neighbourhood of assignment 3: replacing a selected node with an unselected one "
  "and exchanging two edges within the cycle. In assignment 5 it was the fastest version of the full neighbourhood and "
  "it ends in a local optimum of the whole neighbourhood, like the basic steepest search. MSLS and ILS call it as a "
  "black box, so only the outer loop is new. In the pseudocode n is the number of nodes, K the number selected, "
  "D the distance matrix, c the node costs and f(x) the objective of the solution x.")

P("2.1 Basic local search (from assignments 3 and 5)", h2)
P("A solution is the array s[0..K-1] of the selected nodes in the order of the cycle. prv(i) and nxt(i) are the "
  "previous and the next position (with wrap-around). The neighbourhood and the deltas are the same as before:")
C("""
inter-route: node b = s[i], a = s[prv(i)], e = s[nxt(i)] is replaced by a not selected node x
  delta = D[a][x] + D[x][e] - D[a][b] - D[b][e] + c[x] - c[b]
two edges exchange: (s[i], s[i+1]) and (s[j], s[nxt(j)]), i < j, the edges do not share a node;
  the part s[i+1..j] is reversed and the new edges are (s[i], s[j]) and (s[i+1], s[nxt(j)])
  delta = D[s[i]][s[j]] + D[s[i+1]][s[nxt(j)]] - D[s[i]][s[i+1]] - D[s[j]][s[nxt(j)]]

function steepestLM(s):          // details in report 5, sections 2.2 - 2.7
  LM = all improving moves of s (and their inverted variants), sorted by delta
  loop:
      take the best applicable move from LM (remove the moves that are not valid any more,
          keep the moves with inverted edges)
      if there is no such move: return s           // local optimum of the whole neighbourhood
      apply it; evaluate only the new moves (new edges, nodes with new neighbours); add the improving ones
""")
P("Every call builds LM from scratch for its starting solution, so the result does not depend on earlier calls.")

P("2.2 Multiple start local search (MSLS)", h2)
C("""
function MSLS(iterations = 400):
  best = none
  repeat iterations times:
      x = random solution                       // random subset of K nodes in random order
      x = steepestLM(x)
      if best == none or f(x) < f(best): best = x
  return best
""")
P("The result of one run of MSLS is the best of its 400 local optima. Generating the random solutions is part of the "
  "measured time.")

P("2.3 Iterated local search (ILS) and the perturbation", h2)
C("""
function ILS(timeLimit):                        // timeLimit = average time of MSLS on the instance
  x = steepestLM(random solution); lsRuns = 1
  while elapsed time < timeLimit:
      y = perturb(x)
      y = steepestLM(y); lsRuns = lsRuns + 1
      if f(y) <= f(x): x = y                    // equal is accepted too
  return x

function perturb(x):                            // s[0..K-1] = cycle of x
  // 1. one double bridge move (random 4-opt)
  draw 3 positions p1, p2, p3 uniformly from 1..K-1; draw again until they are all different
  sort them: p1 < p2 < p3
  A = s[0..p1-1], B = s[p1..p2-1], C = s[p2..p3-1], E = s[p3..K-1]
  s = A + C + B + E                             // the order inside every part is kept
  // 2. six random node exchanges
  repeat 6 times:
      y = random selected node, v = random not selected node (both uniformly)
      put v in the position of y                // y becomes not selected
  return s
""")
P("The perturbation has two parts because the problem has two decisions: the order of the cycle and the set of "
  "selected nodes. The double bridge removes 4 edges of the cycle and adds 4 new ones. The parts are not reversed, so "
  "it cannot be undone by one two-edges exchange. "
  "It does not change the selected set, so we add 6 random node exchanges. A random new node is usually expensive "
  "or far from its neighbours. The local search often removes it again, but it may choose a different node, so the "
  "selected set can change. Both parts are uniform and do not use the distances or costs. The perturbation is small: "
  f"after it the local search needs on average {mv_per_ls[('TSPA', 'ils')]:.1f} moves instead of "
  f"{mv_per_ls[('TSPA', 'msls')]:.1f} from a random start (TSPA). One run of the local search is therefore much "
  "shorter, and ILS performs many more of them than MSLS in the same time (section 3).")
P("We accept y also when f(y) = f(x). Then ILS can move between different solutions with the same objective. "
  "A rejected y is discarded, and the next perturbation starts from x again.")

P("2.4 Choice of the size of the perturbation", h2)
P("The number of double bridges (nDB) and of node exchanges (nRep) was chosen in a short preliminary test. Each "
  "combination ran 6 times on both instances with a time limit of 1,225 ms, about the average time of MSLS in our first runs (the computer was slower then). These "
  "runs used other seeds (777 - 782) than the main experiment. nDB = nRep = 0 was not tested, because then the "
  "local search returns x unchanged.")
rows = [["Double bridges (nDB)", "Node exchanges (nRep)", "TSPA average", "TSPA min", "TSPB average", "TSPB min"]]
shaded, boldc = [], set()
keys = [k for k in sorted({(a, b) for (_, a, b) in tune})]
bestA = min(tune[("TSPA", a, b)][0] for a, b in keys)
bestB = min(tune[("TSPB", a, b)][0] for a, b in keys)
for a, b in keys:
    ta, tb = tune[("TSPA", a, b)], tune[("TSPB", a, b)]
    rows.append([a, b, f1(ta[0]), fi(ta[1]), f1(tb[0]), fi(tb[1])])
    if (a, b) == (1, 6):
        shaded.append(len(rows) - 1)
    if ta[0] == bestA:
        boldc.add((len(rows) - 1, 2))
    if tb[0] == bestB:
        boldc.add((len(rows) - 1, 4))
table(rows, [3.2, 3.2, 2.6, 2.2, 2.6, 2.2], shaded, boldc,
      "Table 1. Preliminary test of the perturbation size: objective of ILS, average and minimum over 6 runs.",
      "The chosen setting (1 double bridge + 6 node exchanges) is shaded, the best average of each instance is in bold.")
P("Without double bridges the results are clearly worse: node exchanges alone do not change the cycle enough. "
  "One double bridge alone already works well, and adding node exchanges helps on both instances. Larger "
  "perturbations give fewer local search runs in the same time. Their results are similar, and some are worse. "
  "1 + 6 had the best average on TSPA and the second best on TSPB (48,182.7 against 48,175.5 for 2 + 10). "
  "The differences between the good settings are small compared with the spread of 6 runs. The choice was made on "
  "the same two instances, so it is slightly optimistic.")

P("2.5 Starting solutions and random numbers", h2)
P("MSLS run r (r = 0..19) uses mt19937 with the seed 1000 + r for its 400 random starting solutions. ILS run r uses "
  "mt19937 with the seed 2000 + r for its random starting solution and the perturbations. Each random solution is a "
  "random subset of K nodes in random order (std::shuffle). For comparison, we ran the reference methods 200 times "
  "in the same program, as in the previous reports. The construction heuristics start from node r mod 200. The local "
  "search with random starts uses the 200 shuffles of mt19937(42), the same as in reports 1 - 4. The greedy start is "
  "Greedy cycle weighted on TSPA and NN any weighted on TSPB (w_r = w_c = 0.5), as in assignments 3 and 4.")

# ------------------------------------------------------------------ 3
story.append(PageBreak())
P("3. Results of the computational experiment", h1)
P(f"MSLS and ILS ran 20 times on each instance: 2 x 20 x 400 = 16,000 local searches in MSLS, plus "
  f"{fi(LS['TSPA'] * 20 + LS['TSPB'] * 20)} in ILS. The time limit of ILS is the average time of MSLS on the same "
  f"instance: {f1(TL['TSPA'])} ms on TSPA and {f1(TL['TSPB'])} ms on TSPB.")
P("To compare the new methods with all earlier ones under the same conditions, we ran the programs of assignments 4 "
  "and 5 again, directly before this experiment and on the same computer. The program of assignment 4 contains all "
  "construction heuristics (assignments 1 and 2), the 8 local search versions of assignment 3 and the candidate "
  "moves; the program of assignment 5 contains the list of improving moves (LM), alone and with candidate moves. "
  "Every earlier method ran 200 times, as in the previous reports, with the same starting nodes and the same random "
  "starting solutions (mt19937(42)). Their objective values are the same as in reports 1 - 4 (and as the g++ results "
  "of report 5), only the times are new.")
P("Tests ran on an Intel Core i5-11500H (6 cores, 12 threads) with Ubuntu 24.04 in WSL2. All programs used one thread "
  "and g++ 13.3 with -O2 -std=c++17. Time was measured with std::chrono::steady_clock. For MSLS and ILS it covers the "
  "whole run: generating the starting solutions and all local searches. It does not cover loading data, computing "
  "the distance matrix or the checks. The computer was slower than during the measurements of report 4 (Greedy "
  "cycle weighted took 2.90 ms here and 1.59 ms in report 4), so only the times inside this report should be compared.")
P("Before the final run we repeated the experiment three times in an earlier session, when the computer was even "
  "slower (average time of MSLS 1,294.7 - 1,382.0 ms on TSPA and 1,155.3 - 1,320.5 ms on TSPB). MSLS gave the same "
  "objectives each time, because it uses fixed seeds and a fixed number of iterations. ILS depends on the time, but its "
  "averages varied only slightly: 71,668.7 - 71,678.2 on TSPA and 48,233.6 - 48,241.8 on TSPB.")
P("All 2 x (4 x 200 + 2 x 20) = 1,680 final solutions of the program of this assignment passed the checks in the "
  "solver: the objective was calculated again from scratch, the nodes were checked to be different, and all local "
  "search results, including MSLS and ILS, were checked with a full scan to be local optima. The checks of the "
  "programs of assignments 4 and 5 also reported no errors.")
P("Format of the cells: average (minimum - maximum). MSLS and ILS have 20 runs, the other methods 200 runs. The new "
  "methods are shaded, the best average of each instance is in bold.")

# ---- all methods of assignments 1 - 6
T4 = {i: {r["method"]: r for r in csv.DictReader(open(f"{RES}/previous/task4_{i}_stats.csv"))} for i in INSTS}
T5 = {(r["inst"], r["method"]): r for r in csv.DictReader(open(f"{RES}/previous/task5_summary.csv"))}


def rec(i, src, key):
    if src == 4:
        r = T4[i][key]
        return dict(avg=float(r["avg"]), mn=int(r["min"]), mx=int(r["max"]), t=float(r["t_avg_ms"]),
                    tmn=float(r["t_min_ms"]), tmx=float(r["t_max_ms"]))
    if src == 5:
        r = T5[(i, key)]
        return dict(avg=float(r["avg_obj"]), mn=int(r["min_obj"]), mx=int(r["max_obj"]), t=float(r["avg_ms"]),
                    tmn=float(r["min_ms"]), tmx=float(r["max_ms"]))
    r = S[(i, key)]
    return dict(avg=float(r["avg_obj"]), mn=int(r["min_obj"]), mx=int(r["max_obj"]), t=float(r["avg_ms"]),
                tmn=float(r["min_ms"]), tmx=float(r["max_ms"]))


GROUPS = [
    ("Construction heuristics (assignments 1 and 2)", 4, [
        ("random", "Random"), ("nn_end", "NN (end only)"), ("nn_any", "NN (any position)"),
        ("greedy_cycle", "Greedy cycle"), ("nn_any_regret", "NN any, 2-regret"),
        ("nn_any_weighted", "NN any, weighted"), ("greedy_cycle_regret", "Greedy cycle, 2-regret"),
        ("greedy_cycle_weighted", "Greedy cycle, weighted")]),
    ("Local search (assignment 3)", 4, [
        ("ls_steepest_nodes_random", "Steepest, nodes, random start"),
        ("ls_steepest_nodes_greedy", "Steepest, nodes, greedy start"),
        ("ls_steepest_edges_random", "Steepest, edges, random start"),
        ("ls_steepest_edges_greedy", "Steepest, edges, greedy start"),
        ("ls_greedy_nodes_random", "Greedy, nodes, random start"),
        ("ls_greedy_nodes_greedy", "Greedy, nodes, greedy start"),
        ("ls_greedy_edges_random", "Greedy, edges, random start"),
        ("ls_greedy_edges_greedy", "Greedy, edges, greedy start")]),
    ("Candidate moves (assignment 4)", 4, [
        (f"ls_candidates_{k}_random", f"Steepest, candidates k = {k}, random start") for k in (5, 10, 15, 20)]),
    ("List of improving moves (assignment 5)", 5, [("lm", "Steepest + LM, random start")] + [
        (f"lm_cand{k}", f"Steepest + LM + candidates k = {k}, random start") for k in (5, 10, 15, 20)]),
    ("This assignment", 6, [("msls", "MSLS (400 x steepest + LM, random starts)"),
                            ("ils", "ILS (steepest + LM, perturbation 2.3)")]),
]
ALL = [(g, src, key, name) for g, src, items in GROUPS for key, name in items]
R = {(i, key): rec(i, src, key) for i in INSTS for g, src, key, name in ALL}


def big_table(kind, caption, notes):
    rows, shaded, heads, bold = [["Method", "TSPA", "TSPB"]], [], [], set()
    best = {i: min(R[(i, k)]["avg"] for _, _, k, _ in ALL) for i in INSTS}
    for g, src, items in GROUPS:
        rows.append([g, "", ""]); heads.append(len(rows) - 1)
        for key, name in items:
            cells = [name]
            for c, i in enumerate(INSTS):
                r = R[(i, key)]
                if kind == "obj":
                    cells.append(f"{f1(r['avg'])} ({fi(r['mn'])} - {fi(r['mx'])})")
                    if r["avg"] == best[i] and kind == "obj":
                        bold.add((len(rows), c + 1))
                else:
                    f = f1 if r["t"] > 100 else f3
                    cells.append(f"{f(r['t'])} ({f(r['tmn'])} - {f(r['tmx'])})")
            rows.append(cells)
            if src == 6:
                shaded.append(len(rows) - 1)
    table(rows, [7.4, 5.0, 5.0], shaded, bold, caption, notes, heads)


big_table("obj", "Table 2. Objective function of all methods of assignments 1 - 6, av (min - max) over 200 runs "
          "(20 runs for MSLS and ILS), lower is better.",
          "Greedy start = Greedy cycle weighted (TSPA) / NN any weighted (TSPB). LM = list of improving moves. "
          "Shaded rows are the new methods.")
big_table("t", "Table 3. Running time of one run in milliseconds, av (min - max).",
          "All rows measured in one session on one computer. The local search times of assignments 3 and 4 include "
          "building the starting solution; those of assignment 5 do not (the starts are generated before). The "
          "programs differ also in implementation: the same steepest search with two edges exchange from a random "
          f"start takes {f3(R[('TSPA', 'ls_steepest_edges_random')]['t'])} ms in the program of assignment 4 and "
          f"{f3(float(T5[('TSPA', 'baseline')]['avg_ms']))} ms in the program of assignment 5 (TSPA). The time of ILS is "
          "its stopping condition (the average time of MSLS).")

# ---- the best method of every earlier family compared with MSLS and ILS
rows = [["Instance", "Method (best average in its group)", "Average", "Min", "Time [ms]", "ILS average vs this",
         "ILS runs better than its min"]]
shaded = []
for i in INSTS:
    ils_runs = per_run(i, "ils", "obj")
    for g, src, items in GROUPS:
        key, name = min(items, key=lambda kn: R[(i, kn[0])]["avg"])
        if src == 6:
            for key, name in items:
                r = R[(i, key)]
                ch = "-" if key == "ils" else f"{pct(R[(i, 'ils')]['avg'], r['avg']):+.1f}%"
                cnt = "-" if key == "ils" else f"{sum(1 for v in ils_runs if v < r['mn'])} / 20"
                rows.append([i, name.split(" (")[0], f1(r["avg"]), fi(r["mn"]),
                             f1(r["t"]) if r["t"] > 100 else f3(r["t"]), ch, cnt])
                shaded.append(len(rows) - 1)
            continue
        r = R[(i, key)]
        rows.append([i, f"{name} ({g.split('(')[1].rstrip(')')})", f1(r["avg"]), fi(r["mn"]),
                     f1(r["t"]) if r["t"] > 100 else f3(r["t"]), f"{pct(R[(i, 'ils')]['avg'], r['avg']):+.1f}%",
                     f"{sum(1 for v in ils_runs if v < r['mn'])} / 20"])
table(rows, [1.7, 5.8, 1.9, 1.6, 1.8, 2.2, 2.4], shaded, (),
      "Table 4. ILS compared with the best method (best average) of every group of Table 2.",
      "ILS average vs this: change of the average objective of ILS relative to the method, - means that ILS is "
      "better. ILS runs better than its min: how many of the 20 ILS runs are better than the best of the 200 (or 20) "
      "runs of the method.")

rows = [["Method", "TSPA", "TSPB"]]
for m in ("msls", "ils"):
    rows.append([NAMES[m]] + [f"{f1(S[(i, m)]['avg_ls'])} ({fi(S[(i, m)]['min_ls'])} - {fi(S[(i, m)]['max_ls'])})"
                              for i in INSTS])
table(rows, [7.0, 5.2, 5.2], [1, 2], (),
      "Table 5. Number of runs of the basic local search in one run of the method, av (min - max) over 20 runs.",
      "For ILS the count includes the local search from the random starting solution.")

rows = [["Instance", "Method", "Time of one local search [ms]", "Moves per local search",
         "Accepted y (f(y) <= f(x))", "Improvements of x (f(y) < f(x))"]]
for i in INSTS:
    rows.append([i, "MSLS", f3(ms_per_ls[(i, 'msls')]), f1(mv_per_ls[(i, 'msls')]), "-", "-"])
    a, b = acc[i], imp[i]
    rows.append([i, "ILS", f3(ms_per_ls[(i, 'ils')]), f1(mv_per_ls[(i, 'ils')]),
                 f"{f1(sum(a) / len(a))} ({fi(min(a))} - {fi(max(a))})",
                 f"{f1(sum(b) / len(b))} ({fi(min(b))} - {fi(max(b))})"])
table(rows, [1.6, 1.6, 3.2, 2.9, 4.0, 4.1], [2, 4], (),
      "Table 6. Work inside MSLS and ILS, average per run (av (min - max) over 20 runs in the last two columns).",
      "Time of one local search: total time of the 20 runs divided by the number of local searches (for MSLS with "
      "generating the random start, for ILS with the perturbation). Accepted y: local search results that replaced x, "
      "improvements included.")

rows = [["Instance", "MSLS average", "ILS average", "Change", "Worst ILS run", "Best MSLS run",
         "ILS runs better than the best MSLS run"]]
for i in INSTS:
    best_msls = MN[(i, "msls")]
    better = sum(1 for v in per_run(i, "ils", "obj") if v < best_msls)
    rows.append([i, f1(A[(i, 'msls')]), f1(A[(i, 'ils')]), f"{pct(A[(i, 'ils')], A[(i, 'msls')]):+.1f}%",
                 fi(MX[(i, 'ils')]), fi(best_msls), f"{better} / 20"])
table(rows, [1.6, 2.4, 2.4, 1.8, 2.4, 2.4, 4.4], (), (),
      "Table 7. ILS compared with MSLS (the same time limit). Change: - means that ILS is better.")

# ------------------------------------------------------------------ 4
story.append(PageBreak())
P("4. Visualization of the best solutions", h1)
P("Circles are selected nodes; crosses are unselected nodes. Both use the same cost scale: small yellow markers are "
  "cheap, large dark markers are expensive. Lines show the cycle, and titles give the objective. Each figure shows the "
  "best construction heuristic of the instance, the best local search (greedy start), MSLS and ILS.")
for k, i in enumerate(INSTS):
    img = Image(f"{RES}/{i}_best.png")
    w = 15.5 * cm
    img.drawHeight = img.drawHeight * w / img.drawWidth
    img.drawWidth = w
    story.append(KeepTogether([
        Paragraph(f"Instance {i}", h2), img,
        Paragraph(f"Figure {k + 1}. Best solutions of the best construction heuristic, of the steepest local search "
                  f"from the greedy start, of MSLS and of ILS, instance {i}.", figcap)]))

# ------------------------------------------------------------------ 5
story.append(PageBreak())
P("5. Best solutions as lists of node indices (numbering from 0)", h1)
P("Cycles in the order of visiting, the last node connects back to the first one.")
LIST = {"TSPA": ["greedy_cycle_weighted", "ls_greedy", "msls", "ils"],
        "TSPB": ["nn_any_weighted", "ls_greedy", "msls", "ils"]}
for i in INSTS:
    P(f"Instance {i}", h2)
    for m in LIST[i]:
        v, s = sol(i, m)
        P(f"{NAMES[m]}, objective {v:,}:")
        P(", ".join(s), nodes)

# ------------------------------------------------------------------ 6
story.append(PageBreak())
P("6. Solution checker", h1)
P("The independent Python checker (plot_and_check.py) recalculates the objective of all 12 best cycles from the "
  "coordinates, using mathematical rounding. For all local search methods, including MSLS and ILS, it builds and "
  "evaluates all neighbours explicitly to check that the cycle is a local optimum.")
chk = {}
for line in open(f"{RES}/check_report.txt"):
    p = line.split()
    kv = dict(re.findall(r"(\w+)=\s*(\S+)", line))
    chk[(p[0], p[1])] = kv
rows = [["Instance", "Method", "Cycle length", "Node costs", "Obj. (checker)", "Obj. (solver)", "Result"]]
for i in INSTS:
    for m in ORDER:
        kv = chk[(i, m)]
        ok = kv["feasible"] == "True" and kv["match"] == "True"
        res = "correct" if ok else "ERROR"
        if "local_optimum" in kv:
            res += ", local optimum" if kv["local_optimum"] == "True" else ", NOT a local optimum"
        rows.append([i, NAMES[m], fi(kv["length"]), fi(kv["costs"]), fi(kv["python"]), fi(kv["solver"]), res])
table(rows, [1.6, 5.4, 1.7, 1.6, 1.9, 1.9, 3.2])
P("All 12 cycles are valid and their objectives match. All local search, MSLS and ILS cycles are local optima of "
  "the full neighbourhood.")

P("7. Source code", h1)
P("https://github.com/Laskya/Evolutionary-Computation-PUT")

# ------------------------------------------------------------------ 8
P("8. Conclusions", h1)
NAME_OF = {key: name for _, _, key, name in ALL}
prev = [(g, key) for g, src, key, _ in ALL if src != 6]
best_prev = {i: min(prev, key=lambda gk: R[(i, gk[1])]["avg"]) for i in INSTS}
best_prev_min = {i: min(prev, key=lambda gk: R[(i, gk[1])]["mn"]) for i in INSTS}
rows = [["Instance", "MSLS (min / av)", "ILS (min / av)", "Best earlier average (min / av)",
         "Best earlier minimum", "Best average of all methods"]]
for i in INSTS:
    g, e = best_prev[i]
    gm, em = best_prev_min[i]
    rows.append([i, f"{fi(MN[(i, 'msls')])} / {f1(A[(i, 'msls')])}", f"{fi(MN[(i, 'ils')])} / {f1(A[(i, 'ils')])}",
                 f"{fi(R[(i, e)]['mn'])} / {f1(R[(i, e)]['avg'])} ({NAME_OF[e]}, {g.split('(')[1].rstrip(')')})",
                 f"{fi(R[(i, em)]['mn'])} ({NAME_OF[em]}"
                 + (", and others)" if sum(1 for _, k in prev if R[(i, k)]['mn'] == R[(i, em)]['mn']) > 1 else ")"),
                 f"{f1(A[(i, 'ils')])} (ILS)"])
table(rows, [1.7, 2.4, 2.4, 4.6, 3.3, 2.6])
dA, dB = pct(A[("TSPA", "ils")], A[("TSPA", "msls")]), pct(A[("TSPB", "ils")], A[("TSPB", "msls")])
rA = LS["TSPA"] / 400
rB = LS["TSPB"] / 400
P(f"ILS was clearly better than MSLS in the same time, as required. The average was {abs(dA):.1f}% lower on TSPA "
  f"({f1(A[('TSPA', 'ils')])} against {f1(A[('TSPA', 'msls')])}) and {abs(dB):.1f}% lower on TSPB "
  f"({f1(A[('TSPB', 'ils')])} against {f1(A[('TSPB', 'msls')])}). Every ILS run was better than the best MSLS run on "
  f"both instances. ILS is also more stable: max - min is {fi(MX[('TSPA', 'ils')] - MN[('TSPA', 'ils')])} against "
  f"{fi(MX[('TSPA', 'msls')] - MN[('TSPA', 'msls')])} on TSPA and {fi(MX[('TSPB', 'ils')] - MN[('TSPB', 'ils')])} "
  f"against {fi(MX[('TSPB', 'msls')] - MN[('TSPB', 'msls')])} on TSPB.")
P(f"The main reason is the cost of one local search. From a random start the steepest search needs about 133 moves. "
  f"After the perturbation it needs only about 11, so one run is about "
  f"{ms_per_ls[('TSPA', 'msls')] / ms_per_ls[('TSPA', 'ils')]:.0f} times shorter "
  f"({f3(ms_per_ls[('TSPA', 'ils')])} against {f3(ms_per_ls[('TSPA', 'msls')])} ms on TSPA). ILS performed "
  f"{rA:.1f} times more local searches than MSLS on TSPA and {rB:.1f} times more on TSPB. They also start near a good "
  "solution and not in a random place. MSLS only takes the best of independent random local optima, so more starts "
  "help it slowly. On TSPA, MSLS from random starts "
  f"({f1(A[('TSPA', 'msls')])}) is even worse on average than one local search from the greedy start "
  f"({f1(R[('TSPA', 'ls_greedy_edges_greedy')]['avg'])}, Greedy, edges, greedy start). On TSPB, MSLS is better than all earlier methods.")
P(f"Most perturbed solutions led back to a solution with the same objective: "
  f"{sum(acc['TSPA']) / 20 / LS['TSPA'] * 100:.0f}% of the local searches on TSPA and "
  f"{sum(acc['TSPB']) / 20 / LS['TSPB'] * 100:.0f}% on TSPB were accepted, but there were only "
  f"{f1(sum(imp['TSPA']) / 20)} and {f1(sum(imp['TSPB']) / 20)} improvements per run. "
  " This suggests that the local search often repairs the small perturbation completely. A larger perturbation reduces "
  "this, but each local search becomes longer. In the preliminary test (Table 1), 1 double bridge and 6 node exchanges "
  "was a good compromise on both instances. Node exchanges alone were clearly too weak.")
eA, eB = best_prev["TSPA"][1], best_prev["TSPB"][1]
P(f"ILS also has the best average of all methods of assignments 1 - 6 on both instances (Table 4). On TSPA the best "
  f"earlier average was {f1(R[('TSPA', eA)]['avg'])} ({NAME_OF[eA]}); ILS is "
  f"{abs(pct(A[('TSPA', 'ils')], R[('TSPA', eA)]['avg'])):.1f}% better. On TSPB it was {f1(R[('TSPB', eB)]['avg'])} "
  f"({NAME_OF[eB]}); ILS is {abs(pct(A[('TSPB', 'ils')], R[('TSPB', eB)]['avg'])):.1f}% better. The gain is much "
  "larger on TSPB, where the greedy start does not help much and the earlier methods were all close to one local "
  "search from a random start. On TSPA a good greedy start already gave strong solutions: the best earlier minimum "
  f"({fi(R[('TSPA', best_prev_min['TSPA'][1])]['mn'])}) is beaten by "
  f"{sum(1 for v in per_run('TSPA', 'ils', 'obj') if v < R[('TSPA', best_prev_min['TSPA'][1])]['mn'])} of the 20 ILS "
  "runs, not by all of them. On TSPB every ILS run is better than every run of every earlier method.")
P(f"The comparison with the earlier methods is not in the same time. One local search takes a few milliseconds and "
  f"ILS about {fi(TL['TSPA'])} ms, so ILS uses about {TL['TSPA'] / R[('TSPA', 'ls_greedy_edges_greedy')]['t']:.0f} "
  "times more time than one local search from the greedy start. MSLS shows that this time alone is not enough: with "
  "the same budget, repeating the local search from random starts is worse on TSPA than one greedy-start local search. "
  "The gain of ILS comes from reusing the current good solution, not only from the longer time.")
P("ILS seems to be close to stagnation within this time limit. On TSPA, 8 of 20 runs ended between 71,497 and 71,535. "
  "In an extra test with a 15 s limit (2 runs, not in the tables), both TSPA runs ended at 71,484, and the TSPB runs "
  "averaged 48,152 (minimum 48,150). Finding better solutions would probably need a stronger diversification, for "
  "example a perturbation that destroys and repairs a larger part of the solution. The results come from one "
  "machine and two instances. The perturbation was tuned on the same instances.")

doc = SimpleDocTemplate(OUT, pagesize=A4, leftMargin=2.1 * cm, rightMargin=2.1 * cm, topMargin=2.0 * cm,
                        bottomMargin=2.2 * cm, title=TITLE, author="Jakub Górniak, Jakub Laskowski")
doc.build(story, onFirstPage=footer, onLaterPages=footer)
print("written", OUT)
