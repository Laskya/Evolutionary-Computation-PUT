# Assignment 4: The use of candidate moves in local search

Author: Jakub Górniak 160326, Jakub Laskowski 160287

## 1. Problem description

“We are given three columns of integers with a row for each node. The first two columns contain x and y coordinates of the node positions in a plane. The third column contains node costs. The goal is to select exactly 50% of the nodes (if the number of nodes is odd we round the number of nodes to be selected up) and form a Hamiltonian cycle (closed path) through this set of nodes such that the sum of the total length of the path plus the total cost of the selected nodes is minimized. The distances between nodes are calculated as Euclidean distances rounded mathematically to integer values. The distance matrix should be calculated just after reading an instance and then only the distance matrix (no nodes coordinates) should be accessed by optimization methods to allow instances defined only by distance matrices.”

So we have N nodes and we choose K = ceil(N / 2) of them. Lower is better:

```
objective = length of the cycle + sum of the costs of the chosen nodes
```

The cycle length includes the edge from the last node back to the first one. Both instances have N = 200, so K = 100.

## 2. Implemented algorithms

The constructive methods from assignments 1 and 2 and the 8 local search variants from assignment 3 are described in the previous reports. They are included in the tables of section 3 (we ran them again in the same program, so all times come from the same machine). In this assignment we added the **steepest local search with candidate moves**. It uses the neighbourhood that was the best in assignment 3: the inter-route exchange of a selected and a not selected node plus the intra-route **two edges exchange**. From a random start this neighbourhood was much better than the two nodes exchange (average 76,184.9 against 89,843.6 on TSPA and 52,640.5 against 66,106.1 on TSPB in the previous report), and on TSPB it gave the best average of all methods. The baseline is the steepest local search with the same neighbourhood from assignment 3, which evaluates the whole neighbourhood in every iteration. In the pseudocode n is the number of nodes, K how many are selected, D is the distance matrix and c are the node costs.

### 2.1 Neighbourhood and deltas (from assignment 3)

A solution is the array s[0..K-1] of the selected nodes in the order of the cycle. prv(i) and nxt(i) are the previous and the next position (with wrap-around). Every move is evaluated in O(1) by its delta:

```
inter-route: node b = s[i], a = s[prv(i)], e = s[nxt(i)] is replaced by a not selected node x
  delta = D[a][x] + D[x][e] - D[a][b] - D[b][e] + c[x] - c[b]
two edges exchange: (s[i], s[i+1]) and (s[j], s[nxt(j)]), i < j, the edges do not share a node;
  the part s[i+1..j] is reversed and the new edges are (s[i], s[j]) and (s[i+1], s[nxt(j)])
  delta = D[s[i]][s[j]] + D[s[i+1]][s[nxt(j)]] - D[s[i]][s[i+1]] - D[s[j]][s[nxt(j)]]
```

The whole neighbourhood has K (n - K) + K (K - 1) / 2 - K = 10,000 + 4,850 = 14,850 moves. The baseline evaluates all of them in every iteration.

### 2.2 Candidate edges

For every node a we sort all other nodes b by D[a][b] + c[b] and keep the first k of them as the list nearest(a). This is the same criterion that the constructive methods use for "nearest": a node is close when it is near and cheap. The edge (a, b) with b in nearest(a) is a **candidate edge**. The lists are computed once per instance, before all runs (1.6 ms on TSPA and 2.4 ms on TSPB; this time is not included in the times of the single runs). The default is k = 10. We also ran k = 5, 15 and 20 to choose this parameter experimentally.

```
function computeNearest(n, D, c, kmax):          // kmax = 20, the method with k uses the first k
  for a = 0 to n-1:
    others = all nodes b != a, sorted by D[a][b] + c[b] (ties: smaller index first)
    nearest[a] = first kmax nodes of others
```

### 2.3 Candidate moves

A candidate move is a move that **adds at least one candidate edge** to the cycle. For a candidate edge (a, b), with a selected, there are exactly two moves that add it:

- **b is selected** (two edges exchanges). (1) remove (a, nxt(a)) and (b, nxt(b)), add (a, b) and (nxt(a), nxt(b)); (2) remove (prv(a), a) and (prv(b), b), add (prv(a), prv(b)) and (a, b). In the array this is the two edges exchange of the edges starting at the positions of a and b, or at the positions prv(a) and prv(b). If b is a neighbour of a in the cycle, the edge is already there and the move is skipped.
- **b is not selected** (inter-route exchanges). (1) b replaces nxt(a), so the new edges are (a, b) and (b, nxt(nxt(a))); (2) b replaces prv(a), so the new edges are (prv(prv(a)), b) and (b, a). b never replaces a itself: that exchange would remove a and would not add the edge (a, b).

We do not iterate over all moves and check if they are candidate moves. The search iterates over the selected nodes and their nearest lists and generates only the candidate moves, so at most 2 K k moves are evaluated in one iteration (2,000 for k = 10). A move can be evaluated twice in one iteration if a and b are on each other's lists.

### 2.4 Steepest local search with candidate moves

Besides s, the search keeps the array pos[v] with the position of node v in the cycle (-1 if v is not selected), so it can check in O(1) whether b is selected and where it is.

```
function steepestCandidates(s, k):
  pos[v] = position of v in s, or -1 if v is not selected
  loop:
    bestDelta = 0; bestMove = none
    for i = 0 to K-1:                                   // every selected node a
      a = s[i]
      for each b in the first k nodes of nearest[a]:
        if pos[b] >= 0:                                 // b selected: two edges exchanges
          j = pos[b]
          for (p, q) in [(i, j), (prv(i), prv(j))]:
            first = min(p, q); second = max(p, q)
            if second == first + 1 or (first == 0 and second == K-1): continue
            delta = deltaEdges(s, first, second)        // adds (a, b)
            if delta < bestDelta: bestDelta = delta; bestMove = (edges, first, second)
        else:                                           // b not selected: inter-route
          for p in [nxt(i), prv(i)]:
            delta = deltaInter(s, p, b)                 // b replaces s[p], adds (a, b)
            if delta < bestDelta: bestDelta = delta; bestMove = (inter, p, b)
    if bestMove == none: return s                       // no improving candidate move
    apply(bestMove)   // inter: pos[s[p]] = -1; s[p] = b; pos[b] = p
                      // edges: reverse(s[first+1..second]); update pos of the reversed part
```

The result is a local optimum only with respect to the candidate moves. An improving move that does not add a candidate edge is never evaluated, so the final solution does not have to be a local optimum of the whole neighbourhood. As in assignment 3, the objective of the current solution is updated with the deltas and at the end of every local search it is compared with the objective calculated from scratch. This was done for all local searches of the experiment and there was no difference.

### 2.5 Starting solutions

As required, the starting solutions are random: a random subset of K nodes in random order (200 solutions, mt19937 with seed 42). Run r of the baseline and run r of every candidate variant start from **the same** random solution, so the comparison is fair. The local search methods of assignment 3 with a greedy start use the same heuristics as before: Greedy cycle weighted on TSPA and NN any weighted on TSPB (w_r = w_c = 0.5).

## 3. Results of the computational experiment

- 2 instances x 4 new methods (k = 5, 10, 15, 20) x 200 runs = 1,600 new local searches. All methods from the previous assignments were run again (200 runs each) to have the baseline and all times from the same run.
- The random solutions come from std::shuffle, whose result depends on the compiler. Here it is g++, so the Random row and all random-start rows are identical to reports 1 and 2 but differ slightly from report 3 (Apple clang). For example, the baseline (Steepest, edges, random start) has the average 76,379.9 on TSPA here and 76,184.9 in report 3. All constructive and greedy-start rows are identical to the previous reports.
- Time is the time of one run in milliseconds (std::chrono::steady_clock, one thread; g++ 13.3, -O2; Intel Core i5-11500H, Linux in WSL2). For local search it includes building the starting solution. Reading the instance, the distance matrix, the nearest lists and the checks are not included.
- Format of the cells: average (minimum - maximum) over 200 runs. The new methods are shaded, the best average of each instance is in bold.

**Table 1.** Objective function, av (min - max) over 200 runs (lower is better).

| Method | TSPA | TSPB |
|---|---:|---:|
| Random | 263,132.7 (232,767 - 290,020) | 207,121.2 (184,861 - 227,890) |
| NN (end only) | 87,476.6 (84,362 - 90,075) | 59,397.3 (56,007 - 63,166) |
| NN (any position) | 74,347.0 (72,328 - 77,022) | 59,475.5 (52,915 - 66,164) |
| Greedy cycle | 73,793.4 (72,590 - 75,281) | 59,649.9 (55,655 - 63,734) |
| NN any, 2-regret | 121,360.3 (110,950 - 135,771) | 73,649.8 (68,761 - 79,756) |
| NN any, weighted | 75,561.2 (72,419 - 78,504) | 55,698.3 (50,485 - 61,406) |
| Greedy cycle, 2-regret | 120,378.8 (112,806 - 128,089) | 72,484.8 (68,150 - 77,274) |
| Greedy cycle, weighted | 73,353.5 (72,011 - 75,532) | 57,866.3 (52,731 - 63,370) |
| Steepest, nodes, random start | 89,880.8 (82,411 - 99,005) | 65,965.1 (59,709 - 72,611) |
| Steepest, nodes, greedy start | 73,021.7 (71,955 - 74,861) | 54,292.1 (49,978 - 61,265) |
| Steepest, edges, random start | 76,379.9 (74,031 - 79,775) | 52,675.0 (50,200 - 56,190) |
| Steepest, edges, greedy start | 73,003.8 (71,955 - 74,861) | 53,091.3 (49,346 - 60,354) |
| Greedy, nodes, random start | 88,019.7 (82,251 - 96,067) | 63,584.4 (57,181 - 69,932) |
| Greedy, nodes, greedy start | 73,022.5 (71,955 - 74,861) | 54,255.7 (49,978 - 61,265) |
| Greedy, edges, random start | 76,231.4 (73,787 - 78,997) | 53,142.7 (50,797 - 56,128) |
| Greedy, edges, greedy start | **72,983.7 (71,955 - 74,861)** | 53,169.4 (49,797 - 60,415) |
| Steepest, candidates k = 5, random start | 86,378.6 (80,992 - 92,466) | 54,091.6 (51,396 - 57,482) |
| Steepest, candidates k = 10, random start | 80,089.8 (76,341 - 86,028) | 52,779.4 (50,192 - 56,956) |
| Steepest, candidates k = 15, random start | 77,539.9 (73,426 - 81,969) | **52,597.1 (49,986 - 55,640)** |
| Steepest, candidates k = 20, random start | 76,671.1 (74,087 - 80,418) | 52,614.8 (50,081 - 56,522) |

<p class="note">Greedy start = Greedy cycle weighted (TSPA) / NN any weighted (TSPB). Shaded rows are the new methods. The baseline is Steepest, edges, random start.</p>

**Table 2.** Running time of one run in milliseconds, av (min - max) over 200 runs.

| Method | TSPA | TSPB |
|---|---:|---:|
| Random | 0.002 (0.001 - 0.018) | 0.002 (0.001 - 0.020) |
| NN (end only) | 0.031 (0.027 - 0.143) | 0.031 (0.028 - 0.117) |
| NN (any position) | 0.625 (0.557 - 1.004) | 0.618 (0.560 - 0.971) |
| Greedy cycle | 1.055 (0.953 - 1.805) | 1.043 (0.956 - 1.960) |
| NN any, 2-regret | 1.223 (1.068 - 2.017) | 1.250 (1.057 - 1.710) |
| NN any, weighted | 1.264 (1.038 - 1.936) | 1.283 (1.091 - 1.723) |
| Greedy cycle, 2-regret | 1.611 (1.422 - 3.075) | 1.589 (1.377 - 3.071) |
| Greedy cycle, weighted | 1.592 (1.408 - 2.283) | 1.565 (1.376 - 2.289) |
| Steepest, nodes, random start | 9.357 (7.498 - 15.021) | 9.062 (7.273 - 11.877) |
| Steepest, nodes, greedy start | 1.894 (1.502 - 5.596) | 1.968 (1.317 - 3.525) |
| Steepest, edges, random start | 5.732 (4.720 - 9.358) | 5.723 (4.910 - 8.095) |
| Steepest, edges, greedy start | 1.781 (1.481 - 2.691) | 1.954 (1.350 - 3.207) |
| Greedy, nodes, random start | 2.790 (1.480 - 5.230) | 2.725 (1.535 - 5.743) |
| Greedy, nodes, greedy start | 2.273 (1.723 - 3.440) | 2.314 (1.548 - 3.696) |
| Greedy, edges, random start | 1.820 (1.159 - 2.983) | 1.877 (1.152 - 3.457) |
| Greedy, edges, greedy start | 2.212 (1.725 - 3.574) | 2.452 (1.587 - 3.571) |
| Steepest, candidates k = 5, random start | 0.555 (0.454 - 0.889) | 0.571 (0.476 - 1.023) |
| Steepest, candidates k = 10, random start | 1.093 (0.898 - 2.245) | 1.118 (0.872 - 2.115) |
| Steepest, candidates k = 15, random start | 1.723 (1.424 - 2.933) | 1.714 (1.438 - 2.713) |
| Steepest, candidates k = 20, random start | 2.376 (1.932 - 3.473) | 2.391 (2.030 - 3.770) |

<p class="note">Local search times include building the starting solution. Measured on one machine; absolute values depend on the hardware (the same methods take 1.3-2.8 times longer here than on the machine of report 3).</p>

**Table 3.** Average number of performed moves (iterations) and of evaluated moves (deltas) per run of the local search.

| Method | TSPA moves | TSPA evaluated | TSPB moves | TSPB evaluated |
|---|---:|---:|---:|---:|
| Steepest, nodes, random start | 153.4 | 2,308,280 | 151.7 | 2,282,865 |
| Steepest, nodes, greedy start | 3.3 | 64,584 | 10.5 | 171,476 |
| Steepest, edges, random start | 131.8 | 1,972,526 | 133.0 | 1,990,420 |
| Steepest, edges, greedy start | 3.3 | 63,632 | 14.3 | 227,056 |
| Greedy, nodes, random start | 413.1 | 138,885 | 414.2 | 135,362 |
| Greedy, nodes, greedy start | 4.3 | 33,383 | 15.6 | 51,830 |
| Greedy, edges, random start | 417.2 | 94,309 | 416.9 | 97,685 |
| Greedy, edges, greedy start | 4.5 | 31,761 | 25.8 | 60,967 |
| Steepest, candidates k = 5, random start | 120.1 | 103,131 | 127.1 | 104,599 |
| Steepest, candidates k = 10, random start | 124.8 | 226,708 | 131.3 | 233,401 |
| Steepest, candidates k = 15, random start | 129.0 | 359,251 | 132.3 | 364,074 |
| Steepest, candidates k = 20, random start | 130.2 | 490,003 | 133.3 | 497,926 |

**Table 4.** Steepest local search with candidate moves compared with the baseline (Steepest, edges, random start, the same 200 starting solutions). Change of the average objective: + means worse than the baseline. Speed-up and fewer evaluations: baseline divided by the candidate version.

| Instance | Method | Average objective | Change of average | Average time [ms] | Speed-up | Evaluated moves | Fewer evaluations |
|---|---|---:|---:|---:|---:|---:|---:|
| TSPA | Baseline | 76,379.9 | - | 5.732 | 1.0x | 1,972,526 | 1.0x |
| TSPA | Candidates,&nbsp;k&nbsp;=&nbsp;5 | 86,378.6 | +13.1% | 0.555 | 10.3x | 103,131 | 19.1x |
| TSPA | Candidates,&nbsp;k&nbsp;=&nbsp;10 | 80,089.8 | +4.9% | 1.093 | 5.2x | 226,708 | 8.7x |
| TSPA | Candidates,&nbsp;k&nbsp;=&nbsp;15 | 77,539.9 | +1.5% | 1.723 | 3.3x | 359,251 | 5.5x |
| TSPA | Candidates,&nbsp;k&nbsp;=&nbsp;20 | 76,671.1 | +0.4% | 2.376 | 2.4x | 490,003 | 4.0x |
| TSPB | Baseline | 52,675.0 | - | 5.723 | 1.0x | 1,990,420 | 1.0x |
| TSPB | Candidates,&nbsp;k&nbsp;=&nbsp;5 | 54,091.6 | +2.7% | 0.571 | 10.0x | 104,599 | 19.0x |
| TSPB | Candidates,&nbsp;k&nbsp;=&nbsp;10 | 52,779.4 | +0.2% | 1.118 | 5.1x | 233,401 | 8.5x |
| TSPB | Candidates,&nbsp;k&nbsp;=&nbsp;15 | 52,597.1 | -0.1% | 1.714 | 3.3x | 364,074 | 5.5x |
| TSPB | Candidates,&nbsp;k&nbsp;=&nbsp;20 | 52,614.8 | -0.1% | 2.391 | 2.4x | 497,926 | 4.0x |

With candidate moves, on TSPA the best minimum of the candidate methods is 73,426 (k = 15, baseline 74,031) and the best average is 76,671.1 (k = 20, baseline 76,379.9); on TSPB the best minimum of the candidate methods is 49,986 (k = 15, baseline 50,200) and the best average is 52,597.1 (k = 15, baseline 52,675.0). The best average of all methods is 72,983.7 on TSPA (Greedy, edges, greedy start) and 52,597.1 on TSPB (Steepest, candidates k = 15, random start).

## 4. Visualization of the best solutions

Best solution of the baseline and of each new method. Selected nodes are circles, colour and size show the cost (small yellow = cheap, big dark = expensive). Grey crosses are the nodes that were not selected. The plot title has the objective value. The best solutions of the other methods are in the previous reports.

### Instance TSPA

![Best solutions, TSPA](results/TSPA_best_candidates.png)

<p class="caption">Figure 1. Best solutions of the baseline and of the steepest local search with candidate moves, instance TSPA.</p>

### Instance TSPB

![Best solutions, TSPB](results/TSPB_best_candidates.png)

<p class="caption">Figure 2. Best solutions of the baseline and of the steepest local search with candidate moves, instance TSPB.</p>

## 5. Best solutions as lists of node indices (numbering from 0)

Cycles in the order of visiting, the last node connects back to the first one.

### Instance TSPA

*Steepest, edges, random start*, objective 74,031:

```
85, 184, 178, 101, 55, 17, 29, 163, 24, 136, 186, 164, 142, 8, 194, 54, 9, 143, 33, 131, 36, 177, 52, 179, 53, 140, 144, 67, 16, 51, 35, 185, 28, 180, 132, 76, 71, 157, 91, 38, 80, 48, 31, 60, 108, 152, 123, 160, 49, 11, 63, 149, 116, 168, 95, 97, 127, 69, 161, 30, 187, 171, 2, 189, 141, 87, 45, 73, 135, 114, 181, 192, 158, 58, 84, 134, 176, 174, 150, 106, 89, 42, 151, 182, 57, 88, 78, 193, 153, 170, 159, 107, 130, 47, 147, 1, 169, 3, 50, 93
```

*Steepest, candidates k = 5, random start*, objective 80,992:

```
54, 9, 33, 36, 131, 84, 58, 181, 135, 45, 185, 53, 177, 144, 67, 16, 51, 35, 156, 180, 28, 102, 87, 141, 187, 189, 2, 171, 32, 161, 30, 148, 83, 123, 160, 97, 127, 69, 104, 129, 168, 116, 149, 63, 49, 60, 48, 80, 108, 152, 100, 162, 132, 76, 4, 91, 157, 71, 139, 112, 115, 175, 15, 39, 154, 186, 136, 24, 29, 178, 184, 164, 1, 3, 50, 147, 47, 93, 117, 130, 159, 146, 170, 78, 153, 107, 64, 57, 182, 111, 158, 134, 72, 176, 151, 89, 113, 106, 81, 174
```

*Steepest, candidates k = 10, random start*, objective 76,341:

```
170, 146, 159, 130, 47, 50, 3, 169, 1, 85, 81, 93, 113, 89, 106, 150, 151, 134, 72, 176, 174, 54, 33, 9, 164, 184, 178, 101, 29, 163, 136, 186, 39, 115, 112, 139, 16, 51, 132, 76, 71, 157, 91, 38, 80, 48, 31, 60, 116, 149, 63, 168, 119, 49, 108, 152, 160, 123, 90, 30, 97, 127, 69, 94, 129, 104, 92, 171, 2, 187, 141, 180, 28, 35, 102, 87, 25, 114, 135, 45, 185, 67, 144, 53, 179, 52, 177, 36, 131, 84, 58, 192, 158, 182, 57, 107, 88, 78, 193, 153
```

*Steepest, candidates k = 15, random start*, objective 73,426:

```
171, 69, 127, 97, 95, 168, 116, 149, 63, 49, 160, 83, 123, 152, 108, 60, 31, 7, 48, 80, 38, 91, 157, 71, 4, 76, 132, 180, 28, 102, 185, 35, 156, 51, 16, 67, 144, 52, 33, 9, 54, 131, 99, 36, 177, 179, 53, 140, 41, 84, 134, 72, 176, 174, 8, 142, 164, 186, 136, 184, 178, 29, 101, 147, 47, 50, 169, 1, 3, 85, 93, 106, 150, 151, 42, 89, 107, 130, 159, 146, 170, 153, 193, 78, 88, 64, 57, 182, 158, 58, 114, 135, 73, 45, 87, 141, 30, 187, 189, 2
```

*Steepest, candidates k = 20, random start*, objective 74,087:

```
185, 67, 144, 45, 140, 53, 179, 52, 177, 36, 131, 84, 58, 73, 135, 114, 181, 192, 158, 134, 176, 174, 150, 106, 89, 42, 151, 182, 57, 107, 88, 78, 153, 159, 130, 47, 37, 147, 21, 101, 55, 17, 29, 178, 184, 136, 186, 164, 1, 3, 50, 93, 85, 8, 54, 9, 33, 143, 16, 51, 4, 76, 132, 90, 83, 160, 123, 100, 71, 157, 91, 38, 80, 48, 31, 60, 108, 152, 49, 11, 63, 149, 116, 168, 97, 127, 69, 129, 104, 171, 2, 189, 187, 30, 141, 87, 28, 180, 156, 35
```

### Instance TSPB

*Steepest, edges, random start*, objective 50,200:

```
124, 64, 40, 60, 157, 45, 134, 175, 71, 155, 197, 132, 29, 6, 115, 170, 177, 125, 154, 140, 47, 38, 21, 176, 30, 183, 130, 191, 158, 65, 145, 28, 149, 13, 146, 37, 116, 147, 42, 121, 198, 96, 48, 156, 32, 89, 57, 185, 76, 162, 192, 54, 18, 187, 70, 190, 81, 94, 105, 61, 196, 114, 10, 127, 80, 129, 90, 153, 20, 14, 2, 74, 171, 99, 179, 87, 82, 51, 85, 59, 73, 167, 181, 152, 98, 151, 3, 184, 86, 46, 72, 92, 120, 133, 136, 172, 8, 117, 160, 69
```

*Steepest, candidates k = 5, random start*, objective 51,396:

```
65, 145, 28, 13, 146, 149, 158, 116, 147, 42, 121, 198, 96, 48, 89, 57, 86, 46, 72, 120, 133, 136, 172, 160, 69, 128, 151, 173, 184, 3, 75, 76, 162, 192, 54, 104, 77, 190, 70, 187, 169, 81, 94, 105, 61, 196, 114, 148, 10, 90, 129, 127, 80, 52, 153, 14, 2, 20, 74, 171, 99, 87, 82, 179, 67, 24, 34, 181, 167, 51, 85, 59, 40, 33, 64, 47, 38, 140, 154, 26, 125, 177, 170, 115, 97, 155, 71, 141, 60, 45, 134, 175, 62, 36, 197, 6, 29, 132, 103, 178
```

*Steepest, candidates k = 10, random start*, objective 50,192:

```
59, 85, 51, 82, 87, 179, 126, 88, 163, 99, 39, 171, 74, 20, 2, 14, 153, 90, 129, 127, 80, 192, 54, 78, 10, 114, 196, 61, 105, 94, 81, 169, 187, 70, 190, 57, 89, 156, 48, 96, 198, 121, 130, 191, 30, 183, 21, 38, 47, 140, 154, 97, 170, 177, 125, 26, 158, 149, 28, 145, 65, 132, 29, 6, 155, 71, 175, 134, 45, 157, 60, 40, 64, 124, 69, 160, 172, 136, 133, 8, 120, 72, 46, 122, 151, 184, 3, 135, 76, 104, 162, 66, 67, 31, 24, 34, 152, 181, 167, 73
```

*Steepest, candidates k = 15, random start*, objective 49,986:

```
171, 99, 67, 24, 34, 152, 181, 179, 87, 82, 167, 73, 51, 85, 59, 98, 151, 122, 173, 3, 184, 109, 117, 8, 120, 133, 136, 172, 160, 69, 64, 33, 40, 60, 157, 45, 134, 175, 71, 6, 29, 132, 103, 178, 65, 145, 28, 149, 13, 146, 37, 116, 158, 125, 170, 97, 154, 140, 47, 38, 21, 176, 30, 183, 130, 121, 198, 96, 48, 156, 89, 57, 72, 46, 86, 135, 76, 162, 192, 54, 187, 70, 190, 81, 94, 105, 61, 196, 114, 10, 78, 127, 80, 129, 90, 153, 20, 14, 2, 74
```

*Steepest, candidates k = 20, random start*, objective 50,081:

```
171, 99, 67, 24, 34, 152, 181, 179, 87, 82, 167, 73, 51, 85, 59, 98, 151, 122, 173, 3, 184, 109, 117, 8, 120, 133, 136, 172, 160, 69, 64, 33, 40, 71, 60, 45, 134, 175, 197, 6, 29, 132, 103, 178, 65, 145, 28, 149, 13, 146, 37, 116, 158, 125, 170, 97, 154, 140, 47, 38, 21, 176, 30, 183, 130, 121, 198, 96, 48, 156, 89, 57, 72, 46, 86, 135, 76, 162, 192, 54, 187, 70, 190, 81, 94, 105, 61, 196, 114, 10, 78, 127, 80, 129, 90, 153, 20, 14, 2, 74
```

## 6. Solution checker

All best solutions (the 4 new ones and the 16 from the previous assignments, for both instances) were checked with our checker (plot_and_check.py), which is separate from the solver. It recomputes the cycle length and the node costs from the coordinates. For the local search solutions it also checks by brute force that the solution is a local optimum: every neighbour is built explicitly and its objective is calculated from scratch. For the candidate methods the checker builds its own nearest lists and requires that no improving neighbour adds a new edge (u, v), where u was selected and v is on the list of u (local optimum of the candidate moves). It also reports whether the solution is a local optimum of the whole neighbourhood. The table shows the baseline and the new methods; all 16 solutions of the previous methods are also correct (results/check_report.txt).

| Instance | Method | Cycle length | Node costs | Obj. (checker) | Obj. (solver) | Result |
|---|---|---:|---:|---:|---:|---|
| TSPA | Steepest, edges, random start | 22,198 | 51,833 | 74,031 | 74,031 | correct, local optimum |
| TSPA | Steepest, candidates k = 5, random start | 24,637 | 56,355 | 80,992 | 80,992 | correct, local optimum of candidate moves (not of the whole neighbourhood) |
| TSPA | Steepest, candidates k = 10, random start | 23,745 | 52,596 | 76,341 | 76,341 | correct, local optimum of candidate moves (not of the whole neighbourhood) |
| TSPA | Steepest, candidates k = 15, random start | 21,357 | 52,069 | 73,426 | 73,426 | correct, local optimum of candidate moves (not of the whole neighbourhood) |
| TSPA | Steepest, candidates k = 20, random start | 22,915 | 51,172 | 74,087 | 74,087 | correct, local optimum of candidate moves, also of the whole neighbourhood |
| TSPB | Steepest, edges, random start | 19,506 | 30,694 | 50,200 | 50,200 | correct, local optimum |
| TSPB | Steepest, candidates k = 5, random start | 20,240 | 31,156 | 51,396 | 51,396 | correct, local optimum of candidate moves (not of the whole neighbourhood) |
| TSPB | Steepest, candidates k = 10, random start | 19,172 | 31,020 | 50,192 | 50,192 | correct, local optimum of candidate moves, also of the whole neighbourhood |
| TSPB | Steepest, candidates k = 15, random start | 19,965 | 30,021 | 49,986 | 49,986 | correct, local optimum of candidate moves (not of the whole neighbourhood) |
| TSPB | Steepest, candidates k = 20, random start | 19,985 | 30,096 | 50,081 | 50,081 | correct, local optimum of candidate moves (not of the whole neighbourhood) |

All 40 solutions are feasible and the objectives match. All local search solutions are local optima of their own neighbourhood, and no candidate move improves any candidate solution. 6 of the 8 candidate solutions are not local optima of the whole neighbourhood, which is expected: some improving move that does not add a candidate edge still exists.

## 7. Source code

https://github.com/Laskya/Evolutionary-Computation-PUT/tree/main/task4

## 8. Conclusions

**Summary of the best results.** The table compares the steepest local search with candidate moves with the baseline.

| Instance | Best minimum (candidates) | Best average (candidates) | Baseline (min / av) | Best average of all methods |
|---|---|---|---|---|
| TSPA | 73,426 (k = 15) | 76,671.1 (k = 20) | 74,031 / 76,379.9 | 72,983.7 (Greedy, edges, greedy start) |
| TSPB | 49,986 (k = 15) | 52,597.1 (k = 15) | 50,200 / 52,675.0 | 52,597.1 (Steepest, candidates k = 15, random start) |

**Time.** The candidate moves do what they should: the steepest local search is much faster. With k = 10 one run takes 1.09 ms on TSPA and 1.12 ms on TSPB instead of 5.73 and 5.72 ms, so it is about 5 times faster. The number of evaluated moves falls more, about 8.7 times (from about 1.97 million to about 0.23 million per run). The time falls less than the number of evaluations for two reasons. First, the parts of a run that do not depend on it stay the same: the start solution, the reversals of parts of the cycle and the final check of the objective. Second, a candidate move is reached through the nearest list and the pos array, so one evaluation is a bit more expensive than in the simple double loop of the baseline. The number of iterations hardly changes (124.8 against 131.8 on TSPA), so almost all of the gain comes from cheaper iterations. The time grows almost linearly with k (0.56, 1.09, 1.72 and 2.38 ms on TSPA).

**Quality depends on the instance.** On TSPB the candidate moves cost almost nothing: with k = 10 the average is only 0.2% worse than the baseline, and with k = 15 and k = 20 it is even 0.1% better (52,597.1 for k = 15 is the best average of all methods on TSPB). Differences this small are below the spread between runs, so we would not say that the candidate version is really better. On TSPA k = 10 is 4.9% worse in the average, and k = 5 is clearly too small on both instances (+13.1% on TSPA, +2.7% on TSPB).

**Why TSPA loses more.** We think the reason is the cost in the "nearest" criterion. The coordinates of the two instances have a similar scale (the 10th geometrically nearest node is on average about 390 away in both), but the costs on TSPA are about twice as high (on average 971 against 519 on TSPB). So on TSPA the term c[b] matters more, and the nearest list of a node contains cheap nodes that are not always close to it: of its 10 nodes on average only 3.6 are also among the 10 geometrically nearest ones (5.0 on TSPB). In the best baseline solution, 92 of the 100 edges are candidate edges for k = 10 on TSPA, but 98 of 100 on TSPB. Good solutions of TSPA use more edges that are not on the lists, and the candidate search cannot add them, so it stops earlier in a worse local optimum. For k = 15 and k = 20 the lists cover 97 and 99 of these edges on TSPA, and the averages are close to the baseline again.

**Choice of k.** It is a trade-off between time and quality. We would choose k = 15: it is about 3.3 times faster than the baseline, its average is only 1.5% worse on TSPA and the same as the baseline on TSPB, and it gave the best minimum of all random-start methods on both instances (73,426 and 49,986). k = 10 is a good choice when time matters most and the costs do not dominate the distances, as on TSPB.

**Comparison with assignment 3.** The steepest search from a random start was the slowest local search. With k = 15 it is now as fast as the greedy local search with two edges exchange from a random start (1.7 ms against 1.8-1.9 ms), and the quality is similar: a little worse on TSPA (77,539.9 against 76,231.4) and a little better on TSPB (52,597.1 against 53,142.7). On TSPA the local search from the greedy start is still clearly the best (about 73,000 in the average). On TSPB the candidate search from random starts is better in the average than the steepest search from the greedy start (53,091.3), as the baseline already was in assignment 3.

**Limits.** We tested only k = 5, 10, 15, 20 and only one definition of the nearest nodes (D + c, as in the assignment). k was chosen on the same two instances that we report, so the choice is slightly optimistic. The times come from one machine, and the speed-up also depends on the implementation (for example, the baseline does not reuse move evaluations from previous iterations). Both versions stop in the first local optimum, so their results depend strongly on the start; candidate moves make it cheaper to run more starts in the same time.
