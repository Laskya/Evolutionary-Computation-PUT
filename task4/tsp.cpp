#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <random>
#include <climits>
#include <iomanip>
#include <chrono>
using namespace std;

int n, K;
vector<vector<int>> d;
vector<int> cost;

void readData(string file)
{
    ifstream in(file);
    vector<int> x, y;
    string line;
    while (getline(in, line))
    {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.empty())
            continue;
        for (int i = 0; i < line.size(); i++)
            if (line[i] == ';')
                line[i] = ' ';
        stringstream ss(line);
        int a, b, c;
        ss >> a >> b >> c;
        x.push_back(a);
        y.push_back(b);
        cost.push_back(c);
    }
    n = x.size();
    K = (n + 1) / 2;
    d.assign(n, vector<int>(n, 0));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
        {
            double dx = x[i] - x[j];
            double dy = y[i] - y[j];
            d[i][j] = (int)round(sqrt(dx * dx + dy * dy));
        }
}

long long objective(vector<int> &sol)
{
    long long sum = 0;
    int m = sol.size();
    for (int i = 0; i < m; i++)
    {
        sum += d[sol[i]][sol[(i + 1) % m]];
        sum += cost[sol[i]];
    }
    return sum;
}

bool correct(vector<int> &sol)
{
    if (sol.size() != K)
        return false;
    vector<bool> seen(n, false);
    for (int i = 0; i < sol.size(); i++)
    {
        if (sol[i] < 0 || sol[i] >= n || seen[sol[i]])
            return false;
        seen[sol[i]] = true;
    }
    return true;
}

// Zadanie 1

vector<int> randomSolution(mt19937 &gen)
{
    vector<int> p(n);
    iota(p.begin(), p.end(), 0);
    shuffle(p.begin(), p.end(), gen);
    p.resize(K);
    return p;
}

vector<int> nnEnd(int start)
{
    vector<int> path;
    vector<bool> used(n, false);
    path.push_back(start);
    used[start] = true;
    while (path.size() < K)
    {
        int last = path.back();
        int bestNode = -1;
        int bestVal = INT_MAX;
        for (int v = 0; v < n; v++)
        {
            if (used[v])
                continue;
            int val = d[last][v] + cost[v];
            if (val < bestVal)
            {
                bestVal = val;
                bestNode = v;
            }
        }
        path.push_back(bestNode);
        used[bestNode] = true;
    }
    return path;
}

vector<int> nnAny(int start)
{
    vector<int> path;
    vector<bool> used(n, false);
    path.push_back(start);
    used[start] = true;
    while (path.size() < K)
    {
        int m = path.size();
        int bestNode = -1;
        int bestPos = -1;
        int bestVal = INT_MAX;
        for (int v = 0; v < n; v++)
        {
            if (used[v])
                continue;
            int val = d[v][path[0]] + cost[v];
            if (val < bestVal)
            {
                bestVal = val;
                bestNode = v;
                bestPos = 0;
            }
            for (int i = 0; i < m - 1; i++)
            {
                val = d[path[i]][v] + d[v][path[i + 1]] - d[path[i]][path[i + 1]] + cost[v];
                if (val < bestVal)
                {
                    bestVal = val;
                    bestNode = v;
                    bestPos = i + 1;
                }
            }
            val = d[path[m - 1]][v] + cost[v];
            if (val < bestVal)
            {
                bestVal = val;
                bestNode = v;
                bestPos = m;
            }
        }
        path.insert(path.begin() + bestPos, bestNode);
        used[bestNode] = true;
    }
    return path;
}

vector<int> greedyCycle(int start)
{
    vector<int> cycle;
    vector<bool> used(n, false);
    cycle.push_back(start);
    used[start] = true;
    while (cycle.size() < K)
    {
        int m = cycle.size();
        int bestNode = -1;
        int bestPos = -1;
        int bestVal = INT_MAX;
        for (int v = 0; v < n; v++)
        {
            if (used[v])
                continue;
            for (int i = 0; i < m; i++)
            {
                int a = cycle[i];
                int b = cycle[(i + 1) % m];
                int val = d[a][v] + d[v][b] - d[a][b] + cost[v];
                if (val < bestVal)
                {
                    bestVal = val;
                    bestNode = v;
                    bestPos = i + 1;
                }
            }
        }
        cycle.insert(cycle.begin() + bestPos, bestNode);
        used[bestNode] = true;
    }
    return cycle;
}

// Zadanie 2

struct Choice
{
    int node;
    int pos;
    int best;
    int regret;
};

bool better(const Choice &c, const Choice &cur, double wr, double wc)
{
    if (cur.node == -1)
        return true;
    if (wc == 0.0)
    {
        if (c.regret != cur.regret)
            return c.regret > cur.regret;
        return c.best < cur.best;
    }
    double sc = wr * c.regret - wc * c.best;
    double sb = wr * cur.regret - wc * cur.best;
    return sc > sb;
}

vector<int> nnAnyRegret(int start, double wr, double wc)
{
    vector<int> path;
    vector<bool> used(n, false);
    path.push_back(start);
    used[start] = true;
    while (path.size() < K)
    {
        int m = path.size();
        Choice cur = {-1, -1, 0, 0};
        for (int v = 0; v < n; v++)
        {
            if (used[v])
                continue;
            int b1 = INT_MAX, b2 = INT_MAX, p1 = -1;
            for (int pos = 0; pos <= m; pos++)
            {
                int val;
                if (pos == 0)
                    val = d[v][path[0]] + cost[v];
                else if (pos == m)
                    val = d[path[m - 1]][v] + cost[v];
                else
                    val = d[path[pos - 1]][v] + d[v][path[pos]] - d[path[pos - 1]][path[pos]] + cost[v];
                if (val < b1)
                {
                    b2 = b1;
                    b1 = val;
                    p1 = pos;
                }
                else if (val < b2)
                    b2 = val;
            }
            Choice c = {v, p1, b1, b2 - b1};
            if (better(c, cur, wr, wc))
                cur = c;
        }
        path.insert(path.begin() + cur.pos, cur.node);
        used[cur.node] = true;
    }
    return path;
}

vector<int> greedyCycleRegret(int start, double wr, double wc)
{
    vector<int> cycle;
    vector<bool> used(n, false);
    cycle.push_back(start);
    used[start] = true;
    while (cycle.size() < K)
    {
        int m = cycle.size();
        Choice cur = {-1, -1, 0, 0};
        for (int v = 0; v < n; v++)
        {
            if (used[v])
                continue;
            int b1 = INT_MAX, b2 = INT_MAX, p1 = -1;
            for (int i = 0; i < m; i++)
            {
                int a = cycle[i];
                int b = cycle[(i + 1) % m];
                int val = d[a][v] + d[v][b] - d[a][b] + cost[v];
                if (val < b1)
                {
                    b2 = b1;
                    b1 = val;
                    p1 = i + 1;
                }
                else if (val < b2)
                    b2 = val;
            }
            int regret = (b2 == INT_MAX) ? 0 : b2 - b1;
            Choice c = {v, p1, b1, regret};
            if (better(c, cur, wr, wc))
                cur = c;
        }
        cycle.insert(cycle.begin() + cur.pos, cur.node);
        used[cur.node] = true;
    }
    return cycle;
}


// Zadanie 3

inline int prv(int i) { return i == 0 ? K - 1 : i - 1; }
inline int nxt(int i) { return i == K - 1 ? 0 : i + 1; }

inline int deltaInter(const vector<int> &s, int i, int x)
{
    int a = s[prv(i)], b = s[i], c = s[nxt(i)];
    return d[a][x] + d[x][c] - d[a][b] - d[b][c] + cost[x] - cost[b];
}

inline int deltaNodes(const vector<int> &s, int i, int j)
{
    int u = s[i], v = s[j];
    if (j == i + 1)
    {
        int pu = s[prv(i)], nv = s[nxt(j)];
        return d[pu][v] + d[u][nv] - d[pu][u] - d[v][nv];
    }
    if (i == 0 && j == K - 1)
    {
        int pv = s[j - 1], nu = s[1];
        return d[pv][u] + d[v][nu] - d[pv][v] - d[u][nu];
    }
    int pu = s[prv(i)], nu = s[nxt(i)], pv = s[prv(j)], nv = s[nxt(j)];
    return d[pu][v] + d[v][nu] + d[pv][u] + d[u][nv] - d[pu][u] - d[u][nu] - d[pv][v] - d[v][nv];
}

inline int deltaEdges(const vector<int> &s, int i, int j)
{
    int a = s[i], b = s[i + 1], c = s[j], e = s[nxt(j)];
    return d[a][c] + d[b][e] - d[a][b] - d[c][e];
}

struct LSResult
{
    long long iterations;
    long long evaluated;
    bool consistent;
};

LSResult localSearch(vector<int> &solution, bool steepest, bool edges, mt19937 &gen)
{
    long long value = objective(solution);
    vector<bool> selected(n, false);
    for (int node : solution)
        selected[node] = true;
    vector<int> unselected;
    for (int node = 0; node < n; node++)
        if (!selected[node])
            unselected.push_back(node);
    const int unselectedCount = unselected.size();

    vector<pair<int, int>> intraMoves;
    for (int first = 0; first < K; first++)
        for (int second = first + 1; second < K; second++)
        {
            if (edges && (second == first + 1 || (first == 0 && second == K - 1)))
                continue;
            intraMoves.push_back({first, second});
        }

    const int interCount = K * unselectedCount;
    const int moveCount = interCount + intraMoves.size();
    vector<int> moveOrder;
    if (!steepest)
    {
        moveOrder.resize(moveCount);
        iota(moveOrder.begin(), moveOrder.end(), 0);
    }

    LSResult result = {0, 0, true};
    auto evaluateMove = [&](int moveIndex, int &first, int &second) -> int
    {
        if (moveIndex < interCount)
        {
            first = moveIndex / unselectedCount;
            second = moveIndex % unselectedCount;
            return deltaInter(solution, first, unselected[second]);
        }
        first = intraMoves[moveIndex - interCount].first;
        second = intraMoves[moveIndex - interCount].second;
        return edges ? deltaEdges(solution, first, second) : deltaNodes(solution, first, second);
    };
    auto applyMove = [&](int moveIndex, int first, int second)
    {
        if (moveIndex < interCount)
            swap(solution[first], unselected[second]);
        else if (edges)
            reverse(solution.begin() + first + 1, solution.begin() + second + 1);
        else
            swap(solution[first], solution[second]);
    };

    while (true)
    {
        int bestMove = -1, bestFirst = 0, bestSecond = 0, bestDelta = 0;
        if (steepest)
        {
            for (int moveIndex = 0; moveIndex < moveCount; moveIndex++)
            {
                int first, second;
                int delta = evaluateMove(moveIndex, first, second);
                if (delta < bestDelta)
                {
                    bestDelta = delta;
                    bestMove = moveIndex;
                    bestFirst = first;
                    bestSecond = second;
                }
            }
            result.evaluated += moveCount;
        }
        else
        {
            for (int position = 0; position < moveCount; position++)
            {
                int randomPosition = position + (int)(gen() % (unsigned)(moveCount - position));
                swap(moveOrder[position], moveOrder[randomPosition]);
                int first, second;
                int delta = evaluateMove(moveOrder[position], first, second);
                result.evaluated++;
                if (delta < 0)
                {
                    bestDelta = delta;
                    bestMove = moveOrder[position];
                    bestFirst = first;
                    bestSecond = second;
                    break;
                }
            }
        }
        if (bestMove < 0)
            break;
        applyMove(bestMove, bestFirst, bestSecond);
        value += bestDelta;
        result.iterations++;
    }
    result.consistent = (value == objective(solution));
    return result;
}

// Zadanie 4

const int MAXCAND = 20;
vector<vector<int>> nearest;

// nearest[a] = the other nodes sorted by d(a, b) + cost(b), only the first MAXCAND are kept
void computeNearest()
{
    nearest.assign(n, vector<int>());
    for (int a = 0; a < n; a++)
    {
        for (int b = 0; b < n; b++)
            if (b != a)
                nearest[a].push_back(b);
        stable_sort(nearest[a].begin(), nearest[a].end(), [&](int x, int y)
                    { return d[a][x] + cost[x] < d[a][y] + cost[y]; });
        nearest[a].resize(min(MAXCAND, (int)nearest[a].size()));
    }
}

// Steepest local search (inter-route exchange + two-edges exchange) that evaluates only
// the moves introducing a candidate edge (a, b), where a is selected and b is one of the
// k nearest nodes of a.
LSResult candidateLocalSearch(vector<int> &solution, int k)
{
    long long value = objective(solution);
    vector<int> pos(n, -1);
    for (int i = 0; i < K; i++)
        pos[solution[i]] = i;

    LSResult result = {0, 0, true};
    while (true)
    {
        bool bestInter = false;
        int bestFirst = -1, bestSecond = 0, bestDelta = 0;
        for (int i = 0; i < K; i++)
        {
            int a = solution[i];
            for (int c = 0; c < k; c++)
            {
                int b = nearest[a][c];
                if (pos[b] >= 0)
                {
                    // (a, next a), (b, next b) -> (a, b), (next a, next b)
                    // (prev a, a), (prev b, b) -> (prev a, prev b), (a, b)
                    int j = pos[b];
                    int starts[2][2] = {{i, j}, {prv(i), prv(j)}};
                    for (int t = 0; t < 2; t++)
                    {
                        int first = min(starts[t][0], starts[t][1]);
                        int second = max(starts[t][0], starts[t][1]);
                        if (second == first + 1 || (first == 0 && second == K - 1))
                            continue;
                        int delta = deltaEdges(solution, first, second);
                        result.evaluated++;
                        if (delta < bestDelta)
                        {
                            bestDelta = delta;
                            bestInter = false;
                            bestFirst = first;
                            bestSecond = second;
                        }
                    }
                }
                else
                {
                    // b replaces next a or prev a, so the edge (a, b) is introduced
                    int places[2] = {nxt(i), prv(i)};
                    for (int t = 0; t < 2; t++)
                    {
                        int delta = deltaInter(solution, places[t], b);
                        result.evaluated++;
                        if (delta < bestDelta)
                        {
                            bestDelta = delta;
                            bestInter = true;
                            bestFirst = places[t];
                            bestSecond = b;
                        }
                    }
                }
            }
        }
        if (bestFirst < 0)
            break;
        if (bestInter)
        {
            pos[solution[bestFirst]] = -1;
            solution[bestFirst] = bestSecond;
            pos[bestSecond] = bestFirst;
        }
        else
        {
            reverse(solution.begin() + bestFirst + 1, solution.begin() + bestSecond + 1);
            for (int p = bestFirst + 1; p <= bestSecond; p++)
                pos[solution[p]] = p;
        }
        value += bestDelta;
        result.iterations++;
    }
    result.consistent = (value == objective(solution));
    return result;
}

// Eksperyment

const int NBASE = 8, NLS = 8, NCAND = 4, M = NBASE + NLS + NCAND;
const int candK[NCAND] = {5, 10, 15, 20};
string methods[M] = {"random", "nn_end", "nn_any", "greedy_cycle",
                     "nn_any_regret", "nn_any_weighted", "greedy_cycle_regret", "greedy_cycle_weighted",
                     "ls_steepest_nodes_random", "ls_steepest_nodes_greedy",
                     "ls_steepest_edges_random", "ls_steepest_edges_greedy",
                     "ls_greedy_nodes_random", "ls_greedy_nodes_greedy",
                     "ls_greedy_edges_random", "ls_greedy_edges_greedy",
                     "ls_candidates_5_random", "ls_candidates_10_random",
                     "ls_candidates_15_random", "ls_candidates_20_random"};

typedef chrono::steady_clock Clock;
double msSince(Clock::time_point t0)
{
    return chrono::duration<double, milli>(Clock::now() - t0).count();
}

vector<int> greedyStart(const string &which, int start)
{
    if (which == "nn_any_weighted")
        return nnAnyRegret(start, 0.5, 0.5);
    return greedyCycleRegret(start, 0.5, 0.5);
}

int main(int argc, char **argv)
{
    if (argc < 5)
    {
        cout << "usage: " << argv[0] << " data.csv name outputFolder greedy_cycle_weighted|nn_any_weighted" << endl;
        return 1;
    }
    string file = argv[1], name = argv[2], folder = argv[3], startHeur = argv[4];
    const int RUNS = 200;

    readData(file);
    cout << "Instance " << name << " (n=" << n << ", K=" << K << "), greedy start = " << startHeur << endl;
    auto tNearest = Clock::now();
    computeNearest();
    cout << "nearest lists computed in " << fixed << setprecision(3) << msSince(tNearest) << " ms" << endl;

    long long best[M], worst[M];
    double sum[M], tsum[M], tmin[M], tmax[M], itSum[M], evSum[M];
    vector<int> bestSol[M];
    int inconsistent = 0, incorrect = 0;
    for (int m = 0; m < M; m++)
    {
        best[m] = LLONG_MAX;
        worst[m] = 0;
        sum[m] = tsum[m] = itSum[m] = evSum[m] = 0;
        tmin[m] = 1e18;
        tmax[m] = 0;
    }

    mt19937 gen(42);
    vector<vector<int>> rnd(RUNS);
    vector<double> rndTime(RUNS);
    for (int r = 0; r < RUNS; r++)
    {
        auto t0 = Clock::now();
        rnd[r] = randomSolution(gen);
        rndTime[r] = msSince(t0);
    }
    mt19937 lsGen(2024);

    auto record = [&](int m, vector<int> &sol, double ms)
    {
        if (!correct(sol))
            incorrect++;
        long long val = objective(sol);
        if (val < best[m])
        {
            best[m] = val;
            bestSol[m] = sol;
        }
        worst[m] = max(worst[m], val);
        sum[m] += val;
        tsum[m] += ms;
        tmin[m] = min(tmin[m], ms);
        tmax[m] = max(tmax[m], ms);
    };

    for (int run = 0; run < RUNS; run++)
    {
        int s = run % n;
        vector<int> sol;
        auto t0 = Clock::now();

        sol = rnd[run];
        record(0, sol, rndTime[run]);
        t0 = Clock::now(); sol = nnEnd(s);                      record(1, sol, msSince(t0));
        t0 = Clock::now(); sol = nnAny(s);                      record(2, sol, msSince(t0));
        t0 = Clock::now(); sol = greedyCycle(s);                record(3, sol, msSince(t0));
        t0 = Clock::now(); sol = nnAnyRegret(s, 1.0, 0.0);      record(4, sol, msSince(t0));
        t0 = Clock::now(); sol = nnAnyRegret(s, 0.5, 0.5);      record(5, sol, msSince(t0));
        t0 = Clock::now(); sol = greedyCycleRegret(s, 1.0, 0.0); record(6, sol, msSince(t0));
        t0 = Clock::now(); sol = greedyCycleRegret(s, 0.5, 0.5); record(7, sol, msSince(t0));

        int m = NBASE;
        for (int greedyLS = 0; greedyLS < 2; greedyLS++)
            for (int edges = 0; edges < 2; edges++)
                for (int gstart = 0; gstart < 2; gstart++, m++)
                {
                    t0 = Clock::now();
                    vector<int> x;
                    if (gstart == 0)
                        x = rnd[run];
                    else
                        x = greedyStart(startHeur, s);
                    LSResult r = localSearch(x, greedyLS == 0, edges == 1, lsGen);
                    double ms = msSince(t0) + (gstart == 0 ? rndTime[run] : 0.0);
                    if (!r.consistent)
                        inconsistent++;
                    itSum[m] += r.iterations;
                    evSum[m] += r.evaluated;
                    record(m, x, ms);
                }

        for (int c = 0; c < NCAND; c++, m++)
        {
            t0 = Clock::now();
            vector<int> x = rnd[run];
            LSResult r = candidateLocalSearch(x, candK[c]);
            double ms = msSince(t0) + rndTime[run];
            if (!r.consistent)
                inconsistent++;
            itSum[m] += r.iterations;
            evSum[m] += r.evaluated;
            record(m, x, ms);
        }
    }

    cout << "incorrect solutions: " << incorrect << ", delta/objective mismatches: " << inconsistent << endl;
    cout << left << setw(28) << "method" << right << setw(9) << "min" << setw(9) << "max" << setw(11) << "avg"
         << setw(10) << "t avg" << setw(9) << "iters" << setw(11) << "evals" << endl;
    ofstream stats(folder + "/" + name + "_stats.csv");
    stats << "method,min,max,avg,t_min_ms,t_max_ms,t_avg_ms,avg_iterations,avg_evaluated_moves" << endl;
    for (int m = 0; m < M; m++)
    {
        cout << left << setw(28) << methods[m] << right << setw(9) << best[m] << setw(9) << worst[m]
             << setw(11) << fixed << setprecision(1) << sum[m] / RUNS << setw(10) << setprecision(3) << tsum[m] / RUNS
             << setw(9) << setprecision(1) << itSum[m] / RUNS << setw(11) << setprecision(0) << evSum[m] / RUNS << endl;
        stats << methods[m] << "," << best[m] << "," << worst[m] << "," << fixed << setprecision(2) << sum[m] / RUNS
              << "," << setprecision(4) << tmin[m] << "," << tmax[m] << "," << tsum[m] / RUNS << ","
              << setprecision(2) << itSum[m] / RUNS << "," << evSum[m] / RUNS << endl;
        ofstream out(folder + "/" + name + "_" + methods[m] + ".sol");
        out << best[m] << endl;
        for (size_t i = 0; i < bestSol[m].size(); i++)
            out << (i ? " " : "") << bestSol[m][i];
        out << endl;
    }
    return 0;
}
