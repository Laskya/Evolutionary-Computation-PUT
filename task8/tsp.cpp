// Assignment 8: global convexity tests (fitness-distance correlation of local optima).
// For every instance: 1000 local optima of the greedy local search started from random solutions
// (inter-route node exchange + two edges exchange, moves browsed in random order, first improvement),
// then the similarity of every optimum (common undirected edges, common selected nodes) to
//   (a) the average over all other optima, (b) the best of the 1000 optima, (c) a very good reference (ILS).
// Build: g++ -O2 -std=c++17 -Wall -Wextra -o tsp tsp.cpp
// Usage: ./tsp TSPA.csv TSPB.csv reference_dir results_dir
//   reference_dir contains TSPA_ils.sol and TSPB_ils.sol (first line objective, second line nodes)
//   results_dir gets <inst>_optima.csv and <inst>_info.txt
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
using namespace std;
typedef long long ll;
typedef chrono::steady_clock Clock;

static const int MAXN = 256;
static const int NOPT = 1000; // number of local optima per instance
static const unsigned SEED0 = 8000; // optimum r starts from mt19937(SEED0 + r)
int n, K;
int D[MAXN][MAXN];
int cst[MAXN];

inline int nx(int i) { return i + 1 == K ? 0 : i + 1; }
inline int pv(int i) { return i == 0 ? K - 1 : i - 1; }

// ------------------------------------------------------------------ instance
void readInstance(const string &path)
{
    ifstream in(path);
    if (!in) { fprintf(stderr, "cannot open %s\n", path.c_str()); exit(1); }
    string line;
    vector<int> x, y, c;
    while (getline(in, line))
    {
        for (auto &ch : line) if (ch == ';') ch = ' ';
        stringstream ss(line);
        int a, b, cc;
        if (!(ss >> a >> b >> cc)) continue;
        x.push_back(a); y.push_back(b); c.push_back(cc);
    }
    n = x.size();
    K = (n + 1) / 2;
    for (int i = 0; i < n; i++)
    {
        cst[i] = c[i];
        for (int j = 0; j < n; j++)
        {
            double dx = x[i] - x[j], dy = y[i] - y[j];
            D[i][j] = (int)floor(sqrt(dx * dx + dy * dy) + 0.5); // mathematical rounding
        }
    }
}

ll objectiveOf(const vector<int> &sol)
{
    ll sum = 0;
    int m = sol.size();
    for (int i = 0; i < m; i++) sum += D[sol[i]][sol[(i + 1) % m]] + cst[sol[i]];
    return sum;
}

bool isValid(const vector<int> &sol)
{
    if ((int)sol.size() != K) return false;
    vector<char> seen(n, 0);
    for (int v : sol)
    {
        if (v < 0 || v >= n || seen[v]) return false;
        seen[v] = 1;
    }
    return true;
}

vector<int> randomSolution(mt19937 &gen)
{
    vector<int> p(n);
    iota(p.begin(), p.end(), 0);
    shuffle(p.begin(), p.end(), gen);
    p.resize(K);
    return p;
}

// ------------------------------------------------------------------ greedy local search (task3, ls_greedy_edges_random)
// replace the node on position i by the not selected node x
inline int deltaInter(const vector<int> &s, int i, int x)
{
    int a = s[pv(i)], b = s[i], c = s[nx(i)];
    return D[a][x] + D[x][c] - D[a][b] - D[b][c] + cst[x] - cst[b];
}

// edges (s[i], s[i+1]) and (s[j], s[nx(j)]), i < j, replaced by (s[i], s[j]) and (s[i+1], s[nx(j)])
inline int deltaEdges(const vector<int> &s, int i, int j)
{
    int a = s[i], b = s[i + 1], c = s[j], e = s[nx(j)];
    return D[a][c] + D[b][e] - D[a][b] - D[c][e];
}

// First improvement, all moves of both neighbourhoods in one random order (partial Fisher-Yates).
// Returns the number of applied moves; the tracked objective is checked by the caller.
ll greedyLocalSearch(vector<int> &s, mt19937 &gen)
{
    vector<char> sel(n, 0);
    for (int v : s) sel[v] = 1;
    vector<int> uns;
    for (int v = 0; v < n; v++) if (!sel[v]) uns.push_back(v);
    const int U = uns.size();
    vector<pair<int, int>> intra;
    for (int i = 0; i < K; i++)
        for (int j = i + 1; j < K; j++)
            if (!(j == i + 1 || (i == 0 && j == K - 1))) intra.push_back({i, j});
    const int interCount = K * U;
    const int moveCount = interCount + (int)intra.size();
    vector<int> order(moveCount);
    iota(order.begin(), order.end(), 0);

    ll moves = 0;
    while (true)
    {
        int found = -1, f = 0, g = 0;
        for (int pos = 0; pos < moveCount; pos++)
        {
            int r = pos + (int)(gen() % (unsigned)(moveCount - pos));
            swap(order[pos], order[r]);
            int mv = order[pos], a, b, delta;
            if (mv < interCount) { a = mv / U; b = mv % U; delta = deltaInter(s, a, uns[b]); }
            else { a = intra[mv - interCount].first; b = intra[mv - interCount].second; delta = deltaEdges(s, a, b); }
            if (delta < 0) { found = mv; f = a; g = b; break; }
        }
        if (found < 0) break;
        if (found < interCount) swap(s[f], uns[g]);
        else reverse(s.begin() + f + 1, s.begin() + g + 1);
        moves++;
    }
    return moves;
}

// Independent check: every neighbour is built explicitly and its objective is calculated from scratch.
bool isLocalOptimum(const vector<int> &s)
{
    ll cur = objectiveOf(s);
    vector<char> sel(n, 0);
    for (int v : s) sel[v] = 1;
    vector<int> t;
    for (int i = 0; i < K; i++)
        for (int x = 0; x < n; x++)
            if (!sel[x])
            {
                t = s; t[i] = x;
                if (objectiveOf(t) < cur) return false;
            }
    for (int i = 0; i < K; i++)
        for (int j = i + 1; j < K; j++)
        {
            t = s; reverse(t.begin() + i + 1, t.begin() + j + 1);
            if (objectiveOf(t) < cur) return false;
        }
    return true;
}

// ------------------------------------------------------------------ similarity
struct Sol
{
    vector<int> cyc;
    vector<char> in;     // in[v]: v is selected
    vector<int> nb[2];   // the two cycle neighbours of a selected node, -1 otherwise
    explicit Sol(const vector<int> &c) : cyc(c), in(n, 0)
    {
        nb[0].assign(n, -1); nb[1].assign(n, -1);
        for (int i = 0; i < K; i++)
        {
            int v = cyc[i];
            in[v] = 1;
            nb[0][v] = cyc[pv(i)];
            nb[1][v] = cyc[nx(i)];
        }
    }
    bool hasEdge(int u, int v) const { return nb[0][u] == v || nb[1][u] == v; }
};

// number of common undirected edges and of common selected nodes
void common(const Sol &a, const Sol &b, int &edges, int &nodes)
{
    edges = nodes = 0;
    for (int i = 0; i < K; i++)
    {
        int u = a.cyc[i];
        if (b.in[u]) nodes++;
        if (b.hasEdge(u, a.cyc[nx(i)])) edges++;
    }
}

vector<int> readReference(const string &path)
{
    ifstream in(path);
    if (!in) { fprintf(stderr, "cannot open %s\n", path.c_str()); exit(1); }
    ll stated;
    in >> stated;
    vector<int> sol;
    int v;
    while (in >> v) sol.push_back(v);
    if (!isValid(sol)) { fprintf(stderr, "%s: not a valid solution\n", path.c_str()); exit(1); }
    if (objectiveOf(sol) != stated)
    {
        fprintf(stderr, "%s: stated objective %lld, recomputed %lld\n", path.c_str(), stated, objectiveOf(sol));
        exit(1);
    }
    return sol;
}

void runInstance(const string &name, const string &csv, const string &refDir, const string &outDir)
{
    readInstance(csv);
    vector<int> refCycle = readReference(refDir + "/" + name + "_ils.sol");
    Sol ref(refCycle);

    auto t0 = Clock::now();
    vector<vector<int>> opt(NOPT);
    vector<ll> obj(NOPT);
    ll totalMoves = 0;
    int best = 0;
    for (int r = 0; r < NOPT; r++)
    {
        mt19937 gen(SEED0 + r);
        vector<int> s = randomSolution(gen);
        totalMoves += greedyLocalSearch(s, gen);
        if (!isValid(s)) { fprintf(stderr, "%s optimum %d is not a valid cycle\n", name.c_str(), r); exit(1); }
        opt[r] = s;
        obj[r] = objectiveOf(s);
        if (obj[r] < obj[best]) best = r;
    }
    double msLS = chrono::duration<double, milli>(Clock::now() - t0).count();

    int notLocal = 0;
    for (int r = 0; r < NOPT; r++) if (!isLocalOptimum(opt[r])) notLocal++;
    if (notLocal) { fprintf(stderr, "%s: %d optima are not local optima\n", name.c_str(), notLocal); exit(1); }

    vector<Sol> S;
    for (int r = 0; r < NOPT; r++) S.emplace_back(opt[r]);
    vector<ll> sumE(NOPT, 0), sumN(NOPT, 0);
    for (int i = 0; i < NOPT; i++)
        for (int j = i + 1; j < NOPT; j++)
        {
            int e, v;
            common(S[i], S[j], e, v);
            sumE[i] += e; sumE[j] += e;
            sumN[i] += v; sumN[j] += v;
        }

    ofstream out(outDir + "/" + name + "_optima.csv");
    out << "id;objective;avg_edges;avg_nodes;best_edges;best_nodes;ref_edges;ref_nodes;nodes\n";
    out.setf(ios::fixed);
    out.precision(4);
    int dupBest = 0, dupRef = 0;
    for (int i = 0; i < NOPT; i++)
    {
        int be, bn, re, rn;
        common(S[i], S[best], be, bn);
        common(S[i], ref, re, rn);
        if (i != best && be == K) dupBest++;
        if (re == K) dupRef++;
        out << i << ';' << obj[i] << ';' << (double)sumE[i] / (NOPT - 1) << ';' << (double)sumN[i] / (NOPT - 1) << ';'
            << be << ';' << bn << ';' << re << ';' << rn << ';';
        for (int k = 0; k < K; k++) out << (k ? " " : "") << opt[i][k];
        out << '\n';
    }

    ll mn = *min_element(obj.begin(), obj.end()), mx = *max_element(obj.begin(), obj.end());
    double avg = accumulate(obj.begin(), obj.end(), 0.0) / NOPT;
    ofstream info(outDir + "/" + name + "_info.txt");
    info << "optima=" << NOPT << "\nbest_index=" << best << "\nbest_objective=" << obj[best]
         << "\navg_objective=" << avg << "\nworst_objective=" << mx
         << "\nreference_objective=" << objectiveOf(refCycle)
         << "\nidentical_to_best_other_than_itself=" << dupBest << "\nidentical_to_reference=" << dupRef
         << "\navg_moves_per_local_search=" << (double)totalMoves / NOPT
         << "\nls_time_ms=" << msLS << "\n";
    printf("%s: best %lld, avg %.1f, worst %lld, reference %lld, identical to best %d, to reference %d, "
           "%.1f moves per LS, %.0f ms for 1000 LS, all valid and local optima\n",
           name.c_str(), mn, avg, mx, objectiveOf(refCycle), dupBest, dupRef, (double)totalMoves / NOPT, msLS);
}

int main(int argc, char **argv)
{
    if (argc != 5)
    {
        fprintf(stderr, "usage: %s TSPA.csv TSPB.csv reference_dir results_dir\n", argv[0]);
        return 1;
    }
    runInstance("TSPA", argv[1], argv[3], argv[4]);
    runInstance("TSPB", argv[2], argv[3], argv[4]);
    return 0;
}
