// Assignment 6: multiple start local search (MSLS) and iterated local search (ILS).
// The local search is the steepest local search with the list of improving moves (LM)
// from assignment 5: inter-route node exchange + intra-route two edges exchange.
// Build: g++ -O2 -std=c++17 -o tsp tsp.cpp
// Usage: ./tsp TSPA.csv TSPB.csv results_dir                (the whole experiment)
//        ./tsp tune TSPA.csv TSPB.csv timeMs runs nDB nRep  (perturbation tuning, not in the report tables)
#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
using namespace std;
typedef long long ll;
typedef chrono::steady_clock Clock;

static const int MAXN = 256;
int n, K;
int D[MAXN][MAXN];
int cst[MAXN];
int s[MAXN], pos_[MAXN];   // cycle (array of nodes) and position of a node (-1 if not selected)
int uns[MAXN], upos[MAXN]; // not selected nodes and their positions in uns
int U;                     // number of not selected nodes
ll evals;                  // number of evaluated moves (deltas)

inline int nx(int i) { return i + 1 == K ? 0 : i + 1; }
inline int pv(int i) { return i == 0 ? K - 1 : i - 1; }
double msSince(Clock::time_point t0) { return chrono::duration<double, milli>(Clock::now() - t0).count(); }

// ------------------------------------------------------------------ instance
void readInstance(const string &path)
{
    ifstream in(path);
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
            D[i][j] = (int)round(sqrt(dx * dx + dy * dy));
        }
    }
}

ll objectiveOf(const int *sol)
{
    ll sum = 0;
    for (int i = 0; i < K; i++) sum += D[sol[i]][sol[(i + 1) % K]] + cst[sol[i]];
    return sum;
}
ll objectiveOf(const vector<int> &sol) { return objectiveOf(sol.data()); }

// ------------------------------------------------------------------ construction heuristics (assignment 2)
// weighted 2-regret: maximise wr * regret - wc * best insertion cost (wr = wc = 0.5)
vector<int> greedyCycleWeighted(int start)
{
    vector<int> cyc = {start};
    vector<bool> used(n, false);
    used[start] = true;
    while ((int)cyc.size() < K)
    {
        int m = cyc.size(), bn = -1, bp = -1;
        double bs = -1e18;
        for (int v = 0; v < n; v++)
        {
            if (used[v]) continue;
            int b1 = INT_MAX, b2 = INT_MAX, p1 = -1;
            for (int i = 0; i < m; i++)
            {
                int a = cyc[i], b = cyc[(i + 1) % m];
                int val = D[a][v] + D[v][b] - D[a][b] + cst[v];
                if (val < b1) { b2 = b1; b1 = val; p1 = i + 1; }
                else if (val < b2) b2 = val;
            }
            int regret = (b2 == INT_MAX) ? 0 : b2 - b1;
            double sc = 0.5 * regret - 0.5 * b1;
            if (sc > bs) { bs = sc; bn = v; bp = p1; }
        }
        cyc.insert(cyc.begin() + bp, bn);
        used[bn] = true;
    }
    return cyc;
}

vector<int> nnAnyWeighted(int start)
{
    vector<int> path = {start};
    vector<bool> used(n, false);
    used[start] = true;
    while ((int)path.size() < K)
    {
        int m = path.size(), bn = -1, bp = -1;
        double bs = -1e18;
        for (int v = 0; v < n; v++)
        {
            if (used[v]) continue;
            int b1 = INT_MAX, b2 = INT_MAX, p1 = -1;
            for (int p = 0; p <= m; p++)
            {
                int val;
                if (p == 0) val = D[v][path[0]] + cst[v];
                else if (p == m) val = D[path[m - 1]][v] + cst[v];
                else val = D[path[p - 1]][v] + D[v][path[p]] - D[path[p - 1]][path[p]] + cst[v];
                if (val < b1) { b2 = b1; b1 = val; p1 = p; }
                else if (val < b2) b2 = val;
            }
            double sc = 0.5 * (b2 - b1) - 0.5 * b1;
            if (sc > bs) { bs = sc; bn = v; bp = p1; }
        }
        path.insert(path.begin() + bp, bn);
        used[bn] = true;
    }
    return path;
}

// ------------------------------------------------------------------ state
void initState(const vector<int> &start)
{
    for (int v = 0; v < n; v++) { pos_[v] = -1; upos[v] = -1; }
    for (int i = 0; i < K; i++) { s[i] = start[i]; pos_[s[i]] = i; }
    U = 0;
    for (int v = 0; v < n; v++) if (pos_[v] < 0) { uns[U] = v; upos[v] = U; U++; }
}

// reverse the path s[i..j] (cyclic, inclusive); the shorter of the path and
// its complement is reversed (both give the same cycle)
void reversePath(int i, int j)
{
    int L = ((j - i + K) % K) + 1;
    if (2 * L > K) { int ni = (j + 1) % K, nj = (i - 1 + K) % K; i = ni; j = nj; L = K - L; }
    for (int t = 0; t < L / 2; t++)
    {
        int a = s[i], b = s[j];
        s[i] = b; pos_[b] = i;
        s[j] = a; pos_[a] = j;
        i = nx(i); j = pv(j);
    }
}

// node y (selected) is replaced by x (not selected)
void applyInter(int y, int x)
{
    int p = pos_[y];
    s[p] = x; pos_[x] = p; pos_[y] = -1;
    int q = upos[x];
    uns[q] = y; upos[y] = q; upos[x] = -1;
}

// full scan of the neighbourhood: used only to check local optimality (not timed)
int bestDeltaFull()
{
    int best = 0;
    for (int i = 0; i < K; i++)
    {
        int y = s[i], a = s[pv(i)], e = s[nx(i)];
        int rem = D[a][y] + D[y][e] + cst[y];
        for (int q = 0; q < U; q++) { int x = uns[q]; best = min(best, D[a][x] + D[x][e] + cst[x] - rem); }
    }
    for (int i = 0; i < K - 2; i++)
        for (int j = i + 2; j < K; j++)
        {
            if (i == 0 && j == K - 1) continue;
            best = min(best, D[s[i]][s[j]] + D[s[i + 1]][s[nx(j)]] - D[s[i]][s[i + 1]] - D[s[j]][s[nx(j)]]);
        }
    return best;
}

// ------------------------------------------------------------------ steepest local search with LM (assignment 5)
struct Move
{
    int delta; int seq;
    unsigned char type, a, b, c, d;
    // type 0 (intra): remove (a,b),(c,d); add (a,c),(b,d)
    // type 1 (inter): node a is replaced by d, its neighbours are b and c; add (b,d),(d,c)
};
inline bool lessMove(const Move &x, const Move &y)
{ if (x.delta != y.delta) return x.delta < y.delta; return x.seq < y.seq; }
inline bool greaterMove(const Move &x, const Move &y) { return lessMove(y, x); }

// LM = sorted array A (moves of the initial evaluation, read with a cursor) + binary heap H
// (moves found later). Moves that are not applicable now are parked and put back after the step.
vector<Move> LMa, LMh, parked;
size_t LMcur = 0;
bool initPhase = true;
int seqc = 0;

inline void addMove(int delta, int type, int a, int b, int c, int d)
{
    Move m{delta, seqc++, (unsigned char)type, (unsigned char)a, (unsigned char)b, (unsigned char)c, (unsigned char)d};
    if (initPhase) LMa.push_back(m);
    else { LMh.push_back(m); push_heap(LMh.begin(), LMh.end(), greaterMove); }
}
inline void tryIntra(int u, int v, int w, int z)
{
    int d = D[u][w] + D[v][z] - D[u][v] - D[w][z];
    evals++;
    if (d < 0) addMove(d, 0, u, v, w, z);
}
inline void tryInter(int y, int a, int e, int x)
{
    int d = D[a][x] + D[x][e] - D[a][y] - D[y][e] + cst[x] - cst[y];
    evals++;
    if (d < 0) addMove(d, 1, y, a, e, x);
}
void genIntraEdge(int p, int q, int sp, int sq)
{
    for (int i = 0; i < K; i++)
    {
        int w = s[i], z = s[nx(i)];
        if (w == p || w == q || z == p || z == q) continue;
        if ((w == sp && z == sq) || (w == sq && z == sp)) continue;
        tryIntra(p, q, w, z);
        tryIntra(p, q, z, w);
    }
}
void genInterNode(int y)
{
    int p = pos_[y], a = s[pv(p)], e = s[nx(p)];
    for (int q = 0; q < U; q++) tryInter(y, a, e, uns[q]);
}
void genInterUnsel(int b, const int *touched, int nt)
{
    for (int i = 0; i < K; i++)
    {
        int y = s[i];
        bool skip = false;
        for (int t = 0; t < nt; t++) if (touched[t] == y) skip = true;
        if (skip) continue;
        tryInter(y, s[pv(i)], s[nx(i)], b);
    }
}
void initLM()
{
    for (int i = 0; i < K - 2; i++)
        for (int j = i + 2; j < K; j++)
        {
            if (i == 0 && j == K - 1) continue;
            tryIntra(s[i], s[i + 1], s[j], s[nx(j)]);
            tryIntra(s[i], s[i + 1], s[nx(j)], s[j]);
        }
    for (int i = 0; i < K; i++) genInterNode(s[i]);
}
inline bool adjacent(int u, int v)
{
    int p = pos_[u];
    if (p < 0 || pos_[v] < 0) return false;
    return s[nx(p)] == v || s[pv(p)] == v;
}
// 0 = remove from LM, 1 = keep but skip, 2 = apply
int checkMove(const Move &m)
{
    if (m.type == 0)
    {
        if (!adjacent(m.a, m.b) || !adjacent(m.c, m.d)) return 0;
        bool o1 = s[nx(pos_[m.a])] == m.b;
        bool o2 = s[nx(pos_[m.c])] == m.d;
        return o1 == o2 ? 2 : 1;
    }
    int y = m.a;
    if (pos_[y] < 0 || pos_[m.d] >= 0) return 0;
    int p = pos_[y], a = s[pv(p)], e = s[nx(p)];
    if ((a == m.b && e == m.c) || (a == m.c && e == m.b)) return 2;
    return 0;
}

// local search on the current state s; returns the objective of the local optimum
ll steepestLM(ll obj, ll &moves)
{
    LMa.clear(); LMh.clear(); parked.clear(); LMcur = 0; seqc = 0;
    initPhase = true;
    initLM();
    sort(LMa.begin(), LMa.end(), lessMove);
    initPhase = false;
    while (true)
    {
        bool found = false; Move m{};
        while (true)
        {
            bool haveA = LMcur < LMa.size(), haveH = !LMh.empty();
            if (!haveA && !haveH) break;
            Move c;
            if (haveA && (!haveH || lessMove(LMa[LMcur], LMh.front()))) c = LMa[LMcur++];
            else { pop_heap(LMh.begin(), LMh.end(), greaterMove); c = LMh.back(); LMh.pop_back(); }
            int r = checkMove(c);
            if (r == 0) continue;
            if (r == 1) { parked.push_back(c); continue; }
            m = c; found = true;
            break;
        }
        for (auto &p : parked) { LMh.push_back(p); push_heap(LMh.begin(), LMh.end(), greaterMove); }
        parked.clear();
        if (!found) break;
        obj += m.delta;
        moves++;
        if (m.type == 0)
        {
            int u = m.a, v = m.b, w = m.c, z = m.d;
            if (s[nx(pos_[u])] == v) reversePath(pos_[v], pos_[w]);
            else reversePath(pos_[u], pos_[z]);
            genIntraEdge(u, w, -1, -1);
            genIntraEdge(v, z, u, w);
            genInterNode(u); genInterNode(v); genInterNode(w); genInterNode(z);
        }
        else
        {
            int y = m.a, a = m.b, e = m.c, x = m.d;
            applyInter(y, x);
            genIntraEdge(a, x, -1, -1);
            genIntraEdge(x, e, a, x);
            int touched[3] = {a, x, e};
            for (int t = 0; t < 3; t++) genInterNode(touched[t]);
            genInterUnsel(y, touched, 3);
        }
    }
    return obj;
}

vector<int> randomSolution(mt19937 &gen)
{
    vector<int> p(n);
    iota(p.begin(), p.end(), 0);
    shuffle(p.begin(), p.end(), gen);
    p.resize(K);
    return p;
}

// ------------------------------------------------------------------ MSLS
struct RunResult { ll obj = 0; double ms = 0; ll lsRuns = 0, moves = 0, accepted = 0, improved = 0; vector<int> sol; };

RunResult msls(int iterations, mt19937 &gen)
{
    RunResult r; r.obj = LLONG_MAX;
    auto t0 = Clock::now();
    for (int it = 0; it < iterations; it++)
    {
        vector<int> x = randomSolution(gen);
        initState(x);
        ll f = steepestLM(objectiveOf(s), r.moves);
        r.lsRuns++;
        if (f < r.obj) { r.obj = f; r.sol.assign(s, s + K); }
    }
    r.ms = msSince(t0);
    return r;
}

// ------------------------------------------------------------------ ILS
int nDB = 1, nRep = 6; // perturbation: nDB double bridges, nRep random node exchanges

// perturbation of the current state s (described in section 2.3 of the report)
void perturb(mt19937 &gen)
{
    for (int t = 0; t < nDB; t++)
    {
        // double bridge: 3 different cut points 0 < p1 < p2 < p3 < K,
        // A B C D -> A C B D (segments of the cycle, order of nodes inside kept)
        int cut[3];
        while (true)
        {
            for (int c = 0; c < 3; c++) cut[c] = 1 + gen() % (K - 1);
            sort(cut, cut + 3);
            if (cut[0] < cut[1] && cut[1] < cut[2]) break;
        }
        vector<int> t2;
        t2.reserve(K);
        for (int i = 0; i < cut[0]; i++) t2.push_back(s[i]);
        for (int i = cut[1]; i < cut[2]; i++) t2.push_back(s[i]);
        for (int i = cut[0]; i < cut[1]; i++) t2.push_back(s[i]);
        for (int i = cut[2]; i < K; i++) t2.push_back(s[i]);
        for (int i = 0; i < K; i++) { s[i] = t2[i]; pos_[s[i]] = i; }
    }
    for (int t = 0; t < nRep; t++)
    {
        // a random selected node is replaced (in its position) by a random not selected node
        int y = s[gen() % K], x = uns[gen() % U];
        applyInter(y, x);
    }
}

RunResult ils(double timeMs, mt19937 &gen)
{
    RunResult r;
    auto t0 = Clock::now();
    initState(randomSolution(gen));
    ll cur = steepestLM(objectiveOf(s), r.moves);
    r.lsRuns = 1;
    vector<int> x(s, s + K);
    while (msSince(t0) < timeMs)
    {
        perturb(gen);
        ll f = steepestLM(objectiveOf(s), r.moves);
        r.lsRuns++;
        if (f <= cur)
        {
            if (f < cur) r.improved++;
            r.accepted++;
            cur = f; x.assign(s, s + K);
        }
        else initState(x); // back to the current solution
    }
    r.ms = msSince(t0);
    r.obj = cur; r.sol = x;
    return r;
}

// ------------------------------------------------------------------ experiment
struct Agg
{
    vector<double> o, t, l; ll best = LLONG_MAX; vector<int> sol; int ok = 0;
    void add(const RunResult &r, bool good)
    {
        o.push_back(r.obj); t.push_back(r.ms); l.push_back(r.lsRuns);
        if (r.obj < best) { best = r.obj; sol = r.sol; }
        ok += good;
    }
};
void stats(const vector<double> &v, double &av, double &mn, double &mx)
{
    av = 0; mn = 1e18; mx = -1e18;
    for (double x : v) { av += x; mn = min(mn, x); mx = max(mx, x); }
    av /= v.size();
}

// objective from scratch, feasibility and local optimum (full neighbourhood)
bool checkSolution(const vector<int> &sol, ll claimed, bool localOpt)
{
    if ((int)sol.size() != K || (int)set<int>(sol.begin(), sol.end()).size() != K) return false;
    if (objectiveOf(sol) != claimed) return false;
    if (localOpt) { initState(sol); if (bestDeltaFull() < 0) return false; }
    return true;
}

int main(int argc, char **argv)
{
    if (argc >= 2 && string(argv[1]) == "tune")
    {
        // ./tsp tune TSPA.csv TSPB.csv timeMs runs nDB nRep
        double tl = atof(argv[4]); int runs = atoi(argv[5]);
        nDB = atoi(argv[6]); nRep = atoi(argv[7]);
        for (int ii = 0; ii < 2; ii++)
        {
            readInstance(argv[2 + ii]);
            double av = 0, ls = 0; ll mn = LLONG_MAX;
            for (int r = 0; r < runs; r++)
            {
                mt19937 gen(777 + r);
                RunResult x = ils(tl, gen);
                av += x.obj; ls += x.lsRuns; mn = min(mn, x.obj);
            }
            printf("%s nDB=%d nRep=%d  avg %.1f  min %lld  LS runs %.0f\n", ii ? "TSPB" : "TSPA", nDB, nRep, av / runs, mn, ls / runs);
            fflush(stdout);
        }
        return 0;
    }
    if (argc < 4) { fprintf(stderr, "usage: %s TSPA.csv TSPB.csv outdir\n", argv[0]); return 1; }
    string outdir = argv[3];
    const int RUNS = 20, MSLS_IT = 400, BASE_RUNS = 200;
    string insts[2] = {"TSPA", "TSPB"};
    FILE *summ = fopen((outdir + "/summary.csv").c_str(), "w");
    fprintf(summ, "inst,method,runs,avg_obj,min_obj,max_obj,avg_ms,min_ms,max_ms,avg_ls,min_ls,max_ls,checks_ok\n");
    FILE *runsf = fopen((outdir + "/runs.csv").c_str(), "w");
    fprintf(runsf, "inst,method,run,obj,ms,ls_runs,moves,accepted,improved\n");
    for (int ii = 0; ii < 2; ii++)
    {
        readInstance(argv[1 + ii]);
        const string &in = insts[ii];
        auto out = [&](const string &id, Agg &a)
        {
            double ao, mo, xo, at, mt, xt, al, ml, xl;
            stats(a.o, ao, mo, xo); stats(a.t, at, mt, xt); stats(a.l, al, ml, xl);
            fprintf(summ, "%s,%s,%d,%.1f,%.0f,%.0f,%.3f,%.3f,%.3f,%.1f,%.0f,%.0f,%d\n", in.c_str(), id.c_str(), (int)a.o.size(),
                    ao, mo, xo, at, mt, xt, al, ml, xl, a.ok);
            fflush(summ);
            printf("%s %-16s avg %.1f (%.0f - %.0f)  time %.3f (%.3f - %.3f) ms  LS runs %.1f (%.0f - %.0f)  checks %d/%d\n", in.c_str(), id.c_str(),
                   ao, mo, xo, at, mt, xt, al, ml, xl, a.ok, (int)a.o.size());
            fflush(stdout);
            FILE *f = fopen((outdir + "/" + in + "_" + id + ".sol").c_str(), "w");
            fprintf(f, "%lld\n", a.best);
            for (int i = 0; i < (int)a.sol.size(); i++) fprintf(f, "%d%c", a.sol[i], i + 1 == (int)a.sol.size() ? '\n' : ' ');
            fclose(f);
            return at;
        };

        // --- reference methods (200 runs each): best construction heuristics and local searches
        {
            Agg gc, nw, lsr, lsg;
            mt19937 gen(42);
            for (int r = 0; r < BASE_RUNS; r++)
            {
                int st = r % n;
                RunResult x;
                auto t0 = Clock::now(); x.sol = greedyCycleWeighted(st); x.ms = msSince(t0);
                x.obj = objectiveOf(x.sol); gc.add(x, checkSolution(x.sol, x.obj, false));
                vector<int> gcSol = x.sol;
                t0 = Clock::now(); x.sol = nnAnyWeighted(st); x.ms = msSince(t0);
                x.obj = objectiveOf(x.sol); nw.add(x, checkSolution(x.sol, x.obj, false));
                vector<int> nwSol = x.sol;
                // steepest LS with LM from a random start (one run of the LS used inside MSLS)
                RunResult y; y.lsRuns = 1;
                t0 = Clock::now();
                initState(randomSolution(gen));
                y.obj = steepestLM(objectiveOf(s), y.moves);
                y.ms = msSince(t0); y.sol.assign(s, s + K);
                lsr.add(y, checkSolution(y.sol, y.obj, true));
                // steepest LS with LM from the greedy start (Greedy cycle weighted on TSPA, NN any weighted on TSPB)
                RunResult z; z.lsRuns = 1;
                t0 = Clock::now();
                initState(ii == 0 ? greedyCycleWeighted(st) : nnAnyWeighted(st));
                z.obj = steepestLM(objectiveOf(s), z.moves);
                z.ms = msSince(t0); z.sol.assign(s, s + K);
                lsg.add(z, checkSolution(z.sol, z.obj, true));
            }
            out("greedy_cycle_weighted", gc);
            out("nn_any_weighted", nw);
            out("ls_random", lsr);
            out("ls_greedy", lsg);
        }

        // --- MSLS: 20 runs x 400 local searches from random starts
        Agg am;
        for (int r = 0; r < RUNS; r++)
        {
            mt19937 gen(1000 + r);
            RunResult x = msls(MSLS_IT, gen);
            am.add(x, checkSolution(x.sol, x.obj, true));
            fprintf(runsf, "%s,msls,%d,%lld,%.3f,%lld,%lld,0,0\n", in.c_str(), r, x.obj, x.ms, x.lsRuns, x.moves);
        }
        double tl = out("msls", am);

        // --- ILS: 20 runs, time limit = average time of MSLS on this instance
        Agg ai;
        for (int r = 0; r < RUNS; r++)
        {
            mt19937 gen(2000 + r);
            RunResult x = ils(tl, gen);
            ai.add(x, checkSolution(x.sol, x.obj, true));
            fprintf(runsf, "%s,ils,%d,%lld,%.3f,%lld,%lld,%lld,%lld\n", in.c_str(), r, x.obj, x.ms, x.lsRuns, x.moves, x.accepted, x.improved);
        }
        out("ils", ai);
        fflush(runsf);
    }
    fclose(summ);
    fclose(runsf);
    return 0;
}
