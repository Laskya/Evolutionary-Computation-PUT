// Assignment 5: steepest local search (inter-route node exchange + intra-route
// two edges exchange) with the list of improving moves (LM), optionally with
// candidate moves. Baseline: steepest search that scans the whole neighbourhood.
// Build: g++ -O2 -std=c++17 -o tsp tsp-2.cpp
// Usage: ./tsp TSPA.csv TSPB.csv results_dir
#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
using namespace std;
typedef long long ll;
typedef unsigned long long ull;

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

// ------------------------------------------------------------------ instance
void readInstance(const string &path)
{
    ifstream in(path);
    string line;
    vector<int> x, y;
    vector<int> c;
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

// ------------------------------------------------------------------ candidate lists
const int KMAX = 20;
int nearL[MAXN][KMAX];
void computeNearest()
{
    for (int a = 0; a < n; a++)
    {
        vector<int> o;
        for (int b = 0; b < n; b++) if (b != a) o.push_back(b);
        stable_sort(o.begin(), o.end(), [&](int p, int q) {
            int vp = D[a][p] + cst[p], vq = D[a][q] + cst[q];
            if (vp != vq) return vp < vq;
            return p < q;
        });
        for (int t = 0; t < KMAX; t++) nearL[a][t] = o[t];
    }
}
bool candMat[MAXN][MAXN]; // candMat[a][b]: b is in the first kc nodes of nearL[a]
vector<int> revL[MAXN];   // revL[b]: nodes a with b in near(a)
int kc = 0;
void setupK(int k)
{
    kc = k;
    for (int a = 0; a < n; a++) { revL[a].clear(); for (int b = 0; b < n; b++) candMat[a][b] = false; }
    for (int a = 0; a < n; a++)
        for (int t = 0; t < k; t++) { candMat[a][nearL[a][t]] = true; revL[nearL[a][t]].push_back(a); }
}

// ------------------------------------------------------------------ baseline: full neighbourhood
struct BM { int type, i, j, x; };

int scanFull(BM &bm)
{
    int best = 0; bm.type = -1;
    for (int i = 0; i < K; i++)
    {
        int y = s[i], a = s[pv(i)], e = s[nx(i)];
        int rem = D[a][y] + D[y][e] + cst[y];
        for (int q = 0; q < U; q++)
        {
            int x = uns[q];
            int d = D[a][x] + D[x][e] + cst[x] - rem;
            evals++;
            if (d < best) { best = d; bm = {0, i, 0, x}; }
        }
    }
    for (int i = 0; i < K - 2; i++)
    {
        int u = s[i], v = s[i + 1], duv = D[u][v];
        for (int j = i + 2; j < K; j++)
        {
            if (i == 0 && j == K - 1) continue;
            int w = s[j], z = s[nx(j)];
            int d = D[u][w] + D[v][z] - duv - D[w][z];
            evals++;
            if (d < best) { best = d; bm = {1, i, j, 0}; }
        }
    }
    return best;
}

// steepest search with candidate moves only (assignment 4), no LM
int scanCand(BM &bm)
{
    int best = 0; bm.type = -1;
    for (int i = 0; i < K; i++)
    {
        int a = s[i];
        for (int t = 0; t < kc; t++)
        {
            int b = nearL[a][t];
            if (pos_[b] >= 0)
            {
                int j = pos_[b];
                int ps[2] = {i, pv(i)}, qs[2] = {j, pv(j)};
                for (int r = 0; r < 2; r++)
                {
                    int f = min(ps[r], qs[r]), g = max(ps[r], qs[r]);
                    if (g == f + 1 || (f == 0 && g == K - 1)) continue;
                    int d = D[s[f]][s[g]] + D[s[f + 1]][s[nx(g)]] - D[s[f]][s[f + 1]] - D[s[g]][s[nx(g)]];
                    evals++;
                    if (d < best) { best = d; bm = {1, f, g, 0}; }
                }
            }
            else
            {
                int ps[2] = {nx(i), pv(i)};
                for (int r = 0; r < 2; r++)
                {
                    int p = ps[r], y = s[p], a2 = s[pv(p)], e2 = s[nx(p)];
                    int d = D[a2][b] + D[b][e2] - D[a2][y] - D[y][e2] + cst[b] - cst[y];
                    evals++;
                    if (d < best) { best = d; bm = {0, p, 0, b}; }
                }
            }
        }
    }
    return best;
}

void applyBM(const BM &bm)
{
    if (bm.type == 0) applyInter(s[bm.i], bm.x);
    else reversePath(bm.i + 1, bm.j);
}

struct RunStat { ll obj = 0; double ms = 0; ll iters = 0, evals = 0;
                 ll initEvals = 0, peak = 0, inspected = 0, skipped = 0, removed = 0; double initMs = 0; };

RunStat runSteepest(bool cand)
{
    RunStat st;
    ll obj = objectiveOf(s);
    BM bm;
    while (true)
    {
        int d = cand ? scanCand(bm) : scanFull(bm);
        if (d >= 0) break;
        applyBM(bm);
        obj += d;
        st.iters++;
    }
    st.obj = obj;
    return st;
}

// ------------------------------------------------------------------ LM: list of improving moves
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

// LM = sorted array A (the moves found by the initial evaluation, read from the
// best one with a cursor) + binary heap H (moves found later). Moves that are
// browsed and found not applicable now are parked and put back after the step.
vector<Move> LMa, LMh, parked;
size_t LMcur = 0;
bool initPhase = true;
struct StampSet // insert-only hash set that is cleared in O(1)
{
    static const int CAP = 1 << 15;
    ull key[CAP]; unsigned stamp[CAP]; unsigned cur = 1;
    StampSet() { memset(stamp, 0, sizeof(stamp)); }
    void clear() { cur++; }
    bool count(ull k) const { unsigned h = (unsigned)((k * 0x9E3779B97F4A7C15ULL) >> 49); while (stamp[h] == cur) { if (key[h] == k) return true; h = (h + 1) & (CAP - 1); } return false; }
    void insert(ull k) { unsigned h = (unsigned)((k * 0x9E3779B97F4A7C15ULL) >> 49); while (stamp[h] == cur) { if (key[h] == k) return; h = (h + 1) & (CAP - 1); } stamp[h] = cur; key[h] = k; }
};
StampSet seenBatch; // moves already evaluated since the last clear (no duplicates inside one batch)
bool candMode = false;
int seqc = 0;
RunStat *cur;

inline ull pack4(int a, int b, int c, int d) { return ((ull)a << 24) | ((ull)b << 16) | ((ull)c << 8) | (ull)d; }
ull keyIntra(int u, int v, int w, int z)
{
    return min(min(pack4(u, v, w, z), pack4(v, u, z, w)), min(pack4(w, z, u, v), pack4(z, w, v, u)));
}
ull keyInter(int y, int a, int e, int x) { return (1ULL << 40) | pack4(y, min(a, e), max(a, e), x); }

inline ull moveKey(const Move &m)
{ return m.type == 0 ? keyIntra(m.a, m.b, m.c, m.d) : keyInter(m.a, m.b, m.c, m.d); }

inline void addMove(int delta, int type, int a, int b, int c, int d, ull key)
{
    Move m{delta, seqc++, (unsigned char)type, (unsigned char)a, (unsigned char)b, (unsigned char)c, (unsigned char)d};
    if (initPhase) LMa.push_back(m);
    else { LMh.push_back(m); push_heap(LMh.begin(), LMh.end(), greaterMove); }
}

// move: remove edges (u,v),(w,z), add (u,w),(v,z)
inline void tryIntra(int u, int v, int w, int z)
{
    ull key = 0;
    if (candMode)
    {
        key = keyIntra(u, v, w, z);
        if (seenBatch.count(key)) return;
        seenBatch.insert(key);
    }
    int d = D[u][w] + D[v][z] - D[u][v] - D[w][z];
    evals++;
    if (d < 0) addMove(d, 0, u, v, w, z, key);
}
// move: node y with neighbours a, e is replaced by the not selected node x
inline void tryInter(int y, int a, int e, int x)
{
    ull key = 0;
    if (candMode)
    {
        key = keyInter(y, a, e, x);
        if (seenBatch.count(key)) return;
        seenBatch.insert(key);
    }
    int d = D[a][x] + D[x][e] - D[a][y] - D[y][e] + cst[x] - cst[y];
    evals++;
    if (d < 0) addMove(d, 1, y, a, e, x, key);
}

// ---- generation, all moves (no candidate restriction)
void genFullIntraEdge(int p, int q, int sp, int sq)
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
void genFullInterNode(int y)
{
    int p = pos_[y], a = s[pv(p)], e = s[nx(p)];
    for (int q = 0; q < U; q++) tryInter(y, a, e, uns[q]);
}
void genFullInterUnsel(int b, const int *touched, int nt)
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
void initFull()
{
    for (int i = 0; i < K - 2; i++)
        for (int j = i + 2; j < K; j++)
        {
            if (i == 0 && j == K - 1) continue;
            tryIntra(s[i], s[i + 1], s[j], s[j + 1 == K ? 0 : j + 1]);
            tryIntra(s[i], s[i + 1], s[j + 1 == K ? 0 : j + 1], s[j]);
        }
    for (int i = 0; i < K; i++) genFullInterNode(s[i]);
}

// ---- generation, candidate moves only
void genCandIntraEdge(int u, int v) // removed edge (u,v); candidate edge (u,w) is added
{
    auto process = [&](int w) {
        if (pos_[w] < 0 || w == u || w == v) return;
        int pw = pos_[w];
        int zs[2] = {s[nx(pw)], s[pv(pw)]};
        for (int r = 0; r < 2; r++)
        {
            int z = zs[r];
            if (z == u || z == v) continue;
            tryIntra(u, v, w, z);
        }
    };
    for (int t = 0; t < kc; t++) process(nearL[u][t]);
    for (int w : revL[u]) if (!candMat[u][w]) process(w);
}
void genCandInterNode(int y)
{
    int p = pos_[y], a = s[pv(p)], e = s[nx(p)];
    for (int t = 0; t < kc; t++) { int x = nearL[a][t]; if (pos_[x] < 0) tryInter(y, a, e, x); }
    for (int t = 0; t < kc; t++) { int x = nearL[e][t]; if (pos_[x] < 0 && !candMat[a][x]) tryInter(y, a, e, x); }
}
void genCandInterUnsel(int b)
{
    for (int a : revL[b])
    {
        if (pos_[a] < 0) continue;
        int pa = pos_[a];
        int ps[2] = {nx(pa), pv(pa)};
        for (int r = 0; r < 2; r++) tryInter(s[ps[r]], s[pv(ps[r])], s[nx(ps[r])], b);
    }
}
void initCand()
{
    for (int i = 0; i < K; i++)
    {
        genCandIntraEdge(s[i], s[nx(i)]);
        genCandIntraEdge(s[i], s[pv(i)]);
        genCandInterNode(s[i]);
    }
}

// ---- LM search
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

#ifdef LM_VERIFY
void lmVerifyBefore(const Move &m, bool cand); // defined in test_lm.cpp
void lmVerifyAfter(const Move &m, ll obj);
#endif

RunStat runLM(bool cand)
{
    RunStat st; cur = &st;
    candMode = cand;
    LMa.clear(); LMh.clear(); parked.clear(); LMcur = 0;
    seenBatch.clear(); seqc = 0;
    initPhase = true;
    ll obj = objectiveOf(s);
    ll e0 = evals;
    auto ti = chrono::steady_clock::now();
    if (cand) initCand(); else initFull();
    st.initEvals = evals - e0;
    sort(LMa.begin(), LMa.end(), lessMove);
    st.initMs = chrono::duration<double, milli>(chrono::steady_clock::now() - ti).count();
    initPhase = false;
    auto track = [&]() { ll sz = (ll)(LMa.size() - LMcur) + (ll)LMh.size(); if (sz > st.peak) st.peak = sz; };
    track();
    while (true)
    {
        bool found = false; Move m{};
        // browse LM from the best move
        while (true)
        {
            bool haveA = LMcur < LMa.size(), haveH = !LMh.empty();
            if (!haveA && !haveH) break;
            Move c;
            if (haveA && (!haveH || lessMove(LMa[LMcur], LMh.front()))) c = LMa[LMcur++];
            else { pop_heap(LMh.begin(), LMh.end(), greaterMove); c = LMh.back(); LMh.pop_back(); }
            st.inspected++;
            int r = checkMove(c);
            if (r == 0) {  st.removed++; continue; }
            if (r == 1) { parked.push_back(c); st.skipped++; continue; }
            m = c;
            
            found = true;
            break;
        }
        for (auto &p : parked) { LMh.push_back(p); push_heap(LMh.begin(), LMh.end(), greaterMove); }
        parked.clear();
        if (!found) break;
#ifdef LM_VERIFY
        lmVerifyBefore(m, cand);
#endif
        obj += m.delta;
        st.iters++;
        seenBatch.clear();
        if (m.type == 0)
        {
            int u = m.a, v = m.b, w = m.c, z = m.d;
            if (s[nx(pos_[u])] == v) reversePath(pos_[v], pos_[w]);
            else reversePath(pos_[u], pos_[z]);
            // new edges (u,w), (v,z)
            if (!cand)
            {
                genFullIntraEdge(u, w, -1, -1);
                genFullIntraEdge(v, z, u, w);
                genFullInterNode(u); genFullInterNode(v); genFullInterNode(w); genFullInterNode(z);
            }
            else
            {
                genCandIntraEdge(u, w); genCandIntraEdge(w, u);
                genCandIntraEdge(v, z); genCandIntraEdge(z, v);
                genCandInterNode(u); genCandInterNode(v); genCandInterNode(w); genCandInterNode(z);
            }
        }
        else
        {
            int y = m.a, a = m.b, e = m.c, x = m.d;
            applyInter(y, x);
            // new edges (a,x), (x,e); y is not selected now
            if (!cand)
            {
                genFullIntraEdge(a, x, -1, -1);
                genFullIntraEdge(x, e, a, x);
                int touched[3] = {a, x, e};
                for (int t = 0; t < 3; t++) genFullInterNode(touched[t]);
                genFullInterUnsel(y, touched, 3);
            }
            else
            {
                genCandIntraEdge(a, x); genCandIntraEdge(x, a);
                genCandIntraEdge(x, e); genCandIntraEdge(e, x);
                genCandInterNode(a); genCandInterNode(x); genCandInterNode(e);
                genCandInterUnsel(y);
            }
        }
        track();
#ifdef LM_VERIFY
        lmVerifyAfter(m, obj);
#endif
    }
    st.obj = obj;
    return st;
}

// ------------------------------------------------------------------ experiment
struct Method { string id, name; int kind; int k; }; // kind 0 baseline, 1 cand steepest, 2 LM, 3 LM+cand

int main(int argc, char **argv)
{
    if (argc < 4) { fprintf(stderr, "usage: %s TSPA.csv TSPB.csv outdir\n", argv[0]); return 1; }
    string outdir = argv[3];
    vector<Method> methods = {
        {"baseline", "Steepest, edges, random start (baseline)", 0, 0},
        {"lm", "Steepest + LM", 2, 0},
        {"cand10", "Steepest, candidates k = 10", 1, 10},
        {"cand15", "Steepest, candidates k = 15", 1, 15},
        {"lm_cand5", "Steepest + LM + candidates k = 5", 3, 5},
        {"lm_cand10", "Steepest + LM + candidates k = 10", 3, 10},
        {"lm_cand15", "Steepest + LM + candidates k = 15", 3, 15},
        {"lm_cand20", "Steepest + LM + candidates k = 20", 3, 20},
    };
    int M = methods.size();
    const int RUNS = 200;
    string insts[2] = {"TSPA", "TSPB"};
    FILE *summ = fopen((outdir + "/summary.csv").c_str(), "w");
    fprintf(summ, "inst,method,avg_obj,min_obj,max_obj,avg_ms,min_ms,max_ms,avg_iters,avg_evals,avg_init_evals,avg_peak,avg_inspected,avg_skipped,avg_removed,same_as_baseline,checks_ok,avg_init_ms\n");
    for (int ii = 0; ii < 2; ii++)
    {
        readInstance(argv[1 + ii]);
        auto t0 = chrono::steady_clock::now();
        computeNearest();
        double nearMs = chrono::duration<double, milli>(chrono::steady_clock::now() - t0).count();
        // random start solutions: run r = r-th shuffle of mt19937(42) (as in reports 1-4)
        mt19937 gen(42);
        vector<vector<int>> starts(RUNS);
        vector<ll> randObj(RUNS);
        for (int r = 0; r < RUNS; r++)
        {
            vector<int> p(n); iota(p.begin(), p.end(), 0);
            shuffle(p.begin(), p.end(), gen);
            p.resize(K);
            starts[r] = p;
            randObj[r] = objectiveOf(p.data());
        }
        {
            double a = 0; ll mn = LLONG_MAX, mx = 0;
            for (ll v : randObj) { a += v; mn = min(mn, v); mx = max(mx, v); }
            printf("%s Random: avg %.1f min %lld max %lld, nearest lists %.2f ms\n", insts[ii].c_str(), a / RUNS, mn, mx, nearMs);
        }
        vector<vector<ll>> objs(M, vector<ll>(RUNS));
        for (int m = 0; m < M; m++)
        {
            const Method &me = methods[m];
            if (me.k) setupK(me.k);
            vector<RunStat> stats(RUNS);
            ll best = LLONG_MAX; vector<int> bestSol;
            int checksOk = 0;
            for (int r = 0; r < RUNS; r++)
            {
                evals = 0;
                auto ts = chrono::steady_clock::now();
                initState(starts[r]);
                RunStat st;
                if (me.kind == 0) st = runSteepest(false);
                else if (me.kind == 1) st = runSteepest(true);
                else st = runLM(me.kind == 3);
                double ms = chrono::duration<double, milli>(chrono::steady_clock::now() - ts).count();
                st.ms = ms; st.evals = evals;
                // checks (not timed): objective from scratch, local optimum
                ll real = objectiveOf(s);
                bool ok = (real == st.obj);
                {
                    ll saved = evals; BM bm; int d;
                    if (me.kind == 0 || me.kind == 2) d = scanFull(bm); else d = scanCand(bm);
                    evals = saved;
                    if (d < 0) ok = false;
                }
                set<int> uniq(s, s + K);
                if ((int)uniq.size() != K) ok = false;
                if (ok) checksOk++; else fprintf(stderr, "CHECK FAILED %s %s run %d\n", insts[ii].c_str(), me.id.c_str(), r);
                stats[r] = st; objs[m][r] = real;
                if (real < best) { best = real; bestSol.assign(s, s + K); }
            }
            double ainms = 0; double ao = 0, at = 0, ai = 0, ae = 0, ain = 0, apk = 0, ains = 0, ask = 0, arm = 0;
            ll mn = LLONG_MAX, mx = 0; double tmn = 1e18, tmx = 0;
            for (auto &st : stats)
            {
                ao += st.obj; at += st.ms; ai += st.iters; ae += st.evals; ain += st.initEvals;
                ainms += st.initMs; apk += st.peak; ains += st.inspected; ask += st.skipped; arm += st.removed;
                mn = min(mn, st.obj); mx = max(mx, st.obj); tmn = min(tmn, st.ms); tmx = max(tmx, st.ms);
            }
            int same = 0;
            for (int r = 0; r < RUNS; r++) if (objs[m][r] == objs[0][r]) same++;
            fprintf(summ, "%s,%s,%.1f,%lld,%lld,%.3f,%.3f,%.3f,%.1f,%.0f,%.0f,%.1f,%.1f,%.1f,%.1f,%d,%d,%.3f\n",
                    insts[ii].c_str(), me.id.c_str(), ao / RUNS, mn, mx, at / RUNS, tmn, tmx, ai / RUNS, ae / RUNS,
                    ain / RUNS, apk / RUNS, ains / RUNS, ask / RUNS, arm / RUNS, same, checksOk, ainms / RUNS);
            printf("%s %-12s avg %.1f min %lld  %.3f ms  iters %.1f evals %.0f  same %d  checks %d/%d\n",
                   insts[ii].c_str(), me.id.c_str(), ao / RUNS, mn, at / RUNS, ai / RUNS, ae / RUNS, same, checksOk, RUNS);
            fflush(stdout);
            FILE *f = fopen((outdir + "/" + insts[ii] + "_" + me.id + ".sol").c_str(), "w");
            fprintf(f, "%lld\n", best);
            for (int i = 0; i < (int)bestSol.size(); i++) fprintf(f, "%d%c", bestSol[i], i + 1 == (int)bestSol.size() ? '\n' : ' ');
            fclose(f);
        }
        // Random row
        FILE *f = fopen((outdir + "/" + insts[ii] + "_random.txt").c_str(), "w");
        double a = 0; ll mn = LLONG_MAX, mx = 0;
        for (ll v : randObj) { a += v; mn = min(mn, v); mx = max(mx, v); }
        fprintf(f, "%.1f %lld %lld %.2f\n", a / RUNS, mn, mx, nearMs);
        fclose(f);
    }
    fclose(summ);
    return 0;
}
