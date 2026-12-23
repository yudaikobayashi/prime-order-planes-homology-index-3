// missing-slopes-search.cpp
//
// Exhaustive search, independent of the theorems of Redei-Megyesi, Lovasz-Schrijver and Gacs.
//
// Let p be a prime, e a divisor of p-1, and C the subgroup of index e in F_p^* (the e-th powers).
// We list all functions f: F_p -> F_p such that x -> f(x) - c*x is a bijection for every c in C u {0},
// i.e. no slope (f(x)-f(y))/(x-y), x != y, lies in C u {0}.
// Translating, we may assume f(0) = 0; then a = f(1) is in F_p^* \ C, and every a is tried.
// The linear solutions are f(x) = a*x with a not in C u {0}; there are (p-1) - (p-1)/e of them.
// Theorem 2 of the paper (e = 3) says that there are no others.
//
// Method: depth-first search with forward checking; each unassigned x keeps a bit mask (128 bits, so p <= 127)
// of the values still allowed, and the next x is the one with the fewest allowed values.
//
// Usage:  missing-slopes-search e pmin pmax nodelimit outfile
//   Runs over the primes p in [pmin, pmax] with p = 1 mod e. nodelimit = 0 means no limit.
//   One line per p is appended to outfile; a p already recorded there is skipped, so runs can be resumed.
//   A line "NONLINEAR ..." is written for each a = f(1) that has a non-linear solution.
//   The line "p=.. e=.. total sols=S linear=L expected_linear=E ..." says that S solutions were found,
//   L of them linear, and E linear ones were expected; S = L = E means that only the linear ones exist.
//   truncated_a > 0 means that the node limit was hit and the count is incomplete.
//
// Build:  g++ -O2 -o missing-slopes-search missing-slopes-search.cpp   (GCC or Clang; uses unsigned __int128)

#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>

typedef unsigned __int128 u128;

static int p, e;
static std::vector<int> Cs;           // the elements of C
static long long sols = 0, lin = 0, nodes = 0, LIMIT = 0;
static int f[128];
static u128 dom[128];                 // allowed values of f(x)
static bool asg[128];                 // is f(x) assigned?

static inline int popc(u128 v) {
    return __builtin_popcountll((uint64_t)v) + __builtin_popcountll((uint64_t)(v >> 64));
}

// After setting f(x) = v, remove from the domain of every unassigned y the values v + (y-x)*c, c in C u {0}.
// Returns false if some domain becomes empty.
static bool propagate(int x, int v) {
    for (int y = 0; y < p; y++) if (!asg[y]) {
        int dx = ((y - x) % p + p) % p;
        u128 m = ((u128)1 << v);                                      // slope 0
        for (int c : Cs) m |= ((u128)1 << ((v + (long long)dx * c) % p)); // slope c
        dom[y] &= ~m;
        if (!dom[y]) return false;
    }
    return true;
}

static void rec(int n) {
    if (LIMIT && nodes >= LIMIT) return;
    nodes++;
    if (n == p) {
        sols++;
        bool l = true;
        for (int x = 0; x < p; x++) if (f[x] != (long long)f[1] * x % p) l = false;
        if (l) lin++;
        return;
    }
    int bx = -1, bc = 1 << 30;
    for (int x = 0; x < p; x++) if (!asg[x]) { int c = popc(dom[x]); if (c < bc) { bc = c; bx = x; } }
    if (bc == 0) return;
    u128 save[128];
    for (int x = 0; x < p; x++) save[x] = dom[x];
    u128 d = dom[bx];
    for (int v = 0; v < p; v++) if ((d >> v) & 1) {
        f[bx] = v; asg[bx] = true;
        if (propagate(bx, v)) rec(n + 1);
        asg[bx] = false;
        for (int x = 0; x < p; x++) dom[x] = save[x];
    }
}

// Count the solutions with f(0) = 0, f(1) = a. Returns 0 if (0,0),(1,a) are already incompatible.
static int solve(int P, int E, int a) {
    p = P; e = E; Cs.clear(); sols = lin = nodes = 0;
    for (int x = 1; x < p; x++) {
        long long r = 1;
        for (int i = 0; i < e; i++) r = r * x % p;
        bool in = false;
        for (int c : Cs) if (c == r) in = true;
        if (!in) Cs.push_back((int)r);
    }
    u128 full = (((u128)1) << p) - 1;
    for (int x = 0; x < p; x++) { dom[x] = full; asg[x] = false; }
    const int init[2][2] = {{0, 0}, {1, a}};
    for (int k = 0; k < 2; k++) {
        int bx = init[k][0], v = init[k][1];
        if (!((dom[bx] >> v) & 1)) return 0;
        f[bx] = v; asg[bx] = true;
        if (!propagate(bx, v)) return 0;
    }
    rec(2);
    return 1;
}

int main(int argc, char** argv) {
    if (argc < 6) { fprintf(stderr, "usage: %s e pmin pmax nodelimit outfile\n", argv[0]); return 1; }
    int E = atoi(argv[1]), pmin = atoi(argv[2]), pmax = atoi(argv[3]);
    LIMIT = atoll(argv[4]);
    const char* out = argv[5];
    if (pmax > 127) { fprintf(stderr, "p must be at most 127\n"); return 1; }
    for (int P = pmin; P <= pmax; P++) {
        if (P < 3 || (P - 1) % E) continue;
        bool pr = true;
        for (int d = 2; d * d <= P; d++) if (P % d == 0) pr = false;
        if (!pr) continue;
        {   // resume: skip p already recorded
            FILE* g = fopen(out, "r");
            bool done = false;
            if (g) {
                char line[512], key[64];
                sprintf(key, "p=%d e=%d total", P, E);
                while (fgets(line, 512, g)) if (!strncmp(line, key, strlen(key))) done = true;
                fclose(g);
            }
            if (done) continue;
        }
        long long S = 0, L = 0, N = 0;
        int over = 0;
        for (int a = 1; a < P; a++) {
            if (!solve(P, E, a)) continue;
            S += sols; L += lin; N += nodes;
            if (LIMIT && nodes >= LIMIT) over++;
            if (sols != lin) {
                FILE* g = fopen(out, "a");
                fprintf(g, "NONLINEAR p=%d e=%d a=%d sols=%lld lin=%lld\n", P, E, a, sols, lin);
                fclose(g);
            }
        }
        FILE* g = fopen(out, "a");
        fprintf(g, "p=%d e=%d total sols=%lld linear=%lld expected_linear=%d nodes=%lld truncated_a=%d\n",
                P, E, S, L, (P - 1) - (P - 1) / E, N, over);
        fclose(g);
    }
    return 0;
}
