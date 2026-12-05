// fl_engine.cpp -- self-contained engine for the finite lemma FL(p) behind the
// gluing proof of Graham's rearrangement conjecture (see PROOF.md).
//
// Written from the definitions in PROOF.md, adapting the auditor's independent
// engines audit_direct.cpp / audit_engine.cpp (fable-daemon, 2026-12-04).  Only
// the C++17 standard library and std::thread / -pthread are used; no OpenMP, no
// external data.
//
// Objects (p an odd prime, Q = nonzero squares mod p, N = non-squares):
//   half-set X: subset of Z_p^* with sum 1, of
//     type 0: X subset of Q;  type 1: X subset of N;
//     type 2: X = {1} u Z with Z subset of N, sum Z = 0, Z != N.
//   walk of X in region R (R subset of Z_p \ {0,1}): an ordering x_1..x_k of X
//   whose proper prefix sums s_1..s_{k-1} are pairwise distinct and lie in R
//   (s_k = 1 automatically).  A profile is a bitmask of regions in which a walk
//   was found; a bit is set only after replay() accepted an explicit ordering.
//
// Modes:
//   direct P [THREADS]
//       every nonempty A subset of Z_p^* for p <= 23 gets an explicit ordering
//       with pairwise distinct partial sums, replayed from the definition.  No
//       symmetry reduction.
//   fl P REGIONS SMALLK [THREADS]
//       recompute FL(p) from the region file: enumerate every half-set exactly
//       once (tallies compared with a subset-sum DP), exhaustive inside-hole
//       profiles for |X| <= SMALLK, outside-hole profiles against a greedy
//       cover of holes for every half-set, balanced profiles for |X| > SMALLK,
//       then check (L1) and (L2) of PROOF.md.  Prints ACCEPT or REJECT.
//   selftest
//       replay-checker controls plus exhaustive-search vs brute-force agreement.
//
// Soundness: heuristic search may miss a walk, which can only make the lemma
// harder to satisfy; it can never invent one, because every reported walk is
// replayed from the definition before its bit is set.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <set>
#include <string>
#include <thread>
#include <utility>
#include <vector>

typedef uint64_t U;
typedef std::array<U, 4> PF;   // 256 profile bits

static int P = 0;              // prime
static U ZP = 0;               // bits 0..P-1
static std::vector<U> holes, bals;
static std::vector<int> cls[2];  // cls[0] = Q, cls[1] = N
static int nthreads = 1;

static double now_s() {
    return std::chrono::duration<double>(
               std::chrono::steady_clock::now().time_since_epoch())
        .count();
}

static bool is_prime(int n) {
    if (n < 2) return false;
    for (int d = 2; d * d <= n; d++)
        if (n % d == 0) return false;
    return true;
}

template <class F>
static void parallel(int nt, F f) {  // f(thread_id)
    std::vector<std::thread> th;
    for (int t = 1; t < nt; t++) th.emplace_back(f, t);
    f(0);
    for (auto &x : th) x.join();
}

// ---------------------------------------------------------------- replayers
// Definition-level replay of a walk: ord[0..k-1] must be an ordering of X, the
// proper prefix sums must be distinct and inside R (R inside Z_p\{0,1}), and
// the final prefix sum must be 1.
static bool replay_walk(U X, U R, const int *ord, int k) {
    bool used[64] = {false}, seen[64] = {false};
    int cnt = 0;
    for (int x = 0; x < 64; x++)
        if (X >> x & 1) cnt++;
    if (cnt != k) return false;
    int s = 0;
    for (int i = 0; i < k; i++) {
        int x = ord[i];
        if (x < 1 || x >= P) return false;
        if (!((X >> x) & 1)) return false;
        if (used[x]) return false;
        used[x] = true;
        s = (s + x) % P;
        if (i < k - 1) {
            if (s == 0 || s == 1) return false;
            if (!((R >> s) & 1)) return false;
            if (seen[s]) return false;
            seen[s] = true;
        }
    }
    return s == 1;
}

// Definition-level replay of a sequencing: ord[0..k-1] is an ordering of A and
// all partial sums (including 0) are pairwise distinct.
static bool replay_seq(U A, const int *ord, int k) {
    bool used[64] = {false}, seen[64] = {false};
    int cnt = 0;
    for (int x = 0; x < 64; x++)
        if (A >> x & 1) cnt++;
    if (cnt != k) return false;
    int s = 0;
    for (int i = 0; i < k; i++) {
        int x = ord[i];
        if (x < 1 || x >= P) return false;
        if (!((A >> x) & 1)) return false;
        if (used[x]) return false;
        used[x] = true;
        s = (s + x) % P;
        if (seen[s]) return false;
        seen[s] = true;
    }
    return true;
}

// ------------------------------------------------------------------ searcher
// Randomised DFS with a node budget and restarts.  If a run exhausts the whole
// tree inside its budget, no walk exists and the search stops.
struct Searcher {
    U rs;
    int ord[64];
    long budget;
    bool limited;
    unsigned long long nodes = 0;

    U rnd() {
        rs ^= rs << 13;
        rs ^= rs >> 7;
        rs ^= rs << 17;
        return rs;
    }

    // forb: residues that may not be visited as an interior prefix sum
    bool go(int d, int left, U rem, U forb, int s, bool randomize) {
        nodes++;
        if (left == 1) {
            ord[d] = __builtin_ctzll(rem);
            return true;
        }
        if (limited && --budget < 0) return false;
        U shifted = s ? (((forb >> s) | (forb << (P - s))) & ZP) : forb;
        U cand = rem & ~shifted;
        if (!cand) return false;
        int piv = randomize ? (int)(rnd() % (U)P) : 0;
        U hiPart = cand >> piv << piv, loPart = cand ^ hiPart;
        for (int pass = 0; pass < 2; pass++) {
            U m = pass ? loPart : hiPart;
            while (m) {
                int x = __builtin_ctzll(m);
                m &= m - 1;
                int t = s + x;
                if (t >= P) t -= P;
                ord[d] = x;
                if (go(d + 1, left - 1, rem & ~(1ULL << x), forb | (1ULL << t),
                       t, randomize))
                    return true;
                if (limited && budget < 0) return false;
            }
        }
        return false;
    }

    bool exhaustive(U X, U R) {
        int k = __builtin_popcountll(X);
        limited = false;
        if (!go(0, k, X, ZP & ~R, 0, false)) return false;
        return replay_walk(X, R, ord, k);
    }

    bool heuristic(U X, U R) {
        int k = __builtin_popcountll(X);
        if (k - 1 > __builtin_popcountll(R)) return false;
        limited = true;
        for (int a = 0; a < 250; a++) {
            budget = 60 + 30L * a + (k > 22 ? 2500 : 0);
            if (go(0, k, X, ZP & ~R, 0, true)) return replay_walk(X, R, ord, k);
            if (budget >= 0) return false;  // whole tree explored: no walk
        }
        return false;
    }
};

// Sequencing search for the direct mode: partial sums must be distinct, 0 is
// allowed.  No region restriction.
struct SeqSearcher {
    U rs = 88172645463325252ULL;
    int ord[32];
    long budget;
    bool lim;

    U rnd() {
        rs ^= rs << 13;
        rs ^= rs >> 7;
        rs ^= rs << 17;
        return rs;
    }

    bool go(int d, U rem, U seen, int s, bool rz) {
        if (!rem) return true;
        if (lim && --budget < 0) return false;
        U sh = s ? (((seen >> s) | (seen << (P - s))) & ZP) : seen;
        U c = rem & ~sh;
        if (!c) return false;
        int piv = rz ? (int)(rnd() % (U)P) : 0;
        U a = c >> piv << piv, b = c ^ a;
        for (int ps = 0; ps < 2; ps++) {
            U m = ps ? b : a;
            while (m) {
                int x = __builtin_ctzll(m);
                m &= m - 1;
                int t = (s + x) % P;
                ord[d] = x;
                if (go(d + 1, rem & ~(1ULL << x), seen | (1ULL << t), t, rz))
                    return true;
                if (lim && budget < 0) return false;
            }
        }
        return false;
    }

    bool solve(U A) {
        lim = true;
        for (int a = 0; a < 50; a++) {
            budget = 200 + 100 * a;
            if (go(0, A, 0, 0, true)) return true;
        }
        lim = false;
        return go(0, A, 0, 0, false);
    }
};

// ------------------------------------------------------------------- helpers
static inline bool pf_hit(const PF &a, const PF &b) {
    return (a[0] & b[0]) | (a[1] & b[1]) | (a[2] & b[2]) | (a[3] & b[3]);
}
static std::string pf_hex(const PF &a) {
    char b[80];
    snprintf(b, 80, "%016llx%016llx%016llx%016llx", (unsigned long long)a[3],
             (unsigned long long)a[2], (unsigned long long)a[1],
             (unsigned long long)a[0]);
    return b;
}

static void setup(int p) {
    P = p;
    ZP = (p >= 64) ? ~0ULL : ((1ULL << p) - 1);
    bool sq[64] = {false};
    for (int x = 1; x < p; x++) sq[(x * x) % p] = true;
    for (int x = 1; x < p; x++) cls[sq[x] ? 0 : 1].push_back(x);
}

// Read "H hex" / "B hex" lines; validates the region axioms of PROOF.md.
static bool load_regions(const char *fn) {
    std::ifstream f(fn);
    if (!f) {
        fprintf(stderr, "REJECT cannot open region file\n");
        return false;
    }
    std::string t, s;
    while (f >> t >> s) {
        U R = strtoull(s.c_str(), 0, 16);
        if ((R & 3ULL) || (R >> P)) {
            fprintf(stderr, "REJECT region not inside Z_p\\{0,1}\n");
            return false;
        }
        if (t == "H") {
            holes.push_back(R);
        } else if (t == "B") {
            for (int x = 2; x < P; x++)
                if ((R >> x & 1) && (R >> ((1 - x + P) % P) & 1)) {
                    fprintf(stderr, "REJECT balanced region meets its mirror\n");
                    return false;
                }
            bals.push_back(R);
        } else {
            fprintf(stderr, "REJECT bad region line\n");
            return false;
        }
    }
    if (holes.empty()) {
        fprintf(stderr, "REJECT no holes\n");
        return false;
    }
    if (holes.size() > 256 || bals.size() > 256) {
        fprintf(stderr, "REJECT region count\n");
        return false;
    }
    return true;
}

// Types a such that {a,b} is a required type pair (PROOF.md, FL(p)).
static std::vector<int> partners(int b) {
    if (P % 4 == 3) {
        if (b == 0) return {0};
        if (b == 1) return {1, 2};
        return {1};
    }
    if (b == 0) return {1, 2};
    return {0};
}

// cnt[k][r] = number of k-subsets of elems with sum r mod p (subset-sum DP).
static std::vector<std::vector<long long>> dp_counts(const std::vector<int> &el) {
    int n = (int)el.size();
    std::vector<std::vector<long long>> cnt(n + 1,
                                            std::vector<long long>(P, 0));
    cnt[0][0] = 1;
    for (int e : el)
        for (int k = n - 1; k >= 0; k--)
            for (int r = 0; r < P; r++)
                if (cnt[k][r]) cnt[k + 1][(r + e) % P] += cnt[k][r];
    return cnt;
}

// every subset of cls[c] of size <= maxsz, as (mask, sum mod p)
static void combos(int c, int idx, int sz, int maxsz, U mask, int sum,
                   std::vector<std::pair<U, int>> &out) {
    out.push_back({mask, sum});
    if (sz == maxsz) return;
    for (int i = idx; i < (int)cls[c].size(); i++)
        combos(c, i + 1, sz + 1, maxsz, mask | (1ULL << cls[c][i]),
               (sum + cls[c][i]) % P, out);
}

// -------------------------------------------------------------------- direct
static int mode_direct(int p, int nt) {
    if (!is_prime(p) || p < 3 || p > 23) {
        fprintf(stderr, "direct mode needs an odd prime p <= 23\n");
        return 2;
    }
    setup(p);
    long N = 1L << (p - 1);  // A = m << 1, m in [1, N)
    std::atomic<long> next(1);
    std::atomic<long> fails(0), total(0);
    double t0 = now_s();
    parallel(nt, [&](int tid) {
        SeqSearcher S;
        S.rs += (U)tid * 7919ULL;
        long lf = 0, lt = 0;
        for (;;) {
            long m = next.fetch_add(1);
            if (m >= N) break;
            U A = ((U)m) << 1;
            lt++;
            int k = __builtin_popcountll(A);
            if (!S.solve(A) || !replay_seq(A, S.ord, k)) lf++;
        }
        fails += lf;
        total += lt;
    });
    long f = fails.load(), tot = total.load();
    bool ok = (f == 0 && tot == N - 1);
    printf("direct p=%d: subsets=%ld (expected %ld) failures=%ld threads=%d "
           "time=%.2fs -> %s\n",
           p, tot, N - 1, f, nt, now_s() - t0, ok ? "ACCEPT" : "REJECT");
    return ok ? 0 : 1;
}

// ------------------------------------------------------------------------ fl
static int mode_fl(int p, const char *regfile, int smallk, int nt) {
    if (!is_prime(p) || p < 3 || p > 61) {
        fprintf(stderr, "fl mode needs an odd prime 3 <= p <= 61\n");
        return 2;
    }
    if (smallk < 1 || smallk >= 30) {
        fprintf(stderr, "bad smallk\n");
        return 2;
    }
    setup(p);
    if (!load_regions(regfile)) return 3;
    int h = (p - 1) / 2;
    double t0 = now_s();

    // Independent expected tallies.
    std::vector<std::vector<long long>> dq = dp_counts(cls[0]), dn = dp_counts(cls[1]);
    long long exp[3][64] = {};
    int sumN = 0;
    for (int x : cls[1]) sumN = (sumN + x) % p;
    for (int k = 1; k <= h; k++) {
        exp[0][k] = dq[k][1];
        exp[1][k] = dn[k][1];
    }
    for (int z = 0; z <= h; z++)
        exp[2][z + 1] = dn[z][0] - ((z == h && sumN == 0) ? 1 : 0);

    // ---- small half-sets: exhaustive inside-hole profiles
    std::vector<std::pair<U, int>> small_sets;
    long long scnt[3][64] = {};
    for (int c = 0; c < 2; c++) {
        std::vector<std::pair<U, int>> v;
        combos(c, 0, 0, smallk, 0, 0, v);
        for (auto &e : v) {
            int k = __builtin_popcountll(e.first);
            if (e.second == 1) {
                scnt[c][k]++;
                small_sets.push_back({e.first, c});
            }
            if (c == 1 && e.second == 0 && k <= smallk - 1 && k < h) {
                scnt[2][k + 1]++;
                small_sets.push_back({e.first | 2ULL, 2});
            }
        }
    }
    std::vector<PF> iprof(small_sets.size());
    {
        std::atomic<size_t> next(0);
        parallel(nt, [&](int tid) {
            Searcher S;
            S.rs = 12345 + (U)tid * 1000003ULL;
            for (;;) {
                size_t i = next.fetch_add(64);
                if (i >= small_sets.size()) break;
                size_t stop = std::min(i + 64, small_sets.size());
                for (size_t j = i; j < stop; j++) {
                    PF q{};
                    U X = small_sets[j].first;
                    for (size_t t = 0; t < holes.size(); t++)
                        if (S.exhaustive(X, holes[t]))
                            q[t >> 6] |= 1ULL << (t & 63);
                    iprof[j] = q;
                }
            }
        });
    }
    std::set<PF> I[3];
    for (size_t i = 0; i < small_sets.size(); i++)
        I[small_sets[i].second].insert(iprof[i]);

    // ---- greedy cover J[b]: holes hitting every inside profile of a partner type
    std::vector<int> J[3];
    bool Jok[3];
    for (int b = 0; b < 3; b++) {
        std::vector<PF> need;
        for (int a : partners(b))
            for (auto &q : I[a]) need.push_back(q);
        Jok[b] = true;
        while (!need.empty()) {
            int best = -1;
            size_t bc = 0;
            for (size_t j = 0; j < holes.size(); j++) {
                size_t c = 0;
                for (auto &q : need)
                    if (q[j >> 6] >> (j & 63) & 1) c++;
                if (c > bc) {
                    bc = c;
                    best = (int)j;
                }
            }
            if (best < 0) {  // an empty inside profile: (L1) cannot hold
                Jok[b] = false;
                break;
            }
            J[b].push_back(best);
            std::vector<PF> nn;
            for (auto &q : need)
                if (!(q[best >> 6] >> (best & 63) & 1)) nn.push_back(q);
            need.swap(nn);
        }
    }

    // ---- main pass: every half-set exactly once (meet in the middle)
    int LB = std::min(h, 16), HBITS = h - LB;
    long NCH = 2L << HBITS;
    std::vector<std::vector<uint32_t>> bucket[2];
    std::vector<U> lowmask[2];
    for (int c = 0; c < 2; c++) {
        bucket[c].assign(p, {});
        lowmask[c].assign(1u << LB, 0);
        std::vector<uint8_t> ls(1u << LB, 0);
        for (uint32_t m = 1; m < (1u << LB); m++) {
            int b = __builtin_ctz(m);
            uint32_t r = m & (m - 1);
            lowmask[c][m] = lowmask[c][r] | (1ULL << cls[c][b]);
            ls[m] = (ls[r] + cls[c][b]) % p;
        }
        for (uint32_t m = 0; m < (1u << LB); m++) bucket[c][ls[m]].push_back(m);
    }

    struct Acc {
        long long cnt[3][64] = {};
        long long njc[3] = {}, excl = 0;
        std::set<std::pair<int, PF>> EXC, BAL;
        unsigned long long nodes = 0;
    };
    std::vector<Acc> acc(nt);
    std::atomic<long> next(0);

    parallel(nt, [&](int tid) {
        Searcher S;
        S.rs = 0x9E3779B97F4A7C15ULL * (U)(tid + 1);
        Acc &a = acc[tid];
        long lj[3] = {}, le = 0;
        for (;;) {
            long ci = next.fetch_add(1);
            if (ci >= NCH) break;
            int c = (int)(ci >> HBITS);
            long hb = ci & ((1L << HBITS) - 1);
            U hm = 0;
            int hs = 0;
            for (int j = 0; j < HBITS; j++)
                if (hb >> j & 1) {
                    hm |= 1ULL << cls[c][LB + j];
                    hs += cls[c][LB + j];
                }
            hs %= p;
            for (int pass = 0; pass < (c == 1 ? 2 : 1); pass++) {
                int ty = pass == 0 ? c : 2;
                int target = ((pass == 0 ? 1 : 0) - hs + p) % p;
                for (uint32_t lm : bucket[c][target]) {
                    U X = hm | lowmask[c][lm];
                    if (ty == 2) {
                        if (__builtin_popcountll(X) == h) {  // Z = N excluded
                            le++;
                            continue;
                        }
                        X |= 2ULL;
                    }
                    int k = __builtin_popcountll(X);
                    a.cnt[ty][k]++;
                    bool all = Jok[ty];
                    if (all)
                        for (int j : J[ty])
                            if (!S.heuristic(X, ZP & ~3ULL & ~holes[j])) {
                                all = false;
                                break;
                            }
                    if (all) {
                        lj[ty]++;
                    } else {
                        PF q{};
                        for (size_t j = 0; j < holes.size(); j++)
                            if (S.heuristic(X, ZP & ~3ULL & ~holes[j]))
                                q[j >> 6] |= 1ULL << (j & 63);
                        a.EXC.insert({ty, q});
                    }
                    if (k > smallk) {
                        PF q{};
                        for (size_t j = 0; j < bals.size(); j++)
                            if (S.heuristic(X, bals[j])) q[j >> 6] |= 1ULL << (j & 63);
                        a.BAL.insert({ty, q});
                    }
                }
            }
        }
        for (int t = 0; t < 3; t++) a.njc[t] += lj[t];
        a.excl += le;
        a.nodes += S.nodes;
    });

    // ---- merge and check
    long long cnt[3][64] = {}, njc[3] = {}, excl = 0;
    std::set<std::pair<int, PF>> EXC, BAL;
    unsigned long long nodes = 0;
    for (auto &a : acc) {
        for (int t = 0; t < 3; t++) {
            njc[t] += a.njc[t];
            for (int k = 0; k < 64; k++) cnt[t][k] += a.cnt[t][k];
        }
        excl += a.excl;
        nodes += a.nodes;
        EXC.insert(a.EXC.begin(), a.EXC.end());
        BAL.insert(a.BAL.begin(), a.BAL.end());
    }

    int bad = 0;
    const char *why = "";
    // tally: every half-set enumerated exactly once
    for (int t = 0; t < 3 && !bad; t++)
        for (int k = 0; k < 64; k++)
            if (cnt[t][k] != exp[t][k]) {
                bad = 1;
                why = "half-set tally differs from subset-sum DP";
                printf("  type %d size %d: engine %lld, DP %lld\n", t, k,
                       cnt[t][k], exp[t][k]);
            }
    for (int t = 0; t < 3 && !bad; t++)
        for (int k = 0; k <= smallk; k++)
            if (scnt[t][k] != exp[t][k]) {
                bad = 1;
                why = "small half-set tally differs from subset-sum DP";
            }
    long long want_excl = (sumN == 0) ? 1 : 0;
    if (!bad && excl != want_excl) {
        bad = 1;
        why = "excluded Z = N count wrong";
    }
    // (L1): every small half-set of a partner type shares a hole with the
    // outside profile of every half-set
    long long nexc = 0;
    std::set<PF> BALs[3];
    for (auto &e : BAL) BALs[e.first].insert(e.second);
    for (int b = 0; b < 3 && !bad; b++) {
        std::vector<PF> need;
        for (int x : partners(b))
            for (auto &q : I[x]) need.push_back(q);
        PF jm{};
        if (Jok[b])
            for (int j : J[b]) jm[j >> 6] |= 1ULL << (j & 63);
        bool cover_ok = Jok[b];
        for (auto &q : need)
            if (!pf_hit(q, jm)) cover_ok = false;
        if (!cover_ok) {
            bad = 1;
            why = "(L1) violated: cover holes miss an inside profile";
            break;
        }
        for (auto &e : EXC) {
            if (e.first != b) continue;
            nexc++;
            for (auto &q : need)
                if (!pf_hit(q, e.second)) {
                    bad = 1;
                    why = "(L1) violated: outside profile misses every inside profile";
                }
        }
    }
    // (L2): balanced profiles of required type pairs intersect
    long long npairs = 0;
    for (int b = 0; b < 3 && !bad; b++)
        for (int x : partners(b))
            for (auto &u : BALs[x])
                for (auto &v : BALs[b]) {
                    npairs++;
                    if (!pf_hit(u, v)) {
                        bad = 1;
                        why = "(L2) violated: balanced profiles are disjoint";
                    }
                }

    long long tot = 0;
    for (int t = 0; t < 3; t++)
        for (int k = 0; k < 64; k++) tot += cnt[t][k];
    printf("FL p=%d: half-sets=%lld (+%lld excluded) holes=%zu balanced=%zu "
           "smallk=%d\n",
           p, tot, excl, holes.size(), bals.size(), smallk);
    printf("  small half-sets=%zu inside-profiles=%zu/%zu/%zu  cover sizes=%zu,%zu,%zu\n",
           small_sets.size(), I[0].size(), I[1].size(), I[2].size(), J[0].size(),
           J[1].size(), J[2].size());
    printf("  cover-complete=%lld,%lld,%lld  exceptional outside profiles=%zu "
           "(L1-checked %lld)  (L2) pairs=%lld  nodes=%llu  threads=%d\n",
           njc[0], njc[1], njc[2], EXC.size(), nexc, npairs, nodes, nt);
    if (bad) {
        printf("  %s\n", why);
        printf("FL p=%d time=%.2fs -> REJECT\n", p, now_s() - t0);
        return 1;
    }
    printf("FL p=%d time=%.2fs -> ACCEPT\n", p, now_s() - t0);
    return 0;
}

// ------------------------------------------------------------------ selftest
static int mode_selftest() {
    setup(7);
    int fails = 0;
    U R = ZP & ~3ULL;
    U X = (1ULL << 3) | (1ULL << 5);  // {3,5}, sum 8 = 1 mod 7
    int good[2] = {3, 5}, bad1[2] = {3, 3}, bad2[2] = {3, 4}, bad3[2] = {5, 3};
    if (!replay_walk(X, R, good, 2)) { puts("FAIL: good walk rejected"); fails++; }
    if (replay_walk(X, R, bad1, 2)) { puts("FAIL: repeated element accepted"); fails++; }
    if (replay_walk(X, R, bad2, 2)) { puts("FAIL: foreign element accepted"); fails++; }
    if (replay_walk(X, R & ~(1ULL << 5), bad3, 2)) {
        puts("FAIL: walk leaving region accepted");
        fails++;
    }
    U Y = (1ULL << 1) | (1ULL << 2) | (1ULL << 5);  // {1,2,5}, sum 8 = 1
    int o1[3] = {1, 2, 5}, o2[3] = {2, 5, 1}, o3[3] = {5, 1, 2};
    if (replay_walk(Y, R, o1, 3)) { puts("FAIL: prefix sum 1 accepted"); fails++; }
    if (replay_walk(Y, R, o2, 3)) { puts("FAIL: prefix sum 0 accepted"); fails++; }
    if (!replay_walk(Y, R, o3, 3)) { puts("FAIL: good 3-walk rejected"); fails++; }

    // exhaustive search must agree with brute force on existence
    setup(11);
    Searcher S;
    S.rs = 99;
    int checked = 0;
    for (U A = 2; A < (1ULL << 11); A += 2) {
        int s = 0, k = 0, el[11];
        for (int x = 1; x < 11; x++)
            if (A >> x & 1) {
                s += x;
                el[k++] = x;
            }
        if (s % 11 != 1 || k > 7) continue;
        for (int rep = 0; rep < 6; rep++) {
            U Rg = S.rnd() & ZP & ~3ULL;
            std::sort(el, el + k);
            bool bf = false;
            do {
                if (replay_walk(A, Rg, el, k)) {
                    bf = true;
                    break;
                }
            } while (std::next_permutation(el, el + k));
            bool ex = S.exhaustive(A, Rg), he = S.heuristic(A, Rg);
            if (ex != bf) {
                puts("FAIL: exhaustive search disagrees with brute force");
                fails++;
            }
            if (he && !bf) {
                puts("FAIL: heuristic found a nonexistent walk");
                fails++;
            }
            checked++;
        }
    }
    // sequencing replay controls
    setup(7);
    int q1[4] = {2, 3, 5, 4}, q2[4] = {5, 3, 4, 2};
    U Q = (1ULL << 2) | (1ULL << 3) | (1ULL << 4) | (1ULL << 5);
    if (!replay_seq(Q, q1, 4)) { puts("FAIL: valid sequencing rejected"); fails++; }
    if (replay_seq(Q, q2, 4)) { puts("FAIL: duplicate partial sum accepted"); fails++; }
    printf("selftest: %d search/brute-force comparisons, failures=%d\n", checked, fails);
    puts(fails ? "SELFTEST FAIL" : "SELFTEST OK");
    return fails ? 1 : 0;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr,
                "usage: fl_engine direct P [THREADS] | fl P REGIONS SMALLK "
                "[THREADS] | selftest\n");
        return 2;
    }
    std::string m = argv[1];
    if (m == "direct") {
        if (argc < 3) return 2;
        int nt = argc > 3 ? atoi(argv[3]) : 1;
        return mode_direct(atoi(argv[2]), nt < 1 ? 1 : nt);
    }
    if (m == "fl") {
        if (argc < 5) return 2;
        int nt = argc > 5 ? atoi(argv[5]) : 1;
        return mode_fl(atoi(argv[2]), argv[3], atoi(argv[4]), nt < 1 ? 1 : nt);
    }
    if (m == "selftest") return mode_selftest();
    fprintf(stderr, "unknown mode\n");
    return 2;
}
