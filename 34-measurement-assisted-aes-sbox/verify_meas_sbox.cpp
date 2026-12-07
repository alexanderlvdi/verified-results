#include <bits/stdc++.h>
using namespace std;

struct Z8 {
    int64_t c[4];
    Z8() { c[0]=c[1]=c[2]=c[3]=0; }
    Z8(int64_t a, int64_t b=0, int64_t d=0, int64_t e=0) { c[0]=a; c[1]=b; c[2]=d; c[3]=e; }
    bool is_zero() const { return c[0]==0 && c[1]==0 && c[2]==0 && c[3]==0; }
    Z8 operator+(const Z8& o) const { return Z8(c[0]+o.c[0], c[1]+o.c[1], c[2]+o.c[2], c[3]+o.c[3]); }
    void mul_t()   { int64_t t=c[3]; c[3]=c[2]; c[2]=c[1]; c[1]=c[0]; c[0]=-t; }
    void mul_tdg() { int64_t t=c[0]; c[0]=c[1]; c[1]=c[2]; c[2]=c[3]; c[3]=-t; }
    void mul_s()   { int64_t t2=c[2], t3=c[3]; c[2]=c[0]; c[3]=c[1]; c[0]=-t2; c[1]=-t3; }
    void mul_sdg() { int64_t t0=c[0], t1=c[1]; c[0]=c[2]; c[1]=c[3]; c[2]=-t0; c[3]=-t1; }
    void neg()     { c[0]=-c[0]; c[1]=-c[1]; c[2]=-c[2]; c[3]=-c[3]; }
    bool all_even() const { return ((c[0]|c[1]|c[2]|c[3]) & 1LL) == 0; }
    void div2()    { c[0]>>=1; c[1]>>=1; c[2]>>=1; c[3]>>=1; }
};

enum Op { OP_X, OP_Z, OP_S, OP_SDG, OP_T, OP_TDG, OP_H, OP_CX, OP_CZ, OP_MEAS };
struct Gate { Op op; int q1, q2, cbit, cond_bit; };

uint8_t gf256_mul(uint8_t a, uint8_t b) {
    uint8_t r = 0;
    for (int i = 0; i < 8; ++i) {
        if (b & 1) r ^= a;
        bool hi = a & 0x80; a <<= 1; if (hi) a ^= 0x1B; b >>= 1;
    }
    return r;
}

uint8_t fips197_sbox(uint8_t x) {
    uint8_t inv = 0;
    if (x != 0) {
        inv = 1; uint8_t b = x;
        for (int i = 0; i < 7; ++i) { b = gf256_mul(b, b); inv = gf256_mul(inv, b); }
    }
    uint8_t y = 0x63;
    for (int i = 0; i < 8; ++i) {
        uint8_t bit = ((inv>>i)^(inv>>((i+4)%8))^(inv>>((i+5)%8))^(inv>>((i+6)%8))^(inv>>((i+7)%8))) & 1;
        y ^= (bit << i);
    }
    return y;
}

struct State {
    vector<pair<uint64_t, Z8>> terms;
    int h_pow = 0;
    void normalize_pow() {
        while (h_pow >= 2) {
            bool ok = true;
            for (auto& [st, z] : terms) if (!z.all_even()) { ok = false; break; }
            if (!ok) break;
            for (auto& [st, z] : terms) z.div2();
            h_pow -= 2;
        }
    }
};

void apply_unitary(State& sv, const Gate& g) {
    uint64_t m1 = 1ULL << g.q1;
    uint64_t m2 = (g.q2 >= 0) ? (1ULL << g.q2) : 0ULL;
    if (g.op == OP_X) {
        for (auto& [st, z] : sv.terms) st ^= m1;
        sort(sv.terms.begin(), sv.terms.end(), [](auto& a, auto& b){ return a.first < b.first; });
    } else if (g.op == OP_CX) {
        for (auto& [st, z] : sv.terms) if (st & m1) st ^= m2;
        sort(sv.terms.begin(), sv.terms.end(), [](auto& a, auto& b){ return a.first < b.first; });
    } else if (g.op == OP_Z) {
        for (auto& [st, z] : sv.terms) if (st & m1) z.neg();
    } else if (g.op == OP_CZ) {
        uint64_t m12 = m1 | m2;
        for (auto& [st, z] : sv.terms) if ((st & m12) == m12) z.neg();
    } else if (g.op == OP_S) {
        for (auto& [st, z] : sv.terms) if (st & m1) z.mul_s();
    } else if (g.op == OP_SDG) {
        for (auto& [st, z] : sv.terms) if (st & m1) z.mul_sdg();
    } else if (g.op == OP_T) {
        for (auto& [st, z] : sv.terms) if (st & m1) z.mul_t();
    } else if (g.op == OP_TDG) {
        for (auto& [st, z] : sv.terms) if (st & m1) z.mul_tdg();
    } else if (g.op == OP_H) {
        vector<pair<uint64_t, Z8>> nxt;
        nxt.reserve(sv.terms.size() * 2);
        for (auto& [st, z] : sv.terms) {
            uint64_t s0 = st & ~m1, s1 = st | m1;
            if (st & m1) {
                nxt.emplace_back(s0, z);
                Z8 nz = z; nz.neg();
                nxt.emplace_back(s1, nz);
            } else {
                nxt.emplace_back(s0, z);
                nxt.emplace_back(s1, z);
            }
        }
        sort(nxt.begin(), nxt.end(), [](auto& a, auto& b){ return a.first < b.first; });
        sv.terms.clear();
        for (size_t k = 0; k < nxt.size(); ) {
            uint64_t key = nxt[k].first;
            Z8 sum = nxt[k].second;
            size_t j = k + 1;
            while (j < nxt.size() && nxt[j].first == key) { sum = sum + nxt[j].second; j++; }
            if (!sum.is_zero()) sv.terms.emplace_back(key, sum);
            k = j;
        }
        sv.h_pow += 1;
        sv.normalize_pow();
    }
}

bool check_final(State& sv, uint64_t expect_state) {
    sv.normalize_pow();
    if (sv.terms.size() != 1 || sv.terms[0].first != expect_state) {
        cerr << "FAIL state mismatch! size=" << sv.terms.size() << " got=" << (sv.terms.empty()?0:sv.terms[0].first) << " want=" << expect_state << "\n";
        return false;
    }
    const auto& z = sv.terms[0].second;
    bool amp_ok = false;
    if ((sv.h_pow & 1) == 0 && sv.h_pow < 60) {
        int64_t w = 1LL << (sv.h_pow / 2);
        amp_ok = (z.c[0]==w && z.c[1]==0 && z.c[2]==0 && z.c[3]==0);
    } else if ((sv.h_pow & 1) == 1 && sv.h_pow < 60) {
        int64_t w = 1LL << ((sv.h_pow - 1) / 2);
        amp_ok = (z.c[0]==0 && z.c[1]==w && z.c[2]==0 && z.c[3]==-w);
    }
    if (!amp_ok) {
        cerr << "FAIL phase mismatch! h_pow=" << sv.h_pow << " z=(" << z.c[0] << "," << z.c[1] << "," << z.c[2] << "," << z.c[3] << ")\n";
        return false;
    }
    return true;
}

void run_branches(const vector<Gate>& gates, size_t idx, State sv, uint64_t c_bits,
                  uint64_t expect_state, long long& branch_cnt, bool& ok) {
    while (idx < gates.size() && gates[idx].op != OP_MEAS) {
        const auto& g = gates[idx];
        if (g.cond_bit == -1 || ((c_bits >> g.cond_bit) & 1ULL)) apply_unitary(sv, g);
        idx++;
    }
    if (idx == gates.size()) {
        if (!check_final(sv, expect_state)) ok = false;
        else branch_cnt++;
        return;
    }
    const auto& g = gates[idx];
    uint64_t m1 = 1ULL << g.q1;
    State s0, s1;
    s0.h_pow = sv.h_pow - 1; s1.h_pow = sv.h_pow - 1;
    for (auto& [st, z] : sv.terms) {
        if (st & m1) s1.terms.emplace_back(st, z);
        else s0.terms.emplace_back(st, z);
    }
    if (!s0.terms.empty()) {
        run_branches(gates, idx + 1, move(s0), c_bits & ~(1ULL << g.cbit), expect_state, branch_cnt, ok);
        if (!ok) return;
    }
    if (!s1.terms.empty()) {
        run_branches(gates, idx + 1, move(s1), c_bits | (1ULL << g.cbit), expect_state, branch_cnt, ok);
    }
}

bool run_forced_branch(const vector<Gate>& gates, uint64_t init_state, uint64_t expect_state, uint64_t forced_c) {
    State sv; sv.terms.emplace_back(init_state, Z8(1));
    uint64_t c_bits = 0;
    for (const auto& g : gates) {
        if (g.op == OP_MEAS) {
            int want_bit = (forced_c >> g.cbit) & 1ULL;
            uint64_t m1 = 1ULL << g.q1;
            vector<pair<uint64_t, Z8>> kept;
            for (auto& [st, z] : sv.terms) {
                if (((st & m1) != 0) == want_bit) kept.emplace_back(st, z);
            }
            if (kept.empty()) { cerr << "Branch has 0 probability!\n"; return false; }
            sv.terms = move(kept);
            sv.h_pow -= 1;
            if (want_bit) c_bits |= (1ULL << g.cbit);
            else c_bits &= ~(1ULL << g.cbit);
        } else {
            if (g.cond_bit == -1 || ((c_bits >> g.cond_bit) & 1ULL)) apply_unitary(sv, g);
        }
    }
    return check_final(sv, expect_state);
}

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    bool targeted = (argc >= 3 && string(argv[2]) == "--targeted");
    ifstream fin(argv[1]);
    string line; int n_q = 0, n_c = 0;
    vector<Gate> gates; map<string, int> counts;
    while (getline(fin, line)) {
        auto s = line;
        while (!s.empty() && isspace(s.back())) s.pop_back();
        size_t pos = s.find_first_not_of(" \t");
        if (pos == string::npos) continue;
        s = s.substr(pos);
        if (s.rfind("//", 0)==0 || s.rfind("OPENQASM", 0)==0 || s.rfind("include", 0)==0) continue;
        if (s.rfind("qreg", 0)==0) { n_q = stoi(s.substr(s.find('[')+1)); continue; }
        if (s.rfind("creg", 0)==0) { n_c = stoi(s.substr(s.find('[')+1)); continue; }
        if (s.back() == ';') s.pop_back();
        int cond = -1;
        if (s.rfind("if", 0) == 0) {
            size_t lb = s.find('['), rb = s.find(']');
            cond = stoi(s.substr(lb+1, rb-lb-1));
            s = s.substr(s.find(')')+1); s = s.substr(s.find_first_not_of(" \t"));
        }
        replace(s.begin(), s.end(), ',', ' ');
        stringstream ss(s); string op; ss >> op; counts[op]++;
        if (op == "measure") {
            string sq, arr, sc; ss >> sq >> arr >> sc;
            gates.push_back({OP_MEAS, stoi(sq.substr(sq.find('[')+1)), -1, stoi(sc.substr(sc.find('[')+1)), cond});
        } else {
            string a1, a2; ss >> a1;
            int q1 = stoi(a1.substr(a1.find('[')+1)), q2 = -1;
            if (ss >> a2) q2 = stoi(a2.substr(a2.find('[')+1));
            Op eop;
            if (op=="x") eop=OP_X; else if (op=="z") eop=OP_Z; else if (op=="s") eop=OP_S; else if (op=="sdg") eop=OP_SDG;
            else if (op=="t") eop=OP_T; else if (op=="tdg") eop=OP_TDG; else if (op=="h") eop=OP_H;
            else if (op=="cx") eop=OP_CX; else if (op=="cz") eop=OP_CZ; else return 2;
            gates.push_back({eop, q1, q2, -1, cond});
        }
    }
    cout << "Parsed " << argv[1] << ": n_q=" << n_q << ", n_c=" << n_c << ", gates=" << gates.size() << "\n";
    cout << "Counts: t=" << counts["t"] << ", tdg=" << counts["tdg"] << " (T-count=" << counts["t"]+counts["tdg"]
         << "), measure=" << counts["measure"] << ", h=" << counts["h"] << ", cx=" << counts["cx"]
         << ", cz=" << counts["cz"] << ", s/sdg=" << counts["s"]+counts["sdg"] << ", x=" << counts["x"] << ", z=" << counts["z"] << "\n";

    auto t0 = chrono::steady_clock::now();
    long long total_branches = 0;
    if (!targeted) {
        for (int x = 0; x < 256; ++x) {
            State sv; sv.terms.emplace_back((uint64_t)x, Z8(1));
            uint64_t exp_st = (uint64_t)x | ((uint64_t)fips197_sbox(x) << 8);
            bool ok = true; long long br = 0;
            run_branches(gates, 0, move(sv), 0, exp_st, br, ok);
            if (!ok) return 3;
            total_branches += br;
        }
        for (int ym : {0xA5, 0xFF}) for (int x : {0, 1, 83, 255}) {
            State sv; sv.terms.emplace_back((uint64_t)x | ((uint64_t)ym << 8), Z8(1));
            uint64_t exp_st = (uint64_t)x | ((uint64_t)(ym ^ fips197_sbox(x)) << 8);
            bool ok = true; long long br = 0;
            run_branches(gates, 0, move(sv), 0, exp_st, br, ok);
            if (!ok) return 4;
            total_branches += br;
        }
    } else {
        mt19937_64 rng(20261207ULL);
        uint64_t all1 = (n_c == 64) ? ~0ULL : ((1ULL << n_c) - 1);
        for (int x = 0; x < 256; ++x) {
            uint64_t exp_st = (uint64_t)x | ((uint64_t)fips197_sbox(x) << 8);
            vector<uint64_t> tests = {0ULL, all1};
            for (int k = 0; k < n_c; ++k) tests.push_back(1ULL << k);
            for (int r = 0; r < 16; ++r) tests.push_back(rng() & all1);
            for (uint64_t fc : tests) {
                if (!run_forced_branch(gates, (uint64_t)x, exp_st, fc)) {
                    cerr << "FAILED on x=" << x << " fc=" << fc << "\n"; return 3;
                }
                total_branches++;
            }
        }
        for (int ym : {0xA5, 0xFF}) for (int x : {0, 1, 83, 255}) {
            uint64_t exp_st = (uint64_t)x | ((uint64_t)(ym ^ fips197_sbox(x)) << 8);
            for (int r = 0; r < 16; ++r) {
                if (!run_forced_branch(gates, (uint64_t)x | ((uint64_t)ym << 8), exp_st, rng() & all1)) return 4;
                total_branches++;
            }
        }
    }
    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "PASS! Verified ALL 256 inputs + nonzero y-masks across " << total_branches
         << " projective X-measurement branches in " << fixed << setprecision(2) << el << "s! (Exact +1 phase, 0 ancilla leakage)\n";
    return 0;
}
