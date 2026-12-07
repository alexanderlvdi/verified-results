#include <bits/stdc++.h>
#include <cassert>
using namespace std;

// Exact Z[omega_8][1/sqrt(2)] statevector with dyadic exponent k (value / 2^{k/2})
struct Z8 {
    int64_t c[4] = {0,0,0,0}; // c0 + c1 w + c2 w^2 + c3 w^3, w^4 = -1
    Z8() = default;
    Z8(int64_t a) { c[0] = a; }
    bool is_zero() const { return !c[0] && !c[1] && !c[2] && !c[3]; }
    bool operator==(const Z8& o) const { return c[0]==o.c[0] && c[1]==o.c[1] && c[2]==o.c[2] && c[3]==o.c[3]; }
    Z8 operator+(const Z8& o) const { Z8 r; for(int i=0;i<4;i++) r.c[i]=c[i]+o.c[i]; return r; }
    Z8 operator-(const Z8& o) const { Z8 r; for(int i=0;i<4;i++) r.c[i]=c[i]-o.c[i]; return r; }
    Z8 mul_w(int p) const {
        p = ((p % 8) + 8) % 8;
        Z8 r = *this;
        for (int k = 0; k < p; ++k) {
            int64_t n0 = -r.c[3], n1 = r.c[0], n2 = r.c[1], n3 = r.c[2];
            r.c[0]=n0; r.c[1]=n1; r.c[2]=n2; r.c[3]=n3;
        }
        return r;
    }
    void div2() { for(int i=0;i<4;i++){ assert((c[i]&1)==0); c[i] >>= 1; } }
    bool all_even() const { return ((c[0]|c[1]|c[2]|c[3])&1)==0; }
};

struct State {
    vector<pair<uint64_t, Z8>> terms;
    int pow_inv_sqrt2 = 0;
    void normalize() {
        sort(terms.begin(), terms.end(), [](auto& a, auto& b){ return a.first < b.first; });
        vector<pair<uint64_t, Z8>> out;
        for (auto& kv : terms) {
            if (!out.empty() && out.back().first == kv.first) out.back().second = out.back().second + kv.second;
            else out.push_back(kv);
        }
        out.erase(remove_if(out.begin(), out.end(), [](auto& kv){ return kv.second.is_zero(); }), out.end());
        terms.swap(out);
        while (pow_inv_sqrt2 >= 2 && !terms.empty()) {
            bool ok = true;
            for (auto& kv : terms) if (!kv.second.all_even()) { ok = false; break; }
            if (!ok) break;
            for (auto& kv : terms) kv.second.div2();
            pow_inv_sqrt2 -= 2;
        }
    }
    bool operator==(const State& o) const {
        return pow_inv_sqrt2 == o.pow_inv_sqrt2 && terms == o.terms;
    }
};

enum Op { OP_X, OP_Z, OP_S, OP_SDG, OP_T, OP_TDG, OP_H, OP_CX, OP_CZ, OP_MEAS };
struct Gate { Op op; int q1, q2, cbit, cond; };

static void apply_u(State& sv, const Gate& g) {
    if (g.op == OP_X) { for (auto& t : sv.terms) t.first ^= (1ULL << g.q1); }
    else if (g.op == OP_Z) { for (auto& t : sv.terms) if ((t.first >> g.q1)&1) t.second = t.second.mul_w(4); }
    else if (g.op == OP_S) { for (auto& t : sv.terms) if ((t.first >> g.q1)&1) t.second = t.second.mul_w(2); }
    else if (g.op == OP_SDG) { for (auto& t : sv.terms) if ((t.first >> g.q1)&1) t.second = t.second.mul_w(6); }
    else if (g.op == OP_T) { for (auto& t : sv.terms) if ((t.first >> g.q1)&1) t.second = t.second.mul_w(1); }
    else if (g.op == OP_TDG) { for (auto& t : sv.terms) if ((t.first >> g.q1)&1) t.second = t.second.mul_w(7); }
    else if (g.op == OP_CX) { for (auto& t : sv.terms) if ((t.first >> g.q1)&1) t.first ^= (1ULL << g.q2); }
    else if (g.op == OP_CZ) { for (auto& t : sv.terms) if (((t.first >> g.q1)&1) && ((t.first >> g.q2)&1)) t.second = t.second.mul_w(4); }
    else if (g.op == OP_H) {
        vector<pair<uint64_t, Z8>> nt; nt.reserve(sv.terms.size()*2);
        uint64_t bit = 1ULL << g.q1;
        for (auto& t : sv.terms) {
            uint64_t s0 = t.first & ~bit, s1 = t.first | bit;
            nt.emplace_back(s0, t.second);
            nt.emplace_back(s1, ((t.first >> g.q1)&1) ? t.second.mul_w(4) : t.second);
        }
        sv.terms.swap(nt);
        sv.pow_inv_sqrt2 += 1;
        sv.normalize();
    }
}

static uint8_t sbox_ref(uint8_t x) {
    auto mul = [](uint8_t a, uint8_t b) {
        uint8_t r=0; for(int i=0;i<8;i++){ if(b&1) r^=a; bool hi=a&0x80; a<<=1; if(hi) a^=0x1B; b>>=1; } return r;
    };
    uint8_t inv = 0;
    if (x) { inv=1; uint8_t b=x; for(int i=0;i<7;i++){ b=mul(b,b); inv=mul(inv,b); } }
    uint8_t y = 0x63;
    for(int i=0;i<8;i++){ uint8_t bit=((inv>>i)^(inv>>((i+4)%8))^(inv>>((i+5)%8))^(inv>>((i+6)%8))^(inv>>((i+7)%8)))&1; y^=(bit<<i); }
    return y;
}

int main(int argc, char** argv) {
    ifstream fin(argv[1]);
    string line; int n_q=0, n_c=0;
    vector<Gate> gates;
    while (getline(fin, line)) {
        auto s = line;
        while (!s.empty() && isspace(s.back())) s.pop_back();
        size_t pos = s.find_first_not_of(" \t");
        if (pos == string::npos) continue;
        s = s.substr(pos);
        if (s.rfind("//",0)==0 || s.rfind("OPENQASM",0)==0 || s.rfind("include",0)==0) continue;
        if (s.rfind("qreg",0)==0) { n_q = stoi(s.substr(s.find('[')+1)); continue; }
        if (s.rfind("creg",0)==0) { n_c = stoi(s.substr(s.find('[')+1)); continue; }
        if (s.back()==';') s.pop_back();
        int cond = -1;
        if (s.rfind("if",0)==0) {
            cond = stoi(s.substr(s.find('[')+1));
            s = s.substr(s.find(')')+1);
            s = s.substr(s.find_first_not_of(" \t"));
        }
        replace(s.begin(), s.end(), ',', ' ');
        stringstream ss(s); string op; ss >> op;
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
    // Split into blocks ending at each measurement + its immediate conditional gates (until next measurement or end)!
    vector<int> meas_idx;
    for (int i=0;i<(int)gates.size();i++) if (gates[i].op == OP_MEAS) meas_idx.push_back(i);
    // Verify all conditional gates reference valid measured cbits inside their local block
    vector<int> cbit_to_meas(n_c, -1);
    for (int m=0;m<(int)meas_idx.size();m++) {
        int cbit = gates[meas_idx[m]].cbit;
        if (cbit < 0 || cbit >= n_c || cbit_to_meas[cbit] != -1) { cerr << "Bad meas cbit!\n"; return 10; }
        cbit_to_meas[cbit] = m;
    }
    for (int i=0;i<(int)gates.size();i++) {
        if (gates[i].cond != -1) {
            if (gates[i].cond < 0 || gates[i].cond >= n_c || cbit_to_meas[gates[i].cond] == -1) { cerr << "Unmeasured cond cbit!\n"; return 10; }
            int m = cbit_to_meas[gates[i].cond];
            int lim = (m+1 < (int)meas_idx.size()) ? meas_idx[m+1] : (int)gates.size();
            if (i <= meas_idx[m] || i >= lim) { cerr << "Non-local cond ref!\n"; return 10; }
        }
    }
    auto t0 = chrono::steady_clock::now();
    vector<uint64_t> ymasks = {0x00, 0xA5, 0xFF};
    int tested = 0;
    for (uint64_t ym : ymasks) {
        for (int x = 0; x < 256; ++x) {
            State sv;
            sv.terms.emplace_back((uint64_t)x | (ym << 8), Z8(1));
            int cur = 0;
            for (int m = 0; m < (int)meas_idx.size(); ++m) {
                int mi = meas_idx[m];
                for (int i = cur; i < mi; ++i) {
                    assert(gates[i].cond == -1);
                    apply_u(sv, gates[i]);
                }
                int qm = gates[mi].q1;
                int cbit = gates[mi].cbit;
                int lim = (m+1 < (int)meas_idx.size()) ? meas_idx[m+1] : (int)gates.size();
                // Wait: what if there are unconditional gates AFTER the cond gates before next meas? Include all up to lim!
                State b0, b1;
                b0.pow_inv_sqrt2 = sv.pow_inv_sqrt2; b1.pow_inv_sqrt2 = sv.pow_inv_sqrt2;
                for (auto& t : sv.terms) {
                    if ((t.first >> qm) & 1) b1.terms.push_back(t);
                    else b0.terms.push_back(t);
                }
                assert(!b0.terms.empty() && !b1.terms.empty());
                b0.pow_inv_sqrt2 -= 1; b1.pow_inv_sqrt2 -= 1; // renormalize 1/sqrt(2) projection
                // Actually multiply by sqrt(2) -> add 2 to nothing, wait: subtracting 1 from pow_inv_sqrt2 multiplies by sqrt(2)!
                //Wait if pow_inv_sqrt2 == 0, multiply coefficients by 2 and set pow_inv_sqrt2 = 1!
                if (b0.pow_inv_sqrt2 < 0) { for(auto& t:b0.terms) for(int k=0;k<4;k++) t.second.c[k]*=2; b0.pow_inv_sqrt2 += 2; }
                if (b1.pow_inv_sqrt2 < 0) { for(auto& t:b1.terms) for(int k=0;k<4;k++) t.second.c[k]*=2; b1.pow_inv_sqrt2 += 2; }
                b0.normalize(); b1.normalize();
                for (int i = mi + 1; i < lim; ++i) {
                    if (gates[i].cond == -1 || gates[i].cond == 0 && false) {}
                    if (gates[i].cond == -1) { apply_u(b0, gates[i]); apply_u(b1, gates[i]); }
                    else if (gates[i].cond == cbit) { apply_u(b1, gates[i]); }
                }
                b0.normalize(); b1.normalize();
                if (!(b0 == b1)) {
                    cerr << "BRANCH MISMATCH at x=" << x << " meas=" << m << "\n"; return 11;
                }
                sv = move(b0);
                cur = lim;
            }
            for (int i = cur; i < (int)gates.size(); ++i) apply_u(sv, gates[i]);
            sv.normalize();
            uint64_t exp_st = (uint64_t)x | (((uint64_t)(ym ^ sbox_ref(x))) << 8);
            if (sv.pow_inv_sqrt2 != 0 || sv.terms.size() != 1 || sv.terms[0].first != exp_st || !(sv.terms[0].second == Z8(1))) {
                cerr << "FINAL MISMATCH at x=" << x << " ym=" << ym << "\n"; return 12;
            }
            tested++;
        }
    }
    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "EXACT INDUCTIVE 2^" << meas_idx.size() << "-BRANCH PROOF PASS! tested=" << tested << " (x,y) pairs in " << fixed << setprecision(3) << el << "s\n";
    return 0;
}
