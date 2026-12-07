#include <bits/stdc++.h>
using namespace std;

struct Vec {
    uint64_t w[6] = {0, 0, 0, 0, 0, 0};
    inline void set(int i) { w[i >> 6] |= (1ULL << (i & 63)); }
    inline void flip(int i) { w[i >> 6] ^= (1ULL << (i & 63)); }
    inline bool get(int i) const { return (w[i >> 6] >> (i & 63)) & 1ULL; }
    inline void ixor(const Vec& o) {
        w[0] ^= o.w[0]; w[1] ^= o.w[1]; w[2] ^= o.w[2]; w[3] ^= o.w[3]; w[4] ^= o.w[4];
    }
    inline bool zero() const { return (w[0] | w[1] | w[2] | w[3] | w[4]) == 0; }
};

void gf2_rref(const vector<Vec>& mat, int n, vector<Vec>& rref, vector<int>& pivs) {
    vector<Vec> M = mat; int m = M.size(), r = 0; pivs.clear();
    for (int c = 0; c < n && r < m; c++) {
        int piv = -1;
        for (int i = r; i < m; i++) if (M[i].get(c)) { piv = i; break; }
        if (piv == -1) continue;
        swap(M[r], M[piv]);
        for (int i = 0; i < m; i++) if (i != r && M[i].get(c)) M[i].ixor(M[r]);
        pivs.push_back(c); r++;
    }
    rref.assign(M.begin(), M.begin() + r);
}

inline bool in_rowspace(Vec v, const vector<Vec>& rref, const vector<int>& pivs) {
    for (size_t i = 0; i < pivs.size(); i++) if (v.get(pivs[i])) v.ixor(rref[i]);
    return v.zero();
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int n, m_chk, m_stb, max_w, stop_rem, num_orbs;
    if (!(cin >> n >> m_chk >> m_stb >> max_w >> stop_rem >> num_orbs)) return 1;
    vector<Vec> H_chk(m_chk), H_stab(m_stb);
    for (int i = 0; i < m_chk; i++) {
        int w, c; cin >> w;
        for (int j = 0; j < w; j++) { cin >> c; H_chk[i].set(c); }
    }
    for (int i = 0; i < m_stb; i++) {
        int w, c; cin >> w;
        for (int j = 0; j < w; j++) { cin >> c; H_stab[i].set(c); }
    }
    vector<vector<int>> orbits(num_orbs);
    for (int o = 0; o < num_orbs; o++) {
        int sz; cin >> sz;
        orbits[o].resize(sz);
        for (int j = 0; j < sz; j++) cin >> orbits[o][j];
    }

    vector<Vec> rref_s; vector<int> piv_s;
    gf2_rref(H_stab, n, rref_s, piv_s);
    vector<vector<int>> chk_vars(m_chk), var_chks(n);
    for (int c = 0; c < m_chk; c++)
        for (int v = 0; v < n; v++)
            if (H_chk[c].get(v)) { chk_vars[c].push_back(v); var_chks[v].push_back(c); }
    for (int v = 0; v < n; v++) {
        if ((int)var_chks[v].size() > 3) {
            cerr << "col_wt > 3 not supported\n";
            return 2;
        }
    }

    vector<int> parity(m_chk, 0), unsat_list, unsat_pos(m_chk, -1), forbid(n, 0), avail(m_chk), var_mark(n, 0), A_vars;
    Vec A_vec;
    for (int c = 0; c < m_chk; c++) avail[c] = chk_vars[c].size();
    int epoch = 0;

    auto toggle = [&](int v) {
        A_vec.flip(v);
        for (int c : var_chks[v]) {
            parity[c] ^= 1;
            if (parity[c]) { unsat_pos[c] = unsat_list.size(); unsat_list.push_back(c); }
            else {
                int pos = unsat_pos[c], last = unsat_list.back();
                unsat_list[pos] = last; unsat_pos[last] = pos;
                unsat_list.pop_back(); unsat_pos[c] = -1;
            }
        }
    };
    auto set_forbid = [&](int v, int d) {
        bool was = forbid[v] > 0; forbid[v] += d; bool now = forbid[v] > 0;
        if (was != now) { int dc = now ? -1 : 1; for (int c : var_chks[v]) avail[c] += dc; }
    };

    function<void(int)> dfs = [&](int rem) {
        int nu = unsat_list.size();
        if (nu == 0) {
            if (!in_rowspace(A_vec, rref_s, piv_s)) {
                cout << "A " << A_vars.size();
                for (int a : A_vars) cout << " " << a;
                cout << " F 0\n";
            }
            return;
        }
        if (rem == 0 || nu > 3 * rem) return;
        int best_c = -1, min_av = 1e9;
        for (int c : unsat_list) {
            int av = avail[c]; if (av == 0) return;
            if (av < min_av) { min_av = av; best_c = c; }
        }
        if (nu > rem) {
            epoch++; int indep = 0;
            for (int pass = 0; pass < 2; pass++) {
                for (int c : unsat_list) {
                    if ((pass == 0 && avail[c] > 3) || (pass == 1 && avail[c] <= 3)) continue;
                    bool clash = false;
                    for (int v : chk_vars[c]) if (forbid[v] == 0 && var_mark[v] == epoch) { clash = true; break; }
                    if (!clash) {
                        indep++;
                        if (indep > rem) return;
                        for (int v : chk_vars[c]) if (forbid[v] == 0) var_mark[v] = epoch;
                    }
                }
            }
        }
        if (rem <= stop_rem && min_av > 1) {
            vector<char> inA(n, 0);
            for (int a : A_vars) inA[a] = 1;
            vector<int> flist;
            for (int v = 0; v < n; v++) if (forbid[v] > 0 && !inA[v]) flist.push_back(v);
            cout << "A " << A_vars.size();
            for (int a : A_vars) cout << " " << a;
            cout << " F " << flist.size();
            for (int f : flist) cout << " " << f;
            cout << "\n";
            return;
        }
        vector<int> cands;
        for (int v : chk_vars[best_c]) if (forbid[v] == 0) cands.push_back(v);
        for (int v : cands) { set_forbid(v, 1); toggle(v); A_vars.push_back(v); dfs(rem - 1); A_vars.pop_back(); toggle(v); }
        for (int v : cands) set_forbid(v, -1);
    };

    for (size_t oi = 0; oi < orbits.size(); oi++) {
        for (size_t oj = 0; oj < oi; oj++) for (int v : orbits[oj]) set_forbid(v, 1);
        int root = orbits[oi][0];
        set_forbid(root, 1); toggle(root); A_vars.push_back(root);
        dfs(max_w - 1);
        A_vars.pop_back(); toggle(root); set_forbid(root, -1);
        for (size_t oj = 0; oj < oi; oj++) for (int v : orbits[oj]) set_forbid(v, -1);
    }
    return 0;
}
