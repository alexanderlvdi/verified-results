// search_f.cpp -- seed search_cube.cpp (exact DFS, branching on the unhit tau with fewest hitters, cap + per-row bound)
// re-implemented with fixed-size 64-bit masks (no heap allocation in the DFS) and, with FILTER=1, SLACK FILTERING:
//   global: cap = sum_i best_i >= rem is necessary; a value (i,a) with best_i - gain(i,a) > cap - rem cannot occur in any
//           survivor below this node  -> excluded for the subtree;
//   per row r: same with the row-restricted gains  (capr - need_r).
// (Soundness: if w_i = a, the unassigned coordinates can hit at most cap - (best_i - gain(i,a)) < rem of the unhit taus.)
// With FILTER=0 the search tree is IDENTICAL to seed search_cube.cpp (same node counts) -- used as regression check.
// Extra env:  ZMAX=z : prune when more than z coordinates are assigned to 0 mod L (only with ZCOUNT lemma, see VERDICT)
//             SYMJ=1 : (with CUBEJ=j, K=18,P=37) enforce the cubeS_j lex-max clauses: for no v are |v|,|2v|,..,|jv| all zero mod L
// Usage identical to search_cube: search_f K p l u_1..u_K   with env CUBEJ, SUBA (comma list of lifts for next indices).
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64;
#define MW 8
#define MK 20
#define ML 20
static int K, P, L, M, NT, W, NR;
struct Mask { u64 w[MW]; };
static Mask H[MK][ML], ROW[64]; static int val[MK][ML]; static int asg[MK]; static char forb[MK][ML];
static int POS[MW*64+2], TAUORD[MW*64], ROWW[64]; static u64 ROWM[64];
static unsigned long long nodes=0, survivors=0, filtered=0, pruned2=0; static double PW[400]; static double HB=1.2; static int SPLITD=-1, SPLITN=1, SPLITK=0, nas0=0; static unsigned long long splitCtr=0, shallow=0; static int DV=0; static int PROBE=0, HEUR=0, WB=0, VB=0, OORD=0, PC=0, AUTO=0, autoPrinted=0; static double estd[MK+1], remd[MK+1], exw[8], itw=0; static double LPEXS[512][MK+2]; static int LPB=0, LPR=0, LPI=1, LPW=0, LPF=1, TLN=0, LPFLT=1, LPSTALL=1000; static unsigned long long lpfiltered=0; static short TL[MK][ML][64]; static double ysave[MK+1][MW*64]; static int ysv[MK+1]; static double LPEX[MK+2]; static unsigned long long lpcalls=0, lpiters=0; static double wgt=1, est=0; static unsigned long long rng=88172645463325252ULL; static inline unsigned long long rnd(){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng; } static int FILTER=0, ZMAX=99, SYMJ=0; static int a0v[MK]; static int nzero=0;
static vector<vector<int>> symsets;   // each: list of indices (0-based) that must not ALL be zero
static inline int popc(const Mask& x){ int c=0; for(int q=0;q<W;q++) c+=__builtin_popcountll(x.w[q]); return c; }
static bool symViolated(){ for(auto& s: symsets){ bool all=true; for(int i: s) if(asg[i]<0 || asg[i]!=a0v[i]){ all=false; break; } if(all) return true; } return false; }

static void dfs(const Mask& unhit, int nassigned){
    if(SPLITD>=0){ int d=nassigned-nas0; if(d==SPLITD){ unsigned long long idx=splitCtr++; if((int)(idx%SPLITN)!=SPLITK) return; } else if(d<SPLITD) shallow++; }
    nodes++; est+=wgt; estd[nassigned]+=wgt; remd[nassigned]+=wgt*popc(unhit);
    int rem = popc(unhit);
    if(rem == 0){
        vector<int> idx; for(int i=0;i<K;i++) if(asg[i]<0) idx.push_back(i);
        vector<int> cur(idx.size(),0);
        function<void(size_t)> rec = [&](size_t d){
            if(d==idx.size()){
                // completions must also respect ZMAX / SYM restrictions
                int nz=0; for(int i=0;i<K;i++){ int a=asg[i]; if(a<0){ for(size_t q=0;q<idx.size();q++) if(idx[q]==i) a=cur[q]; } if(a==a0v[i]) nz++; }
                if(nz>ZMAX) return;
                if(SYMJ){ for(size_t q=0;q<idx.size();q++) asg[idx[q]]=cur[q]; bool v=symViolated(); for(size_t q=0;q<idx.size();q++) asg[idx[q]]=-1; if(v) return; }
                survivors++; printf("SURVIVOR");
                for(int i=0;i<K;i++){ int a = asg[i]; if(a<0){ for(size_t q=0;q<idx.size();q++) if(idx[q]==i) a=cur[q]; } printf(" %d", val[i][a]); }
                printf("\n"); return;
            }
            int i = idx[d];
            for(int a=0;a<L;a++){ if(forb[i][a]) continue; cur[d]=a; rec(d+1); }
        };
        rec(0); return;
    }
    if(nassigned == K) return;
    pair<signed char,signed char> flt[MK*ML]; int nflt=0;
    #define RET { for(int q=0;q<nflt;q++) forb[(int)flt[q].first][(int)flt[q].second]=0; return; }
    bool again=true; bool iter0=true; bool lpdone=false; ysv[nassigned]=0;
    while(again){
        again=false; int rsl[64], rid[64], nrs=0;
        long long cap=0; int g[MK][ML]; int best[MK];
        for(int i=0;i<K;i++) if(asg[i]<0){
            int b=0;
            for(int a=0;a<L;a++){ if(forb[i][a]) continue; int gg=0; for(int q=0;q<W;q++) gg+=__builtin_popcountll(H[i][a].w[q]&unhit.w[q]); g[i][a]=gg; if(gg>b) b=gg; }
            best[i]=b; cap+=b;
        }
        itw+=wgt; if(cap<rem){ exw[iter0?0:1]+=wgt; RET } iter0=false;
        if(FILTER){ int sl=cap-rem;
            for(int i=0;i<K;i++) if(asg[i]<0 && best[i]>sl) for(int a=0;a<L;a++) if(!forb[i][a] && best[i]-g[i][a]>sl){ forb[i][a]=1; flt[nflt++]={(signed char)i,(signed char)a}; again=true; filtered++; }
            if(again) continue;
        }
        for(int r=0;r<NR;r++){
            const int rw=ROWW[r]; const u64 urw=unhit.w[rw]&ROWM[r]; int need=__builtin_popcountll(urw);
            if(!need) continue;
            int capr=0;
            if(!FILTER){
                for(int i=0;i<K && capr<need;i++) if(asg[i]<0){
                    int b=0; for(int a=0;a<L;a++){ if(forb[i][a]) continue; int gg=__builtin_popcountll(H[i][a].w[rw]&urw); if(gg>b) b=gg; }
                    capr+=b; }
                if(capr<need) RET
            } else {
                for(int i=0;i<K;i++) if(asg[i]<0){
                    int b=0; for(int a=0;a<L;a++){ if(forb[i][a]) continue; int gg=__builtin_popcountll(H[i][a].w[rw]&urw); g[i][a]=gg; if(gg>b) b=gg; }
                    best[i]=b; capr+=b; }
                if(capr<need){ exw[2]+=wgt; RET }
                int sl=capr-need; bool f=false;
                for(int i=0;i<K;i++) if(asg[i]<0 && best[i]>sl) for(int a=0;a<L;a++) if(!forb[i][a] && best[i]-g[i][a]>sl){ forb[i][a]=1; flt[nflt++]={(signed char)i,(signed char)a}; f=true; filtered++; }
                if(f){ again=true; break; }
                rsl[nrs]=sl; rid[nrs++]=r;
            }
        }
        if(LPB && !again && !lpdone && K-nassigned<=LPR){ lpdone=true; lpcalls++;
            // dual ascent with exact integer weights yU on the unhit taus (any nonnegative weights are valid):
            //   capw = sum_i max_a yU(H[i][a]) < tot            => no survivor below (prune)
            //   best_i - yU(H[i][a]) > capw - tot                => lift a of runner i cannot occur in a survivor below (filter)
            static double y[MW*64]; static int yU[MW*64+1], kcU[MW*64+1]; int ul[MW*64], nu=0; memset(yU,0,sizeof(yU));
            for(int q=0;q<W;q++){ u64 x=unhit.w[q]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int t=q*64+b; ul[nu++]=t; y[t]= (LPW && nassigned>0 && ysv[nassigned-1]==nassigned-1+1) ? ysave[nassigned-1][t] : 1.0; } }
            ysv[nassigned]=0;
            int gw[MK][ML], bw[MK], bwa[MK]; long long bestgap=LLONG_MAX; int stall=0;
            for(int it=0; it<LPB; it++){
                double mx=0; for(int u=0;u<nu;u++) if(y[ul[u]]>mx) mx=y[ul[u]];
                long long tot=0; const double sc=65536.0/mx; for(int u=0;u<nu;u++){ int t=ul[u]; int v=(int)(y[t]*sc)+1; yU[t]=v; tot+=v; }
                memset(kcU,0,sizeof(kcU)); long long capw=0;
                for(int i=0;i<K;i++) if(asg[i]<0){ int b=-1, ba=-1;
                    for(int a=0;a<L;a++){ if(forb[i][a]) continue; int gg=0;
                        if(a==a0v[i]){ for(int q=0;q<W;q++){ u64 x=H[i][a].w[q]&unhit.w[q]; while(x){ int bb=__builtin_ctzll(x); x&=x-1; gg+=yU[q*64+bb]; } } }
                        else { const short* tl=TL[i][a]; for(int k=0;k<TLN;k++) gg+=yU[tl[k]]; }
                        gw[i][a]=gg; if(gg>b){ b=gg; ba=a; } }
                    bw[i]=b; bwa[i]=ba; if(ba<0){ capw=-1; break; } capw+=b; for(int q=0;q<W;q++){ u64 x=H[i][ba].w[q]&unhit.w[q]; while(x){ int bb=__builtin_ctzll(x); x&=x-1; kcU[q*64+bb]++; } } }
                lpiters++; exw[6]+=wgt;
                if(capw<tot){ pruned2++; exw[5]+=wgt; RET }
                long long sl=capw-tot;
                if(LPFLT){ for(int i=0;i<K;i++) if(asg[i]<0 && bw[i]>sl) for(int a=0;a<L;a++) if(!forb[i][a] && bw[i]-gw[i][a]>sl){ forb[i][a]=1; flt[nflt++]={(signed char)i,(signed char)a}; again=true; filtered++; lpfiltered++; } }
                if(sl*1000<bestgap*999){ bestgap=sl; stall=0; } else if(++stall>=LPSTALL) break;
                for(int u=0;u<nu;u++){ int t=ul[u]; y[t]*=LPEXS[it][kcU[t]]; }
            }
            if(LPW){ for(int u=0;u<nu;u++) ysave[nassigned][ul[u]]=y[ul[u]]; ysv[nassigned]=nassigned+1; }
            if(again) continue;
        }
        if(FILTER>=2 && !again && nrs>=2){
            // union-of-tightest-rows bounds: S_k = union of the k rows with the smallest slack (any subset of taus gives a valid bound)
            int ordr[64]; for(int q=0;q<nrs;q++) ordr[q]=q; sort(ordr,ordr+nrs,[&](int x,int y){ return rsl[x]<rsl[y] || (rsl[x]==rsl[y] && rid[x]<rid[y]); });
            Mask S; memset(&S,0,sizeof(S)); int kmax=min(nrs,FILTER>=3?nrs:6);
            for(int k=0;k<kmax && !again;k++){ int r=rid[ordr[k]]; for(int q=0;q<W;q++) S.w[q]|=ROW[r].w[q]&unhit.w[q]; if(k==0) continue;
                int need=popc(S), capk=0;
                for(int i=0;i<K;i++) if(asg[i]<0){ int b=0; for(int a=0;a<L;a++){ if(forb[i][a]) continue; int gg=0; for(int q=0;q<W;q++) gg+=__builtin_popcountll(H[i][a].w[q]&S.w[q]); g[i][a]=gg; if(gg>b) b=gg; } best[i]=b; capk+=b; }
                if(capk<need){ pruned2++; RET }
                int sl=capk-need;
                for(int i=0;i<K;i++) if(asg[i]<0 && best[i]>sl) for(int a=0;a<L;a++) if(!forb[i][a] && best[i]-g[i][a]>sl){ forb[i][a]=1; flt[nflt++]={(signed char)i,(signed char)a}; again=true; filtered++; }
            }
        }
    }
    int bestTau=-1, bestCnt=INT_MAX; int cnt[MW*64]; memset(cnt,0,sizeof(int)*W*64);
    for(int i=0;i<K;i++) if(asg[i]<0) for(int a=0;a<L;a++) if(!forb[i][a]){
        for(int q=0;q<W;q++){ u64 x = H[i][a].w[q]&unhit.w[q]; while(x){ int b=__builtin_ctzll(x); x&=x-1; cnt[q*64+b]++; } }
    }
    if(HEUR==0){
        Mask V; memset(&V,0,sizeof(V));
        if(DV){ // dynamically vacuous taus: hit by some unassigned runner under ALL of its still-allowed lifts -> never branch on them unless nothing else is left
            for(int i=0;i<K;i++) if(asg[i]<0){ Mask A; bool any=false; for(int q=0;q<W;q++) A.w[q]=~0ULL; for(int a=0;a<L;a++) if(!forb[i][a]){ any=true; for(int q=0;q<W;q++) A.w[q]&=H[i][a].w[q]; } if(any) for(int q=0;q<W;q++) V.w[q]|=A.w[q]; } }
        for(int pass=0;pass<2 && bestTau<0;pass++)
        for(int t0=0;t0<NT;t0++){ int t=TAUORD[t0]; if((unhit.w[t>>6]>>(t&63))&1){ if(cnt[t]==0){ bestCnt=0; bestTau=t; break; } if(pass==0 && ((V.w[t>>6]>>(t&63))&1)) continue; if(cnt[t]<bestCnt){bestCnt=cnt[t];bestTau=t;} } } }
    else if(HEUR>=6 && HEUR<=12){ // other tau-selection rules built from cnt (number of allowed hitters) and the hitters' gains
        static double sg[MW*64], mx[MW*64]; for(int t=0;t<W*64;t++){ sg[t]=0; mx[t]=0; }
        for(int i=0;i<K;i++) if(asg[i]<0) for(int a=0;a<L;a++) if(!forb[i][a]){ int gg=0; for(int q=0;q<W;q++) gg+=__builtin_popcountll(H[i][a].w[q]&unhit.w[q]);
            for(int q=0;q<W;q++){ u64 x = H[i][a].w[q]&unhit.w[q]; while(x){ int b=__builtin_ctzll(x); x&=x-1; sg[q*64+b]+=gg; if(gg>mx[q*64+b]) mx[q*64+b]=gg; } } }
        double bk=1e300; for(int t0=0;t0<NT;t0++){ int t=TAUORD[t0]; if((unhit.w[t>>6]>>(t&63))&1){ if(cnt[t]==0){ bestCnt=0; bestTau=t; break; }
            double c=cnt[t], av=sg[t]/c, key;
            switch(HEUR){ case 6: key=-c; break; case 7: key=-av; break; case 8: key=av; break; case 9: key=c-HB*av; break; case 10: key=c+HB*av; break; case 11: key=c*1000-mx[t]; break; default: key=c*1000+mx[t]; }
            if(key<bk){ bk=key; bestTau=t; bestCnt=cnt[t]; } } }
    }
    else if(HEUR==5){ // gain-weighted choice: key(tau) = sum over allowed hitters (i,a) of HB^gain(i,a); pick the smallest (weak hitters = cheap children)
        static double keyf[MW*64]; for(int t=0;t<W*64;t++) keyf[t]=0;
        for(int i=0;i<K;i++) if(asg[i]<0) for(int a=0;a<L;a++) if(!forb[i][a]){ int gg=0; for(int q=0;q<W;q++) gg+=__builtin_popcountll(H[i][a].w[q]&unhit.w[q]); double pwv=PW[gg];
            for(int q=0;q<W;q++){ u64 x = H[i][a].w[q]&unhit.w[q]; while(x){ int b=__builtin_ctzll(x); x&=x-1; keyf[q*64+b]+=pwv; } } }
        double bk=1e300; for(int t0=0;t0<NT;t0++){ int t=TAUORD[t0]; if((unhit.w[t>>6]>>(t&63))&1){ if(cnt[t]==0){ bestCnt=0; bestTau=t; break; } if(keyf[t]<bk){ bk=keyf[t]; bestTau=t; bestCnt=cnt[t]; } } }
    }
    else { // HEUR: score rows by need (unhit count); among min-cnt points prefer row with largest need (1) / smallest need (2); HEUR=3: point in row with max need, min cnt inside it
        int rneed[64]; for(int r=0;r<NR;r++) rneed[r]=__builtin_popcountll(unhit.w[ROWW[r]]&ROWM[r]);
        long long bestKey=LLONG_MAX; 
        for(int r=0;r<NR;r++){ u64 x=unhit.w[ROWW[r]]&ROWM[r]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int t=ROWW[r]*64+b; if(cnt[t]==0){ bestCnt=0; bestTau=t; bestKey=LLONG_MIN; break; }
            long long key = HEUR==1 ? (long long)cnt[t]*1000 - rneed[r] : HEUR==2 ? (long long)cnt[t]*1000 + rneed[r] : HEUR==3 ? -(long long)rneed[r]*1000 + cnt[t] : (long long)rneed[r]*1000+cnt[t];
            if(key<bestKey){ bestKey=key; bestTau=t; bestCnt=cnt[t]; } } if(bestCnt==0) break; }
    }
    if(bestCnt==0){ exw[3]+=wgt; RET }
    exw[4]+=wgt;
    if(PC && K-nassigned<=PC && K-nassigned>=2){ // pair-cap bound: remaining runners paired; max union coverage per pair (overlap-aware), valid upper bound on coverable unhit taus
        int rr[MK], m=0; for(int i=0;i<K;i++) if(asg[i]<0) rr[m++]=i; int capp=0;
        for(int x=0;x+1<m && capp<rem;x+=2){ int i=rr[x], j=rr[x+1], b=0;
            for(int a=0;a<L;a++){ if(forb[i][a]) continue; Mask u1; int g1=0; for(int q=0;q<W;q++){ u1.w[q]=unhit.w[q]&~H[i][a].w[q]; } g1=rem-popc(u1);
                for(int c=0;c<L;c++){ if(forb[j][c]) continue; int g2=0; for(int q=0;q<W;q++) g2+=__builtin_popcountll(H[j][c].w[q]&u1.w[q]); if(g1+g2>b) b=g1+g2; } }
            capp+=b; }
        if(m&1){ int i=rr[m-1], b=0; for(int a=0;a<L;a++){ if(forb[i][a]) continue; int gg=0; for(int q=0;q<W;q++) gg+=__builtin_popcountll(H[i][a].w[q]&unhit.w[q]); if(gg>b) b=gg; } capp+=b; }
        if(capp<rem){ pruned2++; RET }
    }
    if(WB){ // weighted cap bound: any nonnegative integer weights y_t on the unhit taus give a necessary condition
        static long long y[MW*64]; long long tot=0;
        for(int q=0;q<W;q++){ u64 x=unhit.w[q]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int t=q*64+b; long long c=cnt[t]; long long v = WB==1 ? 360360/c : WB==2 ? 360360LL*4/(c*c) : 360360LL*8/(c*c*c); if(v<1) v=1; y[t]=v; tot+=v; } }
        long long capw=0;
        for(int i=0;i<K && capw<tot;i++) if(asg[i]<0){ long long b=0; for(int a=0;a<L;a++){ if(forb[i][a]) continue; long long gg=0; for(int q=0;q<W;q++){ u64 x=H[i][a].w[q]&unhit.w[q]; while(x){ int bb=__builtin_ctzll(x); x&=x-1; gg+=y[q*64+bb]; } } if(gg>b) b=gg; } capw+=b; }
        if(capw<tot){ pruned2++; RET }
    }
    pair<signed char,signed char> opts[MK*ML]; int nopt=0;
    for(int i=0;i<K;i++) if(asg[i]<0) for(int a=0;a<L;a++) if(!forb[i][a] && ((H[i][a].w[bestTau>>6]>>(bestTau&63))&1)) opts[nopt++]={(signed char)i,(signed char)a};
    if(VB){ // variable branching: runner with the fewest allowed lifts (VB=1 always, VB=2 only if fewer than the point's hitters)
        int bi=-1, bd=INT_MAX; for(int i=0;i<K;i++) if(asg[i]<0){ int d=0; for(int a=0;a<L;a++) if(!forb[i][a]) d++; if(d<bd){ bd=d; bi=i; } }
        if(bi>=0 && (VB==1 || bd<nopt)){ nopt=0; for(int a=0;a<L;a++) if(!forb[bi][a]) opts[nopt++]={(signed char)bi,(signed char)a}; if(nopt==0) RET }
    }
    if(OORD){ int og[MK*ML]; for(int o=0;o<nopt;o++){ int gg=0; for(int q=0;q<W;q++) gg+=__builtin_popcountll(H[(int)opts[o].first][(int)opts[o].second].w[q]&unhit.w[q]); og[o]=gg; }
        for(int x=1;x<nopt;x++){ auto ov=opts[x]; int gv=og[x]; int y=x-1; while(y>=0 && (OORD==1 ? og[y]<gv : og[y]>gv)){ opts[y+1]=opts[y]; og[y+1]=og[y]; y--; } opts[y+1]=ov; og[y+1]=gv; } }
    int pick=-1; double wsave=wgt; if(PROBE){ pick=rnd()%nopt; wgt*=nopt; }
    for(int o=0;o<nopt;o++){ int i=opts[o].first, a=opts[o].second;
        bool skip=false; if(PROBE && o!=pick) skip=true; if(PROBE && o>pick) break;
        if(a==a0v[i]){ if(nzero+1>ZMAX) skip=true; }
        if(!skip){
            asg[i]=a; if(a==a0v[i]) nzero++;
            if(!(SYMJ && a==a0v[i] && symViolated())){
                Mask nu; for(int q=0;q<W;q++) nu.w[q]=unhit.w[q]&~H[i][a].w[q];
                dfs(nu, nassigned+1);
            }
            if(a==a0v[i]) nzero--; asg[i]=-1;
        }
        forb[i][a]=1;
    }
    wgt=wsave;
    for(int o=0;o<nopt;o++) forb[(int)opts[o].first][(int)opts[o].second]=0;
    RET
}

int main(int argc, char** argv){
    if(argc < 4){ fprintf(stderr,"usage: search_f K p l u_1..u_K\n"); return 2; }
    K=atoi(argv[1]); P=atoi(argv[2]); L=atoi(argv[3]);
    if(argc < 4+K || K>MK || L>ML){ fprintf(stderr,"bad args\n"); return 2; }
    vector<int> u(K); for(int i=0;i<K;i++){ u[i]=atoi(argv[4+i]); if(u[i]%P==0){fprintf(stderr,"u_i divisible by p\n");return 2;} }
    M=L*P; NT=M/2;
    if(getenv("FILTER")) FILTER=atoi(getenv("FILTER")); if(getenv("PROBE")) PROBE=atoi(getenv("PROBE")); if(getenv("HEUR")) HEUR=atoi(getenv("HEUR")); if(getenv("WB")) WB=atoi(getenv("WB")); if(getenv("DV")) DV=atoi(getenv("DV")); if(getenv("SPLITD")){ SPLITD=atoi(getenv("SPLITD")); SPLITN=atoi(getenv("SPLITN")); SPLITK=atoi(getenv("SPLITK")); } if(getenv("HB")) HB=atof(getenv("HB")); for(int q=0;q<400;q++) PW[q]=pow(HB,q); if(getenv("AUTO")) AUTO=atoi(getenv("AUTO")); if(getenv("LPB")) LPB=atoi(getenv("LPB")); if(getenv("LPR")) LPR=atoi(getenv("LPR")); if(getenv("LPI")) LPI=atoi(getenv("LPI")); if(getenv("LPW")) LPW=atoi(getenv("LPW")); if(getenv("LPW")) LPW=atoi(getenv("LPW")); if(getenv("LPFLT")) LPFLT=atoi(getenv("LPFLT")); if(getenv("LPSTALL")) LPSTALL=atoi(getenv("LPSTALL")); { double eta=getenv("LPETA")?atof(getenv("LPETA")):0.3; for(int q=0;q<MK+2;q++) LPEX[q]=exp(-eta*q); } if(getenv("PC")) PC=atoi(getenv("PC")); if(getenv("VB")) VB=atoi(getenv("VB")); if(getenv("OORD")) OORD=atoi(getenv("OORD")); if(getenv("SEED")) rng^=strtoull(getenv("SEED"),0,10)*0x9E3779B97F4A7C15ULL; if(getenv("ZMAX")) ZMAX=atoi(getenv("ZMAX")); if(getenv("SYMJ")) SYMJ=atoi(getenv("SYMJ"));
    memset(H,0,sizeof(H)); memset(ROW,0,sizeof(ROW)); memset(forb,0,sizeof(forb));
    { // row-packed layout: all taus of a row sit in ONE word
      NR=P/2+1; vector<vector<int>> rt(NR); for(int tau=1;tau<=NT;tau++){ int c=tau%P; c=min(c,P-c); rt[c].push_back(tau); }
      int bit=0; for(int r=0;r<NR;r++){ int n=rt[r].size(); if(n>64){fprintf(stderr,"row too big\n");return 2;} if((bit&63)+n>64) bit=(bit+63)&~63; ROWW[r]=bit>>6; ROWM[r]=0;
          for(int t: rt[r]){ POS[t]=bit; ROWM[r]|=1ULL<<(bit&63); bit++; } }
      W=(bit+63)/64; if(W>MW){ fprintf(stderr,"too many words\n"); return 2; }
      for(int tau=1;tau<=NT;tau++) TAUORD[tau-1]=POS[tau]; }
    for(int i=0;i<K;i++){ a0v[i]=-1; for(int a=0;a<L;a++){
        int w = ((u[i]%P)+P)%P + a*P; val[i][a]=w; if(w%L==0) a0v[i]=a;
        for(int tau=1; tau<=NT; tau++){ long long y=(long long)tau*w % M; long long d=min(y,(long long)M-y);
            if((long long)(K+1)*d < M) H[i][a].w[POS[tau]>>6] |= 1ULL<<(POS[tau]&63); } } }
    for(int tau=1;tau<=NT;tau++){ int c=tau%P; c=min(c,P-c); ROW[c].w[POS[tau]>>6] |= 1ULL<<(POS[tau]&63); }
    { int mxn=0; for(int i=0;i<K;i++) for(int a=0;a<L;a++){ if(a==a0v[i]) continue; int n=0; for(int q=0;q<W;q++){ u64 x=H[i][a].w[q]; while(x){ int b=__builtin_ctzll(x); x&=x-1; if(n>=64){ fprintf(stderr,"TL overflow\n"); return 2; } TL[i][a][n++]=q*64+b; } } if(n>mxn) mxn=n; for(int k=n;k<64;k++) TL[i][a][k]=MW*64; }
      TLN=(mxn+7)&~7; if(TLN>64){ fprintf(stderr,"TL overflow\n"); return 2; } }
    { double e1=getenv("LPETA")?atof(getenv("LPETA")):0.3, e0=getenv("LPETA0")?atof(getenv("LPETA0")):e1, tau=getenv("LPTAU")?atof(getenv("LPTAU")):3; for(int it=0;it<512;it++){ double e=max(e1,e0/(1+it/tau)); for(int q=0;q<MK+2;q++) LPEXS[it][q]=exp(-e*q); } }
    if(!getenv("ZLIST")){ fprintf(stderr,"search_z needs ZLIST=file (one zero-set per line, 1-based indices separated by blanks)\n"); return 2; }
    // Z-EXACT slices: indices in Z get the lift = 0 mod L; the first index not in Z gets the lift = 1 mod L (scaling
    // normalisation by a unit = 1 mod P); every other index is FORBIDDEN to take its 0-mod-L lift.
    ifstream zf(getenv("ZLIST")); string line; unsigned long long totN=0, totS=0; int nz=0;
    while(getline(zf,line)){
        vector<int> Z; { stringstream ss(line); int x; while(ss>>x) Z.push_back(x); } if(Z.empty()) continue;
        memset(forb,0,sizeof(forb)); for(int i=0;i<K;i++) asg[i]=-1; nodes=survivors=filtered=0; lpcalls=lpiters=pruned2=lpfiltered=0; nzero=0;
        Mask unhit; memset(&unhit,0,sizeof(unhit)); for(int t=0;t<NT;t++) unhit.w[TAUORD[t]>>6]|=1ULL<<(TAUORD[t]&63);
        if(AUTO){ // taus hit by some runner under EVERY lift are covered in every complete tuple: vacuous constraints, drop them
            int na=0; for(int t=0;t<NT;t++){ int pos=TAUORD[t]; bool au=false; for(int i=0;i<K && !au;i++){ bool all=true; for(int a=0;a<L;a++) if(!((H[i][a].w[pos>>6]>>(pos&63))&1)){ all=false; break; } if(all) au=true; }
                if(au){ unhit.w[pos>>6]&=~(1ULL<<(pos&63)); na++; } }
            if(!autoPrinted){ printf("AUTO: dropped %d vacuous taus\n",na); autoPrinted=1; } }
        int nas=0; bool bad=false; vector<char> inZ(K,0);
        for(int z: Z){ if(z<1||z>K||inZ[z-1]||a0v[z-1]<0){ bad=true; break; } inZ[z-1]=1; }
        if(bad || (int)Z.size()>=K){ printf("ZBAD %s\n",line.c_str()); continue; }
        int j=-1; for(int i=0;i<K;i++) if(!inZ[i]){ j=i; break; }
        int a1=-1; for(int a=0;a<L;a++) if(val[j][a]%L==1%L) a1=a;
        for(int i=0;i<K;i++){
            if(inZ[i]){ asg[i]=a0v[i]; nzero++; nas++; for(int q=0;q<W;q++) unhit.w[q]&=~H[i][asg[i]].w[q]; }
            else if(i==j){ asg[i]=a1; nas++; for(int q=0;q<W;q++) unhit.w[q]&=~H[i][a1].w[q]; }
            else if(a0v[i]>=0) forb[i][a0v[i]]=1;
        }
        if(PROBE){ double sum=0,sum2=0; for(int q=0;q<PROBE;q++){ est=0; wgt=1; dfs(unhit,nas); sum+=est; sum2+=est*est; }
            double mean=sum/PROBE, sd=sqrt(max(0.0,sum2/PROBE-mean*mean)/PROBE); printf("EST heur=%d probes=%d mean_nodes=%.4g stderr=%.3g\n",HEUR,PROBE,mean,sd); if(getenv("PROFILE")){ printf("  exits (weighted, all probes): capFirst=%.3g capAfterFilter=%.3g rowcap=%.3g zeroCnt=%.3g branch=%.3g lpcert=%.3g w_lpiters=%.3g w_cert_at_iter0=%.3g lpcalls=%llu lpiters=%llu; cap-iterations/node=%.2f\n",exw[0]/PROBE,exw[1]/PROBE,exw[2]/PROBE,exw[3]/PROBE,exw[4]/PROBE,exw[5]/PROBE,exw[6]/PROBE,exw[7]/PROBE,lpcalls,lpiters,itw/(mean*PROBE)); for(int d=0;d<=K;d++) if(estd[d]>0) printf("  depth(assigned)=%d est_nodes=%.3g frac=%.4f mean_unhit=%.1f\n",d,estd[d]/PROBE,estd[d]/PROBE/mean,remd[d]/estd[d]); } for(int d=0;d<=K;d++) estd[d]=remd[d]=0; nodes=0; }
        else { nas0=nas; splitCtr=0; shallow=0; dfs(unhit,nas); }
        printf("%s K=%d p=%d l=%d filter=%d Z=",SPLITD>=0?"ZPART":"ZDONE",K,P,L,FILTER); for(size_t q=0;q<Z.size();q++) printf(q?",%d":"%d",Z[q]);
        if(SPLITD>=0) printf(" norm_index=%d splitd=%d part=%d/%d depthD_nodes_seen=%llu shallow_nodes=%llu nodes=%llu survivors=%llu\n",j+1,SPLITD,SPLITK,SPLITN,splitCtr,shallow,nodes,survivors); else
        printf(" norm_index=%d nodes=%llu survivors=%llu lpb=%d lpr=%d lpcalls=%llu lpiters=%llu lppruned=%llu lpfiltered=%llu\n",j+1,nodes,survivors,LPB,LPR,lpcalls,lpiters,pruned2,lpfiltered); fflush(stdout);
        totN+=nodes; totS+=survivors; nz++;
    }
    printf("DONE K=%d p=%d l=%d filter=%d zsets=%d nodes=%llu survivors=%llu\n",K,P,L,FILTER,nz,totN,totS);
    return 0;
}
