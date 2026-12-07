// Independent exhaustive check (from scratch) of a GF(2^10) multiplier phase-polynomial certificate on ALL 2^30 states.
// phase(v) = #rows r with <r,v> odd (mod 8); require phase(v) - 4*[z.(x*y mod P)] == sum_a N_a v_a - 2 sum_{a<b} N_ab v_a v_b (mod 8), N_* = row counts.
// usage: exh10 cert.txt P
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64;
int main(int argc,char**argv){
  ifstream in(argv[1]); int R,n; in>>R>>n; int P=strtol(argv[2],0,0); const int m=10; if(n!=30){puts("bad width");return 1;}
  vector<string> rows(R); for(auto&s:rows) in>>s; int W=(R+63)/64; if(W>4){puts("too many rows");return 1;}
  // per block tables of parity bitsets
  vector<array<u64,4>> T[3]; for(int b=0;b<3;b++){ T[b].assign(1<<m,{0,0,0,0});
    for(int v=0;v<(1<<m);v++) for(int r=0;r<R;r++){ int p=0; for(int i=0;i<m;i++) if(v>>i&1 && rows[r][b*m+i]=='1') p^=1; if(p) T[b][v][r>>6]|=1ULL<<(r&63);} }
  vector<long> Na(30,0); vector<vector<long>> Nab(30,vector<long>(30,0));
  for(int r=0;r<R;r++) for(int a=0;a<30;a++) if(rows[r][a]=='1'){ Na[a]++; for(int b=a+1;b<30;b++) if(rows[r][b]=='1') Nab[a][b]++; }
  auto quad=[&](int ba,int va,int bb,int vb){ long s=0; // cross or within-block quadratic part
    if(ba==bb){ for(int i=0;i<m;i++) if(va>>i&1){ s+=Na[ba*m+i]; for(int j=i+1;j<m;j++) if(va>>j&1) s-=2*Nab[ba*m+i][ba*m+j]; } }
    else { for(int i=0;i<m;i++) if(va>>i&1) for(int j=0;j<m;j++) if(vb>>j&1) s-=2*Nab[ba*m+i][bb*m+j]; }
    return (int)(((s%8)+8)%8); };
  vector<uint8_t> L[3]; for(int b=0;b<3;b++){ L[b].resize(1<<m); for(int v=0;v<(1<<m);v++) L[b][v]=quad(b,v,b,v);} 
  vector<uint8_t> C01(1<<20),C02(1<<20),C12(1<<20);
  for(int u=0;u<(1<<m);u++) for(int v=0;v<(1<<m);v++){ C01[u<<m|v]=quad(0,u,1,v); C02[u<<m|v]=quad(0,u,2,v); C12[u<<m|v]=quad(1,u,2,v);} 
  auto gmul=[&](int a,int b){int r=0; for(int i=0;i<m;i++) if(b>>i&1) r^=a<<i; for(int s=2*m-2;s>=m;s--) if(r>>s&1) r^=P<<(s-m); return r;};
  // P irreducible check: no nonzero divisors
  for(int a=1;a<(1<<m);a++) for(int b=1;b<(1<<m);b+=97) if(gmul(a,b)==0){puts("P reducible");return 2;}
  long bad=0;
  #pragma omp parallel for num_threads(3) reduction(+:bad) schedule(dynamic,16)
  for(int x=0;x<(1<<m);x++) for(int y=0;y<(1<<m);y++){ int pr=gmul(x,y); auto&A=T[0][x]; auto&B=T[1][y]; uint8_t base=(L[0][x]+L[1][y]+C01[x<<m|y])&7;
    for(int z=0;z<(1<<m);z++){ auto&Cz=T[2][z]; int cnt=0; for(int w=0;w<W;w++) cnt+=__builtin_popcountll(A[w]^B[w]^Cz[w]);
      int f=__builtin_parity(pr&z); int lhs=(cnt-4*f)&7; int rhs=(base+L[2][z]+C02[x<<m|z]+C12[y<<m|z])&7; if(lhs!=rhs) bad++; } }
  printf("rows %d states %lld mismatches %ld -> %s\n",R,1LL<<30,bad,bad?"FAIL":"EXACT_ALL_2^30_OK"); return bad?3:0;
}
