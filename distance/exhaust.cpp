// Dedicated BB360 exhaustive X-logical search, ISO C++17 + compiler bit intrinsics.
// Build: c++ -O3 -march=native -std=c++17 -pthread exhaust.cpp -o exhaust
// Usage: ./exhaust 22 3   or   ./exhaust 24 3 [orbit-file]   or   ./exhaust 26 3 [orbit-file]
// The 22 and 26 searches use a stabilizer tie-break. At 26, reverse all
// weight-preserving and weight-raising moves up to the cutoff to restore the shell.
// For the cluster search and disjoint check bound see arXiv:2611.21709, Sec. 3.
#include <algorithm>
#include <array>
#include <atomic>
#include <bitset>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <set>
#include <thread>
#include <vector>
using namespace std;
constexpr int N=180, Q=360;
using word=bitset<Q>;
using u64=unsigned long long;
using byte6=unsigned char;
struct Mask {
    u64 a[3]{};
    void set(int i){ a[i/64]|=1ULL<<(i%64); }
    int first() const {
        if(a[0]) return __builtin_ctzll(a[0]);
        if(a[1]) return 64+__builtin_ctzll(a[1]);
        if(a[2]) return 128+__builtin_ctzll(a[2]);
        return -1;
    }
    void remove(const Mask &b){for(int j=0;j<3;j++) a[j]&=~b.a[j];}
    Mask added(const Mask &b) const {
        return Mask{{a[0]^b.a[0],a[1]^b.a[1],a[2]^b.a[2]}};
    }
};
struct Col {
    int c[3],g[3],bit[3];
    Mask syndrome;
};
int add(int q,int x,int y){
    return (q/N)*N + ((q%N/6+x+30)%30)*6 + ((q%6+y+6)%6);
}
Col col[Q];
int nb[N][6];
Mask common[N][64];
word pivot[Q],gx[N];
bool independent(word v,bool insert=false){
    for(int q=0;q<Q;q++) if(v[q]){
        if(pivot[q].none()){
            if(insert) pivot[q]=v;
            return true;
        }
        v^=pivot[q];
    }
    return false;
}
// Each check row has six ordered qubits. Put cross-block edges first.
vector<pair<int,int>> types;
void init(){
    const int dx[6]={25,26,0,9,0,0}, dy[6]={0,0,3,0,1,2};
    for(int q=0;q<Q;q++) for(int k=0;k<3;k++){
        int i=k+3*(q/N), j=k+3*(1-q/N);
        int c=add(q%N,dx[i],dy[i]), g=add(q%N,-dx[j],-dy[j]);
        col[q].c[k]=c; col[q].g[k]=g; col[q].bit[k]=1<<i;
        nb[c][i]=q; col[q].syndrome.set(c); gx[g].set(q);
    }
    int rank=0;
    for(auto g:gx){
        Mask s;
        for(int q=0;q<Q;q++) if(g[q]) s=s.added(col[q].syndrome);
        if(g.count()!=6 || s.first()>=0) abort();
        rank+=independent(g,true);
    }
    if(rank!=174) abort();
    for(int c=0;c<N;c++) for(int m=0;m<64;m++){
        common[c][m].set(c);
        for(int i=0;i<6;i++) if(m>>i&1)
            for(int d:col[nb[c][i]].c) common[c][m].set(d);
    }
    for(int t=0;t<3;t++) for(int i=0;i<3;i++) types.emplace_back(i,3+(i+t)%3);
    for(int h:{0,3}) for(int i=h;i<h+3;i++) for(int j=i+1;j<h+3;j++) types.emplace_back(i,j);
}
using support=vector<int>;
support canonical(const support &s){
    support best;
    for(int t:s){
        support a;
        for(int q:s) a.push_back(add(q,-(t%N/6),-(t%6)));
        sort(a.begin(),a.end());
        if(best.empty() || a<best) best=a;
    }
    return best;
}
struct Counts {
    u64 visits=0,stabs=0,hits=0;
    set<support> reps;
    void merge(const Counts& r){
        visits+=r.visits; stabs+=r.stabs; hits+=r.hits;
        reps.insert(r.reps.begin(),r.reps.end());
    }
};
int cutoff;
struct Search {
    Counts out;
    int chosen[26]{}, load[N]{};
    byte6 avail[N], ban[Q]{};
    int degree[Q]{}, forbid[Q][15]{};
    void setup(int t){
        fill_n(avail,N,63);
        for(int i=0;i<t;i++) for(int c=0;c<N;c++){
            int a=nb[c][types[i].first], b=nb[c][types[i].second];
            forbid[a][degree[a]++]=b; forbid[b][degree[b]++]=a;
        }
    }
    void toggle(int q){
        const auto &v=col[q];
        for(int k=0;k<3;k++) avail[v.c[k]]^=v.bit[k];
    }
    void block(int q){ if(ban[q]++==0) toggle(q); }
    void release(int q){ if(--ban[q]==0) toggle(q); }
    bool can_take(int q) const {
        // load = 4 * (selected qubits) + (selected left qubits).
        int s=4+(q<N);
        for(int g:col[q].g) if(load[g]+s>=(cutoff==24 ? 16 : 14)) return false;
        return true;
    }
    void take(int q){
        for(int g:col[q].g) load[g]+=4+(q<N);
        for(int k=0;k<degree[q];k++) block(forbid[q][k]);
    }
    void undo(int q){
        for(int k=0;k<degree[q];k++) release(forbid[q][k]);
        for(int g:col[q].g) load[g]-=4+(q<N);
    }
    void leaf(int n){
        word v;
        for(int k=0;k<n;k++) v.set(chosen[k]);
        if(!independent(v)){++out.stabs; return;}
        ++out.hits;
        out.reps.insert(canonical(support(chosen,chosen+n)));
    }
    // No extra qubit can serve two checks with disjoint available rows.
    // A packing of k such rows always costs at least k extra qubits.
    int branch(Mask m,int budget) const {
        int best=-1, size=7;
        while(true){
            int c=m.first();
            if(c<0) return best;
            if(--budget<0 || !avail[c]) return -2;
            int v=__builtin_popcount(avail[c]);
            if(v<size){best=c; size=v;}
            m.remove(common[c][avail[c]]);
        }
    }
    void visit(Mask odd,int n){
        ++out.visits;
        int c=branch(odd,cutoff-n);
        if(c<0){if(c==-1) leaf(n); return;}
        int choices=avail[c];
        for(int mask=choices;mask;mask&=mask-1){
            int q=nb[c][__builtin_ctz(mask)];
            block(q);
            if(!can_take(q)) continue;
            chosen[n]=q;
            take(q);
            visit(odd.added(col[q].syndrome),n+1);
            undo(q);
        }
        for(int mask=choices;mask;mask&=mask-1) release(nb[c][__builtin_ctz(mask)]);
    }
    void run(int t,int a,int b){
        setup(t);
        int i=0;
        Mask odd;
        for(int q:{nb[0][types[t].first],nb[0][types[t].second]}){
            if(ban[q]) return;
            chosen[i++]=q; block(q); take(q); odd=odd.added(col[q].syndrome);
        }
        for(int pick:{a,b}){
            int c=branch(odd,cutoff-i);
            if(c==-2) return;
            if(c==-1) abort(); // two or three columns cannot sum to zero
            if(!(avail[c]>>pick&1)) return;
            int q=nb[c][pick];
            if(!can_take(q)) return;
            for(int j=0;j<=pick;j++) if(avail[c]>>j&1) block(nb[c][j]);
            chosen[i++]=q; take(q); odd=odd.added(col[q].syndrome);
        }
        visit(odd,i);
    }
};
void restore(set<support>& reps){
    vector<support> queue(reps.begin(),reps.end());
    for(size_t i=0;i<queue.size();i++){
        word v;
        for(int q:queue[i]) v.set(q);
        for(const word& g:gx){
            word w=v^g;
            if(w.count()>26 || w.count()<v.count()) continue;
            support s;
            for(int q=0;q<Q;q++) if(w[q]) s.push_back(q);
            s=canonical(s);
            if(reps.insert(s).second) queue.push_back(s);
        }
    }
}
int main(int argc,char** argv){
    cutoff=argc>1 ? atoi(argv[1]):22;
    int jobs=argc>2 ? atoi(argv[2]):1;
    if(cutoff<10 || cutoff>26 || cutoff%2 || jobs<1 || jobs>256) return 2;
    init();
    atomic<int> work{0};
    Counts results[15*36];
    auto start=chrono::steady_clock::now();
    vector<thread> pool;
    for(int k=0;k<jobs;k++) pool.emplace_back([&]{
        while(true){
            int task=work++;
            if(task>=15*36) break;
            Search s;
            s.run(task/36,task/6%6,task%6);
            results[task]=std::move(s.out);
        }
    });
    for(auto &t:pool) t.join();
    Counts total;
    for(int t=0;t<15;t++){
        Counts partial;
        for(int k=0;k<36;k++) partial.merge(results[t*36+k]);
        total.merge(partial);
        printf("pair %d%d  nodes %llu  stabilizers %llu  logicals %llu  orbits %zu\n",
            types[t].first,types[t].second,partial.visits,partial.stabs,partial.hits,partial.reps.size());
    }
    printf("cutoff %d  nodes %llu  stabilizers %llu  logicals %llu  orbits %zu\n",
        cutoff,total.visits,total.stabs,total.hits,total.reps.size());
    if(cutoff==26){
        restore(total.reps);
        for(size_t w:{24,26}){
            int n=0;
            for(const auto& rep:total.reps) n+=rep.size()==w;
            printf("restored weight %zu  orbits %d\n",w,n);
        }
    }
    fprintf(stderr,"%.3f s\n",chrono::duration<double>(chrono::steady_clock::now()-start).count());
    if(argc>3){
        ofstream f(argv[3]);
        for(const auto& rep:total.reps){
            for(size_t i=0;i<rep.size();i++) f<<(i ? " ":"")<<rep[i];
            f<<"\n";
        }
        f.close();
        if(!f) return 2;
    }
    for(const auto& rep:total.reps) if(rep.size()<24) return 1;
    return 0;
}
