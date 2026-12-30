// BB360. Enumerate protected-check patterns with at least six translations.
// Input: the 161 weight-24 X orbit representatives from the distance calculation.
// Each check is numbered 6*x+y. Bit 1 in an omitted-set mask means unprotected.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace std;
using Word = uint32_t;
using Support = array<int, 24>;
using Rows = vector<pair<int, Word>>;  // (check number, 24-bit row)
using Quotient = array<int, 180>;

void require(bool ok, const string& msg) {
    if (!ok) throw runtime_error(msg);
}

int translate(int z, int t) {
    return 180*(z/180) + 6*((z/6 + t/6)%30) + (z+t)%6;
}

Rows make_rows(const Support& s) {
    array<Word, 180> matrix{};
    const array<int, 3> left{3, 25*6, 26*6}, right{9*6, 1, 2};
    for (int j=0; j<24; ++j) {
        int z=s[j];
        for (int t : (z<180 ? left : right))
            matrix[translate(z%180,t)] |= Word(1)<<j;
    }
    Rows rows;
    for (int c=0; c<180; ++c) {
        Word row=matrix[c];
        if (!row) continue;
        Word v=row;
        int parity=0;
        while (v) { parity^=1; v&=v-1; }
        require(parity==0, "input support has nonzero Z syndrome");
        rows.emplace_back(c,row);
    }
    return rows;
}

// Each row has even weight, so rank cannot exceed 23. Insert rows in a
// binary echelon basis until rank 23 is attained or all rows are exhausted.
bool full_rank(const Rows& rows, const Quotient& q, int t, Word omitted) {
    Word basis[24]{};
    int rank=0;
    for (auto [c,row] : rows) {
        if ((omitted >> q[translate(c,t)]) & 1u) continue;
        while (row) {
            int j=0;
#if defined(__GNUC__) || defined(__clang__)
            j=__builtin_ctz(row);
#else
            while (((row>>j)&1u)==0) ++j;
#endif
            if (basis[j]) row^=basis[j];
            else {
                basis[j]=row;
                if (++rank==23) return true;
                break;
            }
        }
    }
    return false;
}

vector<Rows> load_shell(const string& path) {
    ifstream input(path);
    require(bool(input), "cannot open "+path);
    vector<Rows> shell;
    set<Support> orbit_union;
    for (string line; getline(input,line); ) {
        if (line.find_first_not_of(" \t\r")==string::npos) continue;
        istringstream stream(line);
        Support s;
        for (int& v : s)
            require(bool(stream>>v) && v>=0 && v<360, "invalid support index");
        string extra;
        require(!(stream>>extra), "expected exactly 24 columns");
        sort(s.begin(),s.end());
        require(adjacent_find(s.begin(),s.end())==s.end(), "duplicate column");
        require(!orbit_union.count(s), "duplicate translation orbit");
        for (int t=0; t<180; ++t) {
            Support moved;
            for (int j=0; j<24; ++j) moved[j]=translate(s[j],t);
            sort(moved.begin(),moved.end());
            orbit_union.insert(moved);
        }
        shell.push_back(make_rows(s));
        require(full_rank(shell.back(),Quotient{},0,0), "deficient input");
    }
    require(shell.size()==161 && orbit_union.size()==28590, "wrong shell size");
    return shell;
}

// Residues for a quotient of order 30. Nonzero forms are normalized up
// to multiplication by a unit for each prime independently.
Quotient order6(int a,int b,int c,int d) {
    Quotient q;
    for (int z=0; z<180; ++z) {
        int x=z/6, y=z%6;
        q[z]=x%5 + 5*((a*x+b*y)%3) + 15*((c*x+d*y)%2);
    }
    return q;
}

Quotient order9() {
    Quotient q;
    for (int z=0; z<180; ++z)
        q[z]=(z/6)%5 + 5*((z/6)%2) + 10*(z%2);
    return q;
}

struct Search {
    const vector<Rows>& shell;
    Quotient q;
    int n, target;
    vector<int> reps;
    array<int,6> counts{};
    vector<Word> optimal;

    Search(const vector<Rows>& shell_, Quotient q_, int n_, int target_)
        : shell(shell_), q(q_), n(n_), target(target_) {
        for (int c=0; c<n; ++c) {
            require(count(q.begin(),q.end(),c)==180/n, "bad quotient");
            reps.push_back(int(find(q.begin(),q.end(),c)-q.begin()));
        }
    }

    bool good(Word omitted) const {
        for (int t : reps)
            for (const Rows& r : shell)
                if (!full_rank(r,q,t,omitted)) return false;
        return true;
    }

    void visit(Word omitted, int last, int size) {
        if (!good(omitted)) return;  // deleting further rows cannot raise rank
        ++counts[size];
        if (n==30 && size==4) optimal.push_back(omitted);
        if (size==target) return;
        for (int i=last+1; i<n; ++i)
            visit(omitted | (Word(1)<<i),i,size+1);
    }

    void run(const string& label) {
        visit(1,0,1); // translate one omitted coset to the zero coset
        cout << label;
        for (int k=1; k<=target; ++k) cout << ' ' << counts[k];
        cout << '\n';
        require(counts[target]==0, "a larger feasible pattern exists");
    }
};

int main(int argc, char** argv) try {
    require(argc<=2, "usage: periodic [orbits24.txt]");
    auto shell=load_shell(argc==2 ? argv[1] : "../distance/orbits24.txt");
    auto q=order6(1,1,0,1);
    Word omitted=1u | (1u<<1) | (1u<<5) | (1u<<27);
    int noisy=0;
    cout << "Unprotected checks";
    for (int i=0; i<180; ++i)
        if ((omitted>>q[i])&1u) { ++noisy; cout << ' ' << i; }
    cout << '\n';
    require(noisy==24, "wrong construction size");
    for (int t=0; t<180; ++t)
        for (const Rows& r : shell)
            require(full_rank(r,q,t,omitted), "construction loses rank");
    cout << "Witness passed on all 161 x 180 translates (28590 distinct).\n";
    set<string> masks,canonical;
    cout << "ab/cd N1 N2 N3 N4 N5\n";
    for (auto [a,b] : vector<pair<int,int>>{{1,0},{0,1},{1,1},{1,2}})
        for (auto [c,d] : vector<pair<int,int>>{{1,0},{0,1},{1,1}}) {
            string label=to_string(a)+to_string(b)+"/"+to_string(c)+to_string(d);
            Search scan(shell,order6(a,b,c,d),30,5);
            scan.run(label);
            for (Word pattern : scan.optimal) {
                set<string> orbit;
                for (int t=0; t<180; ++t) {
                    string image(180,'0');
                    for (int z=0; z<180; ++z)
                        if ((pattern>>scan.q[z])&1u) image[translate(z,t)]='1';
                    orbit.insert(image);
                }
                require(orbit.size()==30, "unexpected stabilizer order");
                masks.insert(orbit.begin(),orbit.end());
                canonical.insert(*orbit.begin());
            }
        }
    cout << "Order9 N1 N2 N3\n";
    Search(shell,order9(),20,3).run("Order9");
    cout << "Minimum protected checks with at least six translations = 156.\n";
    require(masks.size()==600 && canonical.size()==20, "wrong optimal mask count");
    cout << "Optimal masks = " << masks.size() << ", translation orbits = "
         << canonical.size() << ", stabilizer order = 6.\n";

    // A separate construction without the six-symmetry restriction.
    // Only the two values 0 (protected) and 1 (unprotected) are needed.
    Quotient flag{};
    for (int z=0; z<180; ++z) {
        int x=z/6, y=z%6;
        int u=x%5 + 5*((x+y)%3) + 15*(x%2) + 30*(y%2);
        for (int h : {5,6,10,19,20,24,47,48,57}) if (h==u) flag[z]=1;
    }
    require(count(flag.begin(),flag.end(),1)==27, "wrong second mask size");
    int stabilizer=0;
    for (int t=0; t<180; ++t) {
        bool fixed=true;
        for (int z=0; z<180; ++z)
            if (flag[z]!=flag[translate(z,t)]) fixed=false;
        if (fixed) ++stabilizer;
        for (const Rows& r : shell)
            require(full_rank(r,flag,t,2u), "second mask loses rank");
    }
    require(stabilizer==3, "unexpected second stabilizer");
    cout << "Separate witness with three translations: 153 protected checks.\n";
    return 0;
} catch (const exception& e) {
    cerr << "FAIL: " << e.what() << '\n';
    return 1;
}
