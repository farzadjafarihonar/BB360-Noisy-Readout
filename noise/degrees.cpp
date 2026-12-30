// Input: one 24-qubit support per translation orbit. C++17.
// Count the degrees of both endpoints of all unordered half-support splits.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <vector>
using namespace std;
using Row = array<int,24>;
using Bits = bitset<360>;
using Key = array<unsigned long long,6>;
constexpr unsigned full=(1u<<24)-1;
int main(int argc, char **argv){
  if(argc!=2) return 2;
  ifstream f(argv[1]);
  vector<Row> reps;
  vector<Bits> shell;
  vector<int> multiplicity;
  string line;
  while(getline(f,line)){
    istringstream in(line);
    Row row;
    for(int& q:row) if(!(in>>q)||q<0||q>=360) return 3;
    int extra;
    if(in>>extra) return 4;
    reps.push_back(row);
    set<Key> seen;
    for(int t=0;t<180;t++){
      Bits v;
      Key key{};
      for(int q:row){
        int i=q/180*180+((q/6+t/6)%30)*6+(q+t)%6;
        v.set(i);
        key[i/64]|=1ull<<(i%64);
      }
      if(v.count()!=24) return 5;
      if(seen.insert(key).second) shell.push_back(v);
    }
    multiplicity.push_back((int)seen.size());
  }
  if(reps.size()!=161||shell.size()!=28590) return 6;
  vector<unsigned> halves;
  for(unsigned i=0;i<1u<<23;i++) if(__builtin_popcount(i)==12) halves.push_back(i);
  if(halves.size()!=1352078) return 7;
  vector<uint16_t> count(full+1);
  uint64_t histogram[256]{};
  for(size_t j=0;j<reps.size();j++){
    const Row& row=reps[j];
    fill(count.begin(),count.end(),0);
    Bits mask;
    for(int q:row) mask.set(q);
    // Initial array contains the histogram of intersections with this support.
    for(const Bits& w:shell) if((mask&w).count()>=12){
      unsigned id=0;
      for(int i=0;i<24;i++) id|=unsigned(w[row[i]])<<i;
      ++count[id];
    }
    // Superset sums. All counts <= 28590. A half E has one neighbor
    // in the ambiguity graph per minimum support containing E.
    for(unsigned b=1;b<=full;b<<=1)
      for(unsigned i=0;i<=full;i+=2*b)
        for(unsigned k=0;k<b;k++) count[i+k]+=count[i+b+k];
    for(unsigned i:halves){
      int d=max(count[i],count[full^i]);
      if(d<1||d>=256) return 8;
      histogram[d]+=multiplicity[j];
    }
  }
  for(int d=1;d<256;d++) if(histogram[d]) cout<<d<<" "<<histogram[d]<<"\n";
}
