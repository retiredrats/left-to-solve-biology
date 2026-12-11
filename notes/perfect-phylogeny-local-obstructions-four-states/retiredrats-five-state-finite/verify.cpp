#include <unistd.h>
#include <sys/wait.h>
#include <string>
// Five-state adaptation of nine.cpp by Peiwei Wu and Qian Peng.
// Source: https://doi.org/10.5281/zenodo.24711094 (CC BY 4.0).
// Changes: five-block partitions, four cuts, wider incidence masks and safe pivot
// initialization, geometry cross-checks, eight-character decision threshold,
// per-shape completion markers and export for a second cover decision algorithm.
// The tree, symmetry and incidence algorithms are retained; the native cover search uses compact ranks and private-row pruning.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>
#include <vector>
using namespace std;
using Side=uint16_t;
using Tree=array<Side,7>;
using Part=array<Side,5>;
using Perm=array<int,10>;
constexpr int Words=32;
using Mask=array<uint64_t,Words>;
struct Hash {
 template<class T> size_t operator()(const T &a) const {
   size_t h=0; for(auto x:a) h=(h^x)*0x9e3779b185ebca87ULL; return h;
 }
};
struct Case {vector<int> chars; vector<Perm> aut;};
int length, univ;
vector<vector<Tree>> subtrees(1024);
vector<Tree>& rooted(int u){
 auto &out=subtrees[u]; if(!out.empty())return out;
 if(!(u&(u-1))){out.push_back({});return out;}
 for(int a=(u-1)&u;a;a=(a-1)&u){
   int b=u^a; if(a>b)continue;
   for(auto &l:rooted(a))for(auto &r:rooted(b)){
     Tree s{}; int k=0;
     if(a&(a-1))s.at(k++)=a;
     if(b&(b-1))s.at(k++)=b;
     for(auto x:l)if(x)s.at(k++)=x;
     for(auto x:r)if(x)s.at(k++)=x;
     sort(s.begin(),s.end());out.push_back(s);
   }
 }return out;
}
struct Image {
 array<Side,32> lo{},hi{};
 Side operator[](int s)const{return lo[s&31]|hi[s>>5];}
};
Image image(const Perm &p){
 Image m;for(int s=1;s<32;s++){
    int t=__builtin_ctz(s);
    m.lo[s]=m.lo[s&(s-1)]|(1<<p[t]);
    m.hi[s]=m.hi[s&(s-1)]|(1<<p[t+5]);
 }
 return m;
}
// Store increasing serials for displaying trees. Only the differences are needed.
struct Posting {
 vector<unsigned char> bytes;int last=0,count=0;
 void add(int id){
   unsigned gap=id-last;last=id;count++;
   while(gap>=128){bytes.push_back((gap&127)|128);gap>>=7;}
   bytes.push_back(gap);
 }
 int size()const{return count;}
 struct Iter {
   const unsigned char *pos,*end; int value;
   void advance(){
     if(pos==end){value=-1;return;}
     unsigned gap=0,shift=0,c;do{c=*pos++;gap|=(c&127)<<shift;shift+=7;}while(c&128);
     value+=gap;
   }
   int operator*()const{return value;}
   Iter& operator++(){advance();return *this;}
   bool operator!=(const Iter&b)const{return value!=b.value;}
 };
 Iter begin()const{Iter it{bytes.data(),bytes.data()+bytes.size(),0};it.advance();return it;}
 Iter end()const{return {nullptr,nullptr,-1};}
};
Tree rename(Tree s,const Image&f){
 for(auto &x:s)if(x){int y=f[x];x=min(y,univ^y);}
 sort(s.begin(),s.end());return s;
}
Part rename(Part s,const Image&f){
 for(auto &x:s)x=f[x];sort(s.begin(),s.end());return s;
}
vector<Part> cuts(const Tree &s){
 vector<int> edges;for(auto a:s)if(a)edges.push_back(a);
 for(int i=0;i<length;i++)edges.push_back(1<<i);
 set<Part> parts;
 auto cut=[&](auto&&self,Part p,int k,int start,int depth)->void{
    auto key=p;sort(key.begin(),key.end());parts.insert(key);
    if(depth==4)return;
    for(int e=start;e<(int)edges.size();e++){
      Part t{};int b=0;
      for(int j=0;j<k;j++){
        if(int u=p[j]&edges[e])t.at(b++)=u;
        if(int u=p[j]&~edges[e])t.at(b++)=u;
      }
      self(self,t,b,e+1,depth+1);
    }
 };cut(cut,Part{(Side)univ},1,0,0);
 return {parts.begin(),parts.end()};
}
int pop(const Mask&a){int s=0;for(auto v:a)s+=__builtin_popcountll(v);return s;}
bool subset(const Mask&a,const Mask&b){for(int j=0;j<Words;j++)if(a[j]&~b[j])return false;return true;}
bool empty(const Mask&a){for(auto v:a)if(v)return false;return true;}
bool hullTest(const Tree& tree,const Part& part){
 for(int i=0;i<5;i++)for(int j=0;j<i;j++)
   for(int a=0;a<length;a++)if(part[i]&(1<<a))
   for(int b=0;b<a;b++)if(part[i]&(1<<b))
   for(int c=0;c<length;c++)if(part[j]&(1<<c))
   for(int d=0;d<c;d++)if(part[j]&(1<<d)){
      int x=(1<<a)|(1<<b),y=(1<<c)|(1<<d);
      bool found=false;for(int t:tree)
        if(((t&x)==x && !(t&y))||((t&y)==y && !(t&x)))found=true;
      if(!found)return false;
   }
 return true;
}
using SmallBits=vector<uint64_t>;

bool large_cover(const vector<SmallBits>& rows,const SmallBits& chosen,
                 SmallBits available,const vector<int>& selected,int threshold) {
    const unsigned words=chosen.size();
    vector<int> missed;
    vector<SmallBits> destructive(selected.size());
    for(unsigned h=0;h<rows.size();++h) {
        const auto& row=rows[h];
        int owner=-1;
        for(unsigned w=0;w<words;++w) {
            uint64_t hit=row[w]&chosen[w];
            if(!hit)continue;
            if(owner>=0 || (hit&(hit-1))) {owner=-2; break;}
            owner=int(64*w+__builtin_ctzll(hit));
        }
        if(owner==-1) {missed.push_back(h); continue;}
        if(owner<0)continue;
        auto slot=find(selected.begin(),selected.end(),owner)-selected.begin();
        auto& excluded=destructive[slot];
        if(excluded.empty())excluded=row;
        else for(unsigned w=0;w<words;++w)excluded[w]&=row[w];
    }
    for(const auto& bad:destructive) {
        if(bad.empty())return false;
        for(unsigned w=0;w<words;++w)available[w]&=~bad[w];
    }
    if(selected.size()+missed.size()<(unsigned)threshold)return false;
    if(missed.empty())return true;
    int rank=64*words+1; SmallBits pivot(words);
    for(int h:missed) {
        int count=0;
        for(unsigned w=0;w<words;++w)count+=__builtin_popcountll(rows[h][w]&available[w]);
        if(count==0)return false;
        if(count<rank) {
            rank=count;
            for(unsigned w=0;w<words;++w)pivot[w]=rows[h][w]&available[w];
        }
    }
    for(unsigned w=0;w<words;++w)while(pivot[w]) {
        uint64_t bit=pivot[w]&-pivot[w];
        pivot[w]^=bit;available[w]^=bit;
        SmallBits next=chosen; next[w]|=bit;
        auto enlarged=selected;
        enlarged.push_back(64*w+__builtin_ctzll(bit));
        if(large_cover(rows,next,available,enlarged,threshold))return true;
    }
    return false;
}

bool compact_decision(const vector<Mask>& rows,const Mask& allowed,int nc,int target) {
    int n=pop(allowed);
    if(n<target || (int)rows.size()<target)return false;
    vector<int> renum(nc,-1);int count=0;
    for(int c=0;c<nc;c++)if(allowed[c/64]&(1ULL<<(c%64)))renum[c]=count++;
    int words=(n+63)/64;
    vector<SmallBits> small(rows.size(),SmallBits(words));
    for(unsigned h=0;h<rows.size();h++)for(int w=0;w<Words;w++) {
        for(uint64_t b=rows[h][w];b;b&=b-1) {
            int v=renum[64*w+__builtin_ctzll(b)];
            small[h][v/64]|=1ULL<<(v%64);
        }
    }
    SmallBits avail(words,~0ULL);if(n%64)avail.back()=(1ULL<<(n%64))-1;
    return large_cover(small,SmallBits(words),avail,{},target);
}

int main(int argc,char**argv){
 if(argc!=4)return 2;
 length=stoi(argv[1]);
 if(length!=9 && length!=10)return 2;
 const string spool=argv[2];
 const int jobs=stoi(argv[3]);
 if(jobs<=0)return 2;
 univ=(1<<length)-1;auto trees=rooted(univ^1);
 unordered_map<Tree,int,Hash> idx;
 for(size_t i=0;i<trees.size();i++){
   for(auto &x:trees[i])if(x)x=min((int)x,univ^x);sort(trees[i].begin(),trees[i].end());
   idx[trees[i]]=i;
 }
 int expected=1;for(int j=3;j<=2*length-5;j+=2)expected*=j;
 assert((int)idx.size()==expected&&(int)trees.size()==expected);
 vector<bool> seen(trees.size());vector<Case> reps;vector<Tree> shapes;
 int serial=0;vector<Posting> support;vector<Part> partitions;
 unordered_map<Part,int,Hash> id;
 for(int i=0;i<expected;i++)if(!seen[i]){
    shapes.push_back(trees[i]);auto parts=cuts(trees[i]);Case rep;Perm p{};iota(p.begin(),p.end(),0);
    do{
      auto f=image(p);int j=idx.at(rename(trees[i],f));if(j==i)rep.aut.push_back(p);
      if(seen[j])continue;seen[j]=true;int treeSerial=serial++;
      for(auto a:parts){
        auto key=rename(a,f);auto [it,fresh]=id.emplace(key,id.size());
        if(fresh){partitions.push_back(key);support.emplace_back();}
        support[it->second].add(treeSerial);if(j==i)rep.chars.push_back(it->second);
      }
    }while(next_permutation(p.begin(),p.begin()+length));
    reps.push_back(rep);
 }
 assert(serial==expected);
 const int expectedShapes=length==9?6:11;
 const int expectedPartitions=length==9?18002:86472;
 if((int)id.size()!=expectedPartitions || (int)reps.size()!=expectedShapes)return 3;
 // Children share the read-only catalogue. Each writes one independent shape stream.
 int active=0, requestedOrbit=-1;
 auto collect=[&](){int status;return wait(&status)>0 && WIFEXITED(status) && WEXITSTATUS(status)==0;};
 for(int target=0;target<expectedShapes;target++){
   if(active==jobs){
     if(!collect())return 4;
     --active;
   }
   pid_t pid=fork();
   if(pid<0)return 5;
   if(pid==0){
     requestedOrbit=target;
     string pipeName=spool+"/shape-"+to_string(target)+".pipe";
     if(!freopen(pipeName.c_str(),"w",stdout))return 6;
     break;
   }
   ++active;
 }
 if(requestedOrbit<0){
   bool ok=true;
   while(active-- > 0)if(!collect())ok=false;
   return ok?0:7;
 }
 size_t cases=0, exported=0;
 for(size_t orbit=0;orbit<reps.size();orbit++){
    if((int)orbit!=requestedOrbit)continue;
    auto &rep=reps[orbit];int nc=rep.chars.size();assert(nc<=64*Words);
    {
      set<int> membership(rep.chars.begin(),rep.chars.end());
      for(size_t c=0;c<partitions.size();c++)
         assert(hullTest(shapes[orbit],partitions[c])==(membership.count(c)>0));
    }
    vector<Mask> treeRows(expected);
    for(int j=0;j<nc;j++)for(auto tree:support[rep.chars[j]])
       treeRows[tree][j/64]|=1ULL<<(j%64);
    vector<bool> visited(id.size());for(int c:rep.chars)visited[c]=true;
    vector<Image> syms;for(auto p:rep.aut)syms.push_back(image(p));
    for(size_t c=0;c<partitions.size();c++)if(!visited[c]){
       cases++;for(auto &sym:syms)visited[id.at(rename(partitions[c],sym))]=true;
       Mask eligible{};
       for(int j=0;j<nc;j++)if(support[rep.chars[j]].size()>=support[c].size())
         eligible[j/64]|=1ULL<<(j%64);
       vector<pair<int,Mask>> raw;bool impossible=false;
       for(auto t:support[c]){
          Mask row;for(int w=0;w<Words;w++)row[w]=eligible[w]&~treeRows[t][w];
          if(empty(row)){impossible=true;break;}raw.emplace_back(pop(row),row);
       }
       if(impossible)continue;
       sort(raw.begin(),raw.end());raw.erase(unique(raw.begin(),raw.end()),raw.end());
       vector<Mask> minimal;
       for(auto &entry:raw){
          auto &r=entry.second;
          if(none_of(minimal.begin(),minimal.end(),[&](auto &m){return subset(m,r);}))
             minimal.push_back(r);
       }
       // Only one column per identical incidence on the minimal rows.
       map<vector<int>,int> signatures;Mask allowed{};
       for(int j=0;j<nc;j++)if((eligible[j/64]>>(j%64))&1){
         vector<int> sig;
         for(size_t h=0;h<minimal.size();h++)if((minimal[h][j/64]>>(j%64))&1)sig.push_back(h);
         if(!sig.empty()&&signatures.emplace(sig,j).second)allowed[j/64]|=1ULL<<(j%64);
       }
       for(auto &r:minimal)for(int j=0;j<Words;j++)r[j]&=allowed[j];
       constexpr int target=7; // A cover of size seven plus its pivot gives eight characters.
       if(pop(allowed)<target || minimal.size()<target)continue;
       if(compact_decision(minimal,allowed,nc,target)){
          cerr<<"Native search found a possible eight-character obstruction at tree shape "
              <<orbit<<" and partition "<<c<<endl;
          return 4;
       }
       vector<int> number(nc);
       int count=0;
       for(int j=0;j<nc;j++)if(allowed[j/64]&(1ULL<<(j%64)))number[j]=++count;
       cout<<"H "<<count<<" "<<minimal.size();
       for(const auto &row:minimal){
          cout<<" |";
          for(int w=0;w<Words;w++)for(uint64_t bits=row[w];bits;bits&=bits-1)
             cout<<" "<<number[64*w+__builtin_ctzll(bits)];
       }
       cout<<"\n";
       ++exported;
    }
 }
 cout<<"END "<<requestedOrbit<<" "<<cases<<" "<<exported<<" "<<expected<<" "<<id.size()<<endl;
}
