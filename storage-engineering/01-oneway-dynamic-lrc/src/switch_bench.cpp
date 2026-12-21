#include <bits/stdc++.h>
#include <immintrin.h>
#include <sched.h>
using namespace std;
using B=uint8_t;
using Word=array<B,14>;
using Matrix=array<Word,8>;
using Buffer=array<vector<B>,14>;
using Clock=chrono::steady_clock;
B tab[256][256],invv[256],unitv[3];
alignas(32) B lo[256][32],hi[256][32];
Matrix G[16];
using Row=array<B,22>;
struct Plan{
  Word a[3]{};
  vector<int> sources;
  bool delta=false;
  int products=0;
  void finish(){
    for(int i=0;i<14;i++){
      bool used=false;
      for(int j=0;j<3;j++){
        used|=a[j][i]!=0;products+=a[j][i]>1;
      }
      if(used)sources.push_back(i);
    }
    if(delta)products+=2;
  }
  int reads()const{return sources.size()+(delta?3:0);}
};
struct Job{Plan p[3];int readsets=0;};
Job jobs[16][16];
B gf(int a,int b){
  int v=0;
  while(b){if(b&1)v^=a;b>>=1;a<<=1;if(a>255)a^=285;}
  return v;
}
inline void plusrow(Row &x,const Row &y,B c){
  for(int j=0;j<22;j++)x[j]^=tab[c][y[j]];
}
void plans(int s){
  for(int t=0;t<16;t++)if(t!=s){
    auto& j=jobs[s][t];
    for(int i=0;i<8;i++){
      int k=i<4?i+3:i+6;
      for(int a=0;a<3;a++){
        j.p[1].a[a][k]=G[t][i][a];
        assert((G[s][i][a]^G[t][i][a])==gf(unitv[a],G[s][i][2]^G[t][i][2]));
      }
      j.p[0].a[0][k]=G[s][i][2]^G[t][i][2];
    }
    j.p[0].delta=true;j.p[0].finish();j.p[1].finish();
    assert(j.p[0].reads()==3+__builtin_popcount(s^t));
    j.p[2]=j.p[1].reads()<j.p[0].reads()?j.p[1]:j.p[0];
  }
  // Each independent input subset of at most eight columns. A dependent
  // subset cannot be minimal because one input can be removed.
  for(int set=1;set<(1<<14);set++){
    int n=__builtin_popcount(set);
    if(n>8)continue;
    Row piv[8]{};bool dep=false;
    for(int i=0;i<14;i++)if(set>>i&1){
      Row v{};v[8+i]=1;
      for(int a=0;a<8;a++)v[a]=G[s][a][i];
      int k=0;
      for(;k<8;k++)if(v[k]){
        if(!piv[k][k])break;
        plusrow(v,piv[k],v[k]);
      }
      if(k==8){dep=true;break;}
      plusrow(piv[k],v,invv[v[k]]);
    }
    if(dep)continue;
    for(int t=0;t<16;t++)if(t!=s){
      Job& j=jobs[s][t];Plan& best=j.p[2];
      if(n>best.reads())continue;
      Plan q;bool ok=true;
      for(int i=0;i<3;i++){
        Row v{};
        for(int a=0;a<8;a++)v[a]=G[t][a][i];
        for(int a=0;a<8;a++)if(v[a]){
          if(!piv[a][a]){ok=false;break;}
          plusrow(v,piv[a],v[a]);
        }
        if(!ok)break;
        for(int k=0;k<14;k++)q.a[i][k]=v[8+k];
      }
      if(!ok)continue;
      q.finish();
      // Count all minimal input subsets and break ties by multiplication count.
      if(n<best.reads()){best=q;j.readsets=1;}
      else if(n==best.reads()){
        j.readsets++;
        if(q.products<best.products)best=q;
      }
    }
  }
}
inline __m256i timesv(__m256i x,B c){
  if(!c)return _mm256_setzero_si256();
  if(c==1)return x;
  auto m=_mm256_set1_epi8(15);
  return _mm256_xor_si256(_mm256_shuffle_epi8(_mm256_load_si256((__m256i*)lo[c]),x&m),
                          _mm256_shuffle_epi8(_mm256_load_si256((__m256i*)hi[c]),_mm256_srli_epi16(x,4)&m));
}
__attribute__((noinline)) void apply_plan(Buffer& b,int n,const Plan& p){
  assert(n%32==0);
  for(int j=0;j<n;j+=32){
    __m256i x=_mm256_setzero_si256(),y=x,z=x;
    if(p.delta){
      for(int i:p.sources)x^=timesv(_mm256_loadu_si256((const __m256i*)(b[i].data()+j)),p.a[0][i]);
      z=x^_mm256_loadu_si256((const __m256i*)(b[2].data()+j));
      y=timesv(x,unitv[1])^_mm256_loadu_si256((const __m256i*)(b[1].data()+j));
      x=timesv(x,unitv[0])^_mm256_loadu_si256((const __m256i*)(b[0].data()+j));
    }else{
      for(int i:p.sources){
        auto v=_mm256_loadu_si256((const __m256i*)(b[i].data()+j));
        x^=timesv(v,p.a[0][i]);y^=timesv(v,p.a[1][i]);z^=timesv(v,p.a[2][i]);
      }
    }
    _mm256_storeu_si256((__m256i*)(b[0].data()+j),x);
    _mm256_storeu_si256((__m256i*)(b[1].data()+j),y);
    _mm256_storeu_si256((__m256i*)(b[2].data()+j),z);
  }
  asm volatile("":::"memory");
}
Buffer encode(const Buffer& data,int s,int n,bool slow){
  Buffer b;
  for(int i=0;i<14;i++){
    b[i].resize(n);
    for(int a=0;a<8;a++){
      B c=G[s][a][i];if(!c)continue;
      for(int j=0;j<n;j++)b[i][j]^=slow?gf(c,data[a][j]):tab[c][data[a][j]];
    }
  }
  return b;
}
int main(){
  cpu_set_t cp;CPU_ZERO(&cp);CPU_SET(2,&cp);
  if(sched_setaffinity(0,sizeof cp,&cp))return 2;
  auto t0=Clock::now();
  for(int i=0;i<256;i++){
    for(int j=0;j<256;j++){tab[i][j]=gf(i,j);if(tab[i][j]==1)invv[i]=j;}
    for(int j=0;j<32;j++){lo[i][j]=tab[i][j&15];hi[i][j]=tab[i][(j&15)<<4];}
  }
  ifstream in("data/switch_plans.txt");int x;
  for(auto &u:unitv){in>>x;u=x;}
  for(auto &m:G)for(auto &r:m)for(B& c:r){in>>x;c=x;}
  assert(in && unitv[2]==1 && unitv[1]>1 && unitv[0]>1);
  auto start=Clock::now();
  for(int i=0;i<16;i++)plans(i);
  auto end=Clock::now();
  ofstream a("data/switch_reads.csv");
  a<<"old,new,distance,delta,rebuild,minread,choices,multiplications,selected\n";
  mt19937 rng(128912);
  Buffer D;
  for(auto& r:D){r.resize(256);for(B& u:r)u=rng();}
  vector<Buffer> words;
  for(int i=0;i<16;i++)words.push_back(encode(D,i,256,true));
  vector<pair<int,int>> pairs;
  for(int i=0;i<16;i++)for(int j=0;j<16;j++)if(i!=j){
    auto& job=jobs[i][j];assert(job.readsets);
    if(i<j)pairs.push_back({i,j});
    a<<i<<","<<j<<","<<__builtin_popcount(i^j);
    for(auto& p:job.p){
      a<<","<<p.reads();
      auto b=words[i];apply_plan(b,256,p);assert(b==words[j]);
    }
    a<<","<<job.readsets<<","<<job.p[2].products<<",";
    for(int z=0;z<14;z++)if((job.p[2].delta && z<3)||
      find(job.p[2].sources.begin(),job.p[2].sources.end(),z)!=job.p[2].sources.end())a<<z<<" ";
    a<<"\n";
  }
  ofstream o("data/switch_time.csv");
  o<<"bytes,round,first,last,order,method,cycles,ns,table_ns,search_ns\n";
  string name[]={"delta","rebuild","minread"};
  for(int n:{4096,1048576}){
    for(auto& r:D){r.resize(n);for(B& u:r)u=rng();}
    Buffer b=encode(D,0,n,false);
    // Only the first three coordinates depend on the mask.
    vector<array<vector<B>,3>> heads(16);
    for(int s=0;s<16;s++){
      Buffer tmp=encode(D,s,n,false);
      for(int i=0;i<3;i++)heads[s][i]=move(tmp[i]);
      for(int i=3;i<14;i++)assert(b[i]==tmp[i]);
    }
    int cycles=n==4096?32:1,rounds=n==4096?15:6;
    for(int round=-2;round<rounds;round++){
      shuffle(pairs.begin(),pairs.end(),rng);
      for(auto [s,t]:pairs){
        if((round+2)%2)swap(s,t);
        for(int i=0;i<3;i++)b[i]=heads[s][i];
        for(int k=0;k<3;k++){
          int method=(k+round+2+s+t)%3;
          auto &p=jobs[s][t].p[method],&q=jobs[t][s].p[method];
          auto now=Clock::now();
          for(int r=0;r<cycles;r++){apply_plan(b,n,p);apply_plan(b,n,q);}
          auto dt=chrono::duration_cast<chrono::nanoseconds>(Clock::now()-now).count();
          for(int i=0;i<3;i++)assert(b[i]==heads[s][i]);
          if(round>=0)o<<n<<","<<round<<","<<s<<","<<t<<","<<k<<","<<name[method]<<","<<cycles<<","<<dt<<","
            <<chrono::duration_cast<chrono::nanoseconds>(start-t0).count()<<","<<chrono::duration_cast<chrono::nanoseconds>(end-start).count()<<"\n";
        }
      }
    }
    cout<<"paired checks passed "<<n<<endl;
  }
}
